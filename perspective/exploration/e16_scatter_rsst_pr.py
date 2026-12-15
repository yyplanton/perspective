# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Scatterplot of rSST vs. PR
# How robust is the relationship? Does it depend on the calendar month?
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from datetime import datetime
from math import ceil as math__ceil
from math import floor as math__floor
from os.path import dirname as os__path__dirname
from os.path import join as os__path__join
import sys
from typing import Literal

# numpy
from numpy import arange as numpy__arange

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import numpy__random__randint
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import correlation_pearson, linear_regression, numpy__array
from perspective.wrapper.xarray_base import cf_dim_to_dim, mean_weighted
from perspective.wrapper.xarray_tools import detrend, internanual_anomalies
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["prc", "sst"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "ERSSTv5", "HadISST"],
    },
    #
    # -- Data processing
    #
    # splice time series: int (must be multiple of 12)
    "proc_sp": 12,
    # select year
    "proc_ye": {},
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "hnor": {"Y": (0, 20)},
        "hsou": {"Y": (-20, 0)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "pnor": {"X": (120, 280), "Y": (0, 20)},
        "psou": {"X": (120, 280), "Y": (-20, 0)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "prc": ["n34e"],
        "sst": ["n34e", "dhsn", "roll", "tilt"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "prc": "n34e",
        "sst": "n34e",
    },
    #
    # -- Figure
    #
    # figure format: eps, pdf, png, svg
    "fig_format": "pdf",
    # size of each panel
    "fig_panel_size": {
        "frac": {"x": 0.5, "y": 0.5},
        "panel_01": {"x_delt": 2, "x_size": 8, "y_delt": 3, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "CMAP": "orange",
        "COBE2": "green",
        "ERSSTv5": "r",
        "GPCPv2.3": "peru",
        "HadISST": "b",
    },
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {
        "CMAP": "o",
        "GPCPv2.3": "P",
    },
    # ticks
    "fig_ticks": {
        "prc--det--ano--pur--n34e": {
            "panel_01": {
                "lim": [-2.5, 7.5],
                "nam": "norm. det. N3.4 PRA",
                "tic": [round(k / 10, 1) for k in range(-25, 76, 25)],
            },
        },
        "prc--det--ano--sea--n34e": {
            "panel_01": {
                "lim": [-250, 750],
                "nam": "norm. det. N3.4 PRA per sea. cyc (%)",
                "tic": list(range(-250, 751, 250)),
            },
        },
        "prc--det--val--pur--n34e": {
            "panel_01": {
                "lim": [0, 14],
                "nam": "det. N3.4 PR (mm.day$^{-1}$)",
                "tic": [round(k / 10, 1) for k in range(0, 141, 35)],
            },
        },
        "sst--det--ano--pur--dhsn": {
            "panel_01": {
                "lim": [-0.8, 0.8],
                "nam": "norm. det. South-North SSTA",
                "tic": [round(k / 10, 1) for k in range(-8, 9, 4)],
            },
        },
        "sst--det--ano--pur--n34e": {
            "panel_01": {
                "lim": [-3.4, 3.4],
                "nam": "norm. det. N3.4 SSTA",
                "tic": [round(k / 10, 1) for k in range(-34, 35, 17)],
            },
        },
        "sst--det--ano--pur--roll": {
            "panel_01": {
                "lim": [-1, 1],
                "nam": "norm. det. South-North SSTA",
                "tic": [round(k / 10, 1) for k in range(-10, 11, 5)],
            },
        },
        "sst--det--ano--pur--tilt": {
            "panel_01": {
                "lim": [-3.6, 3.6],
                "nam": "norm. det. East-West SSTA",
                "tic": [round(k / 10, 1) for k in range(-36, 37, 18)],
            },
        },
        "sst--det--val--pur--dhsn": {
            "panel_01": {
                "lim": [3, 3],
                "nam": "det. South-North SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "sst--det--val--pur--indx": {
            "panel_01": {
                "lim": [24, 30],
                "nam": "det. SST$_{index}$ ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-240, 301, 15)],
            },
        },
        "sst--det--val--pur--n34e": {
            "panel_01": {
                "lim": [24, 30],
                "nam": "det. N3.4 SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-240, 301, 15)],
            },
        },
        "sst--det--val--pur--roll": {
            "panel_01": {
                "lim": [-3, 3],
                "nam": "det. South-North SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "sst--det--val--pur--tilt": {
            "panel_01": {
                "lim": [-6, 2],
                "nam": "det. East-West SST ($^\circ$C)",
                "tic": list(range(-6, 3, 2)),
            },
        },
        "sst--rel--ano--pur--dhsn": {
            "panel_01": {
                "lim": [-1.0, 1.0],
                "nam": "norm. South-North rSSTA",
                "tic": [round(k / 10, 1) for k in range(-10, 11, 5)],
            },
        },
        "sst--rel--ano--pur--n34e": {
            "panel_01": {
                "lim": [-3.2, 3.2],
                "nam": "norm. N3.4 rSSTA",
                "tic": [round(k / 10, 1) for k in range(-32, 33, 16)],
            },
        },
        "sst--rel--ano--pur--roll": {
            "panel_01": {
                "lim": [-1, 1],
                "nam": "norm. South-North rSSTA",
                "tic": [round(k / 10, 1) for k in range(-10, 11, 5)],
            },
        },
        "sst--rel--ano--pur--tilt": {
            "panel_01": {
                "lim": [-4.2, 4.2],
                "nam": "norm. East-West rSSTA",
                "tic": [round(k / 10, 1) for k in range(-42, 43, 21)],
            },
        },
        "sst--rel--val--pur--dhsn": {
            "panel_01": {
                "lim": [-3.2, 3.2],
                "nam": "norm. South-North rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-32, 33, 16)],
            },
        },
        "sst--rel--val--pur--n34e": {
            "panel_01": {
                "lim": [-2.4, 2.4],
                "nam": "N3.4 rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-24, 25, 12)],
            },
        },
        "sst--rel--val--pur--roll": {
            "panel_01": {
                "lim": [-3, 3],
                "nam": "South-North rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "sst--rel--val--pur--tilt": {
            "panel_01": {
                "lim": [-6, 2],
                "nam": "East-West rSST ($^\circ$C)",
                "tic": list(range(-6, 3, 2)),
            },
        },
    },
    # titles
    "fig_titles": {
    },
    # panel parameters (to modify default values in enso_evolution_with_cc.lib_plot.panels)
    "panel_param": {
        "title_col_h": "center",
        "title_col_x": 50,
        "title_col_y": 5,
        "title_row_x": 40,
    },
}
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Main
# ---------------------------------------------------------------------------------------------------------------------#
def e16_scatter_rsst_pr_plot(
        data_diagnostics: list = None,
        data_observational_datasets: dict = None,
        proc_region: dict[str, list[str]] = None,
        proc_region_definition: dict[str, dict[str, tuple[float]]] = None,
        proc_region_norm: dict[str, str] = None,
        proc_sp: int = None,
        proc_ye: dict[str, list[int]] = None,
        fig_format: Literal["eps", "pdf", "png", "svg"] = None,
        fig_colors: dict = None,
        fig_linestyles: dict = None,
        fig_markers: dict = None,
        fig_panel_size: dict[str, dict[str, float | int]] = None,
        fig_ticks: dict[
            str, list[float | int] | str | None | dict[
                str, list[float | int] | str | None | dict[
                    str, list[float | int] | str | None | dict[
                        str, list[float | int] | str | None | dict[
                            str, list[float | int] | str | None]]]]] = None,
        fig_titles: dict[str, dict[str, str] | str] = None,
        panel_param: dict = None,
        **kwargs):
    #
    # -- Set to default
    #
    data_diagnostics = none_to_default(data_diagnostics, default["data_diagnostics"])
    data_observational_datasets = none_to_default(data_observational_datasets, default["data_observational_datasets"])
    proc_region = none_to_default(proc_region, default["proc_region"])
    proc_region_definition = none_to_default(proc_region_definition, default["proc_region_definition"])
    proc_region_norm = none_to_default(proc_region_norm, default["proc_region_norm"])
    proc_sp = none_to_default(proc_sp, default["proc_sp"])
    proc_ye = none_to_default(proc_ye, default["proc_ye"])
    fig_colors = none_to_default(fig_colors, default["fig_colors"])
    fig_format = none_to_default(fig_format, default["fig_format"])
    fig_linestyles = none_to_default(fig_linestyles, default["fig_linestyles"])
    fig_markers = none_to_default(fig_markers, default["fig_markers"])
    fig_panel_size = none_to_default(fig_panel_size, default["fig_panel_size"])
    fig_ticks = none_to_default(fig_ticks, default["fig_ticks"])
    fig_titles = none_to_default(fig_titles, default["fig_titles"])
    panel_param = none_to_default(panel_param, default["panel_param"])
    #
    # -- Read data
    #
    # values_netcdf = {"diagnostic": {"dataset": DataArray}}
    values_netcdf, metadata_netcdf = reader_netcdf(
        data_diagnostics=data_diagnostics, data_observational_datasets=data_observational_datasets,
        data_region={"X": (20, 380), "Y": (-60, 60)})
    #
    # -- Processing
    #
    # -- interannual anomalies
    processed = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            for typ in ["ano", "val"]:
                # list_rel = ["pur", "sea"] if "prc" in dia and typ == "ano" else ["pur"]
                list_rel = ["pur"]
                for cyc in list_rel:
                    if typ == "ano":
                        # anomalies
                        da_o = internanual_anomalies(da)
                        # select region
                        reg = proc_region_norm[dia]
                        kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                              if k1 in list(proc_region_definition[reg].keys())}
                        da_n = da_o.sel(indexers=kw)
                        # horizontal average
                        da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
                        # detrend
                        da_o, da_n = detrend(da_o, dim=dim_t), detrend(da_n, dim=dim_t)
                        # normalize
                        da_o /= da_n.std(dim=dim_t)
                        if cyc == "sea":
                            # anomalies relative to mean seasonal cycle
                            da_t = detrend(da, dim=dim_t) + da.mean(dim=dim_t)
                            monthly_climatology = da_t.groupby(str(dim_t) + ".month").mean(dim_t)
                            da_o = da_o.groupby(str(dim_t) + ".month") / monthly_climatology
                            da_o *= 100
                    else:
                        # detrend (detrending removed the mean value)
                        da_o = detrend(da, dim=dim_t)
                        # add mean values
                        da_o += da.mean(dim=dim_t)
                    # save
                    put_in_dict(processed, copy__deepcopy(da_o), "--".join([dia, "det", typ, cyc]), dat)
    for dia in list(values_netcdf.keys()):
        if dia not in ["sosstsst", "sst"]:
            continue
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            for typ in ["ano", "val"]:
                if typ == "ano":
                    # anomalies
                    da_t = internanual_anomalies(da)
                    # compute rSST
                    reg = "tron"
                    kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(proc_region_definition[reg].keys())}
                    da_tr = da_t.sel(indexers=kw)
                    da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                    da_o = copy__deepcopy(da_t) - da_tr
                    # select region
                    reg = proc_region_norm[dia]
                    kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(proc_region_definition[reg].keys())}
                    da_n = da_o.sel(indexers=kw)
                    # horizontal average
                    da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
                    # normalize
                    da_o /= da_n.std(dim=dim_t)
                else:
                    # compute rSST
                    reg = "tron"
                    kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(proc_region_definition[reg].keys())}
                    da_tr = da.sel(indexers=kw)
                    da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                    da_o = copy__deepcopy(da) - da_tr
                put_in_dict(processed, copy__deepcopy(da_o), "--".join([dia, "rel", typ, "pur"]), dat)
    processed_reg = {}
    for dia in list(processed.keys()):
        for dat in list(processed[dia].keys()):
            # array
            da = copy__deepcopy(processed[dia][dat])
            # dimensions
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            for reg in proc_region[dia.split("--")[0]]:
                l2 = ["peqe", "peqw"] if reg == "tilt" else (["psou", "pnor"] if reg == "roll" else
                                                             (["hsou", "hnor"] if reg == "dhsn" else [reg]))
                da_o = None
                for re2 in l2:
                    # select region
                    kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(proc_region_definition[re2].keys())}
                    da_t = da.sel(indexers=kw)
                    # horizontal average
                    da_t = mean_weighted(da_t, dim=("X", "Y"), skipna=True)
                    # compute region diff
                    da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                # save
                put_in_dict(processed_reg, copy__deepcopy(da_o), "--".join([dia, reg]), dat)
    # for dia in list(processed_reg.keys()):
    #     for dat, da in processed_reg[dia].items():
    #         print(dia.ljust(24), dat.ljust(10), da.shape, da.dims)
    # sst index
    # for dia1 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #     if dia1 != "sst--det--val--pur--dhsn":
    #         continue
    #     for dia2 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #         if dia2 not in ["sst--det--val--pur--n34e"]:
    #             continue
    #         for dat in sorted(list(processed_reg[dia1].keys()), key=lambda s: s.lower()):
    #             if not check_dict_levels(processed_reg, dia2, dat):
    #                 continue
    #             # arrays
    #             da1, da2 = copy__deepcopy(processed_reg[dia1][dat]), copy__deepcopy(processed_reg[dia2][dat])
    #             # index
    #             da_o = 0.24 * da1 + da2
    #             # save
    #             dia_o = copy__deepcopy(dia1).replace(str(dia1.split("--")[-1]), "indx")
    #             put_in_dict(processed_reg, copy__deepcopy(da_o), dia_o, dat)
    # # min-max
    # print("min-max")
    # for dia in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #     tmp = []
    #     for da in processed_reg[dia].values():
    #         tmp += da.values.tolist()
    #     print(dia.ljust(24), "{0:.2f}".format(round(min(tmp), 2)).rjust(10),
    #           "{0:.2f}".format(round(max(tmp), 2)).rjust(10))
    # what controls PRA?
    # print("zonal grad control PRA")
    # for dia_y in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #     if dia_y not in ["prc--det--ano--pur--n34e"]:
    #         continue
    #     for dia_x in sorted(list(processed.keys()), key=lambda s: s.lower()):
    #         if dia_x not in ["sst--det--ano--pur"]:
    #             continue
    #         print("zonal", dia_x, dia_y)
    #         dict_corr = {}
    #         t1 = datetime.now()
    #         for dat_x in sorted(list(processed[dia_x].keys()), key=lambda s: s.lower()):
    #             for dat_y in sorted(list(processed_reg[dia_y].keys()), key=lambda s: s.lower()):
    #                 # arrays
    #                 da, da_y = copy__deepcopy(processed[dia_x][dat_x]), copy__deepcopy(processed_reg[dia_y][dat_y])
    #                 # get lat-lon dimensions
    #                 dim_t = cf_dim_to_dim(da, "T")
    #                 dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
    #                 t2 = datetime.now()
    #                 print("zonal", dia_x, dia_y, dat_x.ljust(10), dat_y.ljust(10), t2.strftime("%m/%d %H-%M"))
    #                 # region average
    #                 for la1 in range(-10, -2, 1):
    #                     # region must be somewhat centered on the equator
    #                     for la2 in range(max(math__floor(abs(la1) / 2), 3), min(math__ceil(abs(la1) * 2) + 1, 11), 1):
    #                         for lo1 in range(80, 186, 5):
    #                             for lo2 in range(lo1 + 50, 236, 5):
    #                                 for lo3 in range(lo2 + 50, 286, 5):
    #                                     # mask outside region
    #                                     da_w = da.sel(indexers={dim_x: slice(*(lo1, lo2)), dim_y: slice(*(la1, la2))})
    #                                     da_e = da.sel(indexers={dim_x: slice(*(lo2, lo3)), dim_y: slice(*(la1, la2))})
    #                                     # horizontal average
    #                                     da_w = mean_weighted(da_w, dim=[dim_y, dim_x], skipna=True)
    #                                     da_e = mean_weighted(da_e, dim=[dim_y, dim_x], skipna=True)
    #                                     # zonal gradient
    #                                     da_x = da_w - da_e
    #                                     # correlation with ENSO change
    #                                     corr = float(correlation_pearson(da_x, da_y, dim=dim_t).values)
    #                                     # save correlation
    #                                     reg = "["
    #                                     for k in [la1, la2]:
    #                                         reg += str(abs(k)).rjust(2) + ("N" if k >= 0 else "S")
    #                                         if k != la2:
    #                                             reg += "-"
    #                                     reg += " ; "
    #                                     for k in [lo1, lo2, lo3]:
    #                                         reg += str(abs(k)).rjust(3) + ("E" if k >= 0 else "W")
    #                                         if k != lo3:
    #                                             reg += "-"
    #                                     reg += "]"
    #                                     put_in_dict(dict_corr, [corr], reg)
    #         dict_corr = {k: abs(float(numpy__array(v).mean())) for k, v in dict_corr.items()}
    #         dict_corr = dict(sorted(dict_corr.items(), key=lambda item: item[1]))
    #         for thr in range(10, 81, 1):
    #             tmp = {k: v for k, v in dict_corr.items() if v >= round(thr / 100, 2)}
    #             if len(list(tmp.keys())) > 500:
    #                 dict_corr = copy__deepcopy(tmp)
    #             else:
    #                 break
    #         delta_t = datetime.now() - t1
    #         hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
    #         mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
    #         ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
    #         print("zonal", dia_x, dia_y, str(hh) + ":" + str(mm) + ":" + str(ss))
    #         for k in list(dict_corr.keys()):
    #             print("zonal", dia_x, dia_y, k, "{0:.3f}".format(round(dict_corr[k], 3)).rjust(6))
    # temperature index
    # print("temperature index (anomalies)")
    # for dia1 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #     if dia1 != "sst--det--ano--pur--dhsn":
    #         continue
    #     for dia2 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #         if dia2 not in ["sst--det--ano--pur--n34e", "sst--rel--ano--pur--n34e"]:
    #             continue
    #         for dia3 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
    #             if dia3 not in ["prc--det--ano--pur--n34e"]:
    #                 continue
    #             best_c, best_r = 0, 0
    #             for dat1 in sorted(list(processed_reg[dia1].keys()), key=lambda s: s.lower()):
    #                 for dat3 in sorted(list(processed_reg[dia3].keys()), key=lambda s: s.lower()):
    #                     # array
    #                     da1, da2 = copy__deepcopy(processed_reg[dia1][dat1]), copy__deepcopy(processed_reg[dia2][dat1])
    #                     da3 = copy__deepcopy(processed_reg[dia3][dat3])
    #                     for k in range(201):
    #                         da_t = (k / 100) * da1 + da2
    #                         cor = float(correlation_pearson(da_t, da3, dim="time").values)
    #                         if abs(cor) > best_r:
    #                             best_c, best_r = copy__deepcopy(k), copy__deepcopy(cor)
    #             print(dia1, dia2, dia3, str(best_c).rjust(3), "{0:.2f}".format(round(best_r, 2)).rjust(5))
    print("temperature index (values)")
    for dia1 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
        if dia1 not in ["sst--rel--ano--pur--dhsn", "sst--rel--ano--pur--roll",
                        "sst--rel--val--pur--dhsn", "sst--rel--val--pur--roll"]:
            continue
        for dia2 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
            if dia2 not in ["sst--rel--ano--pur--n34e", "sst--rel--ano--pur--peqe", "sst--rel--ano--pur--tilt",
                            "sst--rel--val--pur--n34e", "sst--rel--val--pur--peqe", "sst--rel--val--pur--tilt"]:
                continue
            for dia3 in sorted(list(processed_reg.keys()), key=lambda s: s.lower()):
                if dia3 not in ["prc--det--ano--pur--n34e", "prc--det--val--pur--n34e"]:
                    continue
                best_c, best_r = 0, 0
                for dat1 in sorted(list(processed_reg[dia1].keys()), key=lambda s: s.lower()):
                    for dat3 in sorted(list(processed_reg[dia3].keys()), key=lambda s: s.lower()):
                        # array
                        da1, da2 = copy__deepcopy(processed_reg[dia1][dat1]), copy__deepcopy(processed_reg[dia2][dat1])
                        da3 = copy__deepcopy(processed_reg[dia3][dat3])
                        for k in range(0, 1001, 5):
                            da_t = (k / 100) * da1 + da2
                            cor = float(correlation_pearson(da_t, da3, dim="time").values)
                            if abs(cor) > best_r:
                                best_c, best_r = copy__deepcopy(k), copy__deepcopy(cor)
                print(dia1, dia2, dia3, str(best_c).rjust(3), "{0:.2f}".format(round(best_r, 2)).rjust(5))
    stop
    # -- splice time series
    dict_spliced = {}
    for dia in list(processed_reg.keys()):
        for dat in list(processed_reg[dia].keys()):
            # array
            da = copy__deepcopy(processed_reg[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # -- 1. extend time axis to December of the final year
            # time array
            time = da[dim_t]
            # extract year/month from the original time coordinate
            years, months = time.dt.year.values, time.dt.month.values
            # get start values
            start_year, start_month, start_day = years[0], months[0], time.dt.day.values[0]
            # end year
            end_year = years[-1]
            # explicitly construct every year-month combination
            full_periods = pandas.period_range(
                start=f"{start_year}-{start_month:02d}", end=f"{end_year}-12", freq="M")
            # convert PeriodIndex to timestamps: use the same day-of-month as the original data
            full_time = pandas.DatetimeIndex(
                [pandas.Timestamp(year=p.year, month=p.month, day=start_day) for p in full_periods])
            # set normalized axis to original data
            original_time = pandas.DatetimeIndex(
                [pandas.Timestamp(year=y, month=m, day=start_day) for y, m in zip(years, months)])
            da_full = da.assign_coords({dim_t: original_time})
            # add missing months as NaN
            da_full = da_full.reindex({dim_t: full_time})
            # -- 2. construct n-month rolling windows
            da_o = da_full.rolling(**{dim_t: proc_sp}, min_periods=proc_sp).construct("month")
            # -- 3. keep December endpoints
            da_o = da_o.sel({dim_t: da_o[dim_t].dt.month == 12})
            # -- 4. replace time with the corresponding year
            da_o = da_o.assign_coords(year=da_o[dim_t].dt.year, month=numpy__arange(1, proc_sp + 1))
            da_o = da_o.swap_dims({dim_t: "year"}).drop_vars(dim_t).transpose("year", "month", ...)
            # -- 5. select el nino
            # da_o = da_o.sel(indexers={"year": sorted(proc_ye["nino_ext"] + proc_ye["nino_mod"])})
            # save
            put_in_dict(dict_spliced, copy__deepcopy(da_o), dia, dat)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: scatter
    group, panel = "group_01", "panel_01"
    print("scatter", panel)
    for dia_x in sorted(list(dict_spliced.keys()), key=lambda s: s.lower()):
        # if not("sst" in dia_x or "prc--det--val" in dia_x):
        if dia_x.split("--")[-1] != "indx":
            continue
        for dia_y in sorted(list(dict_spliced.keys()), key=lambda s: s.lower()):
            if not ("prc--det--ano" in dia_y or
                    (("sst--det--val" in dia_x or "sst--rel--val" in dia_x) and "prc--det--val" in dia_y)):
                continue
            list_idx = list(range(3, 13, 1)) + list(range(1, 3, 1))
            list_mon = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
            nbr = 6
            for ii, idx in enumerate(list_idx):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + (ii % nbr)).zfill(2)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + (ii // nbr)).zfill(2)
                tuple_k = ("_".join([dia_x, dia_y]), grp, pan)
                print(dia_x.ljust(10), dia_y.ljust(10), str(ii).rjust(2), list_mon[idx - 1], tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], [dia_x, dia_y]
                for vv, d1 in zip(l1, l2):
                    if check_dict_levels(fig_ticks, d1, panel):
                        for k1, k2 in fig_ticks[d1][panel].items():
                            k3 = str(vv) + str(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
                            if isinstance(tmp, str) and k3 in ["x_nam", "y_nam"]:
                                d2 = d1.split("--")[0]
                                tmp = tmp.replace("UNITS", metadata_netcdf[d2]["units"])
                                tmp = tmp.replace(" ()", "")
                            if (k3 == "x_nam" and len(list_idx) - ii > nbr) or (
                                    k3 == "y_nam" and ii % nbr != 0):
                                tmp = ""
                            put_in_dict(figure_axes, tmp, *tuple_k + (k3,))
                dt = {}
                if check_dict_levels(figure_axes, *tuple_k):
                    dt = read_from_dict(figure_axes, *tuple_k)
                # test possibility to plot text / legend
                do_legend = False
                if "x_lim" in list(dt.keys()) and "y_lim" in list(dt.keys()) and dt["x_lim"] is not None and \
                        dt["y_lim"] is not None:
                    do_legend = True
                # -- title
                put_in_dict(plot_data, list_mon[idx - 1], *tuple_k + ("title_col",))
                # -- marker
                lc, lm, ls, lw, lx, ly, lz = [], [], [], [], [], [], []
                arr_x, arr_y = [], []
                for dat_x in sorted(list(dict_spliced[dia_x].keys()), key=lambda s: s.lower()):
                    for dat_y in sorted(list(dict_spliced[dia_y].keys()), key=lambda s: s.lower()):
                        da_x = dict_spliced[dia_x][dat_x].sel(indexers={"month": idx}).values.tolist()
                        da_y = dict_spliced[dia_y][dat_y].sel(indexers={"month": idx}).values.tolist()
                        lc += [fig_colors[dat_x] if dat_x in list(fig_colors.keys()) else "cyan"] * len(da_x)
                        lm += [fig_markers[dat_y] if dat_y in list(fig_markers.keys()) else "S"] * len(da_x)
                        ls += [50] * len(da_x)
                        lw += [0.5] * len(da_x)
                        arr_x += copy__deepcopy(da_x)
                        arr_y += copy__deepcopy(da_y)
                        lz += [numpy__random__randint(1, 9) for _ in range(len(da_x))]
                lx, ly = copy__deepcopy(arr_x), copy__deepcopy(arr_y)
                plot_type = "mar"
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lm), *tuple_k + (str(plot_type) + "_m",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_s",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- curve
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                ln = {}
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # x = 0 and y = 0
                    for n1, k1 in zip(["x", "y"], [dt["x_lim"], dt["y_lim"]]):
                        if k1[0] < 0 < k1[1]:
                            lc += ["k"]
                            ls += [":"]
                            lw += [1]
                            lx += [[0] * 2 if n1 == "x" else dt["x_lim"]]
                            ly += [dt["y_lim"] if n1 == "x" else [0] * 2]
                            lz += [11]
                    # regression
                    ln = linear_regression(numpy__array(arr_x), numpy__array(arr_y))
                    xx = [x1 + 5 * dx, x2 - 5 * dx]
                    lc += ["k"]
                    ls += ["-"]
                    lw += [2]
                    lx += [xx]
                    ly += [[ln["s"] * k + ln["i"] for k in xx]]
                    lz += [12]
                plot_type = "cur"
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- text
                lc, lf, lh, lt, lv, lx, ly = [], [], [], [], [], [], []
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    # regression
                    if "p" in list(ln.keys()) and "r" in list(ln.keys()) and "s" in list(ln.keys()):
                        list_ln = ["r", "s"]
                        for k1, k2 in enumerate(list_ln):
                            lc += ["k"] * 2
                            lf += [15] * 2
                            lh += ["left", "right"]
                            lt += [str(k2) + "=", "{0:.2f}".format(round(ln[k2], 2))]
                            lv += ["center"] * 2
                            lx += [x1 + 2 * dx, x1 + 30 * dx]
                            ly += [y2 - (k1 * 8 + 15) * dy] * 2
                plot_type = "text"
                if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                    put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                    put_in_dict(plot_data, copy__deepcopy(lv), *tuple_k + (str(plot_type) + "_va",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
    #
    # -- Plot
    #
    # output plot directory (relative to current file directory)
    figure_directory = "/".join(os__path__dirname(__file__).split("/")[:-2]) + "/figures"
    # figure name
    figure_name = __file__.split("/")[-1].split(".")[0]
    # figure loop
    for dia in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dia].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dia)))
        # plot
        fig_basic(plot_data[dia], list_names, 1, figure_axes[dia], fig_format, figure_name_and_path,
                  figure_panel_size[dia], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e16_scatter_rsst_pr_plot()
