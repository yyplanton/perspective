# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Time series of seasonal cycles
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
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
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.xarray_base import cf_dim_to_dim, mean_weighted
from perspective.wrapper.xarray_tools import detrend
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
    "proc_sp": 24,
    # select year
    "proc_ye": {
        "nino_mod": [1976, 1977, 1979, 1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1972, 1982, 1997, 2015, 2026],
    },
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
        "prc": ["pequ", "peqe", "n34e", "n30e", ],
        "sst": ["dhsn", "pequ", "peqe", "tilt", "roll", "n34e", "n30e"],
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
        "panel_01": {"x_delt": 4, "x_size": 12, "y_delt": 2, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "prc": "b",
        "sst": "r",
    },
    # line styles
    "fig_linestyles": {
        # datasets
        "COBE2": "--",
        "CMAP": "--",
        "ERSSTv5": "-",
        "GPCPv2.3": "-",
        "HadISST": "-.",
        # variables
        "prc": "--",
        "sst": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "prc--det--n30e": {
            "panel_01": {
                "lim": [0, 12],
                "nam": "det. N3 PR (mm.day$^{-1}$)",
                "tic": list(range(0, 13, 3))
            },
        },
        "prc--det--n34e": {
            "panel_01": {
                "lim": [0, 14],
                "nam": "det. N3.4 PR (mm.day$^{-1}$)",
                "tic": [round(k / 10, 1) for k in range(0, 141, 35)],
            },
        },
        "prc--det--peqe": {
            "panel_01": {
                "lim": [0, 12],
                "nam": "det. East EP PR (mm.day$^{-1}$)",
                "tic": list(range(0, 13, 3))
            },
        },
        "prc--det--pequ": {
            "panel_01": {
                "lim": [1.7, 8.5],
                "nam": "det. EP PR (mm.day$^{-1}$)",
                "tic": [round(k / 10, 1) for k in range(17, 86, 17)],
            },
        },
        "sst--det--dhsn": {
            "panel_01": {
                "lim": [-3.0, 3.0],
                "nam": "det. South-North SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "sst--det--n30e": {
            "panel_01": {
                "lim": [23.5, 29.5],
                "nam": "det. N3 SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(235, 296, 15)],
            },
        },
        "sst--det--n34e": {
            "panel_01": {
                "lim": [24.8, 29.6],
                "nam": "det. N3.4 SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(248, 297, 12)],
            },
        },
        "sst--det--peqe": {
            "panel_01": {
                "lim": [23.5, 29.5],
                "nam": "det. East EP SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(235, 296, 15)],
            },
        },
        "sst--det--pequ": {
            "panel_01": {
                "lim": [26., 29.2],
                "nam": "det. EP SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(260, 293, 8)],
            },
        },
        "sst--det--roll": {
            "panel_01": {
                "lim": [-2.8, 2.8],
                "nam": "South-North SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-28, 29, 14)],
            },
        },
        "sst--det--tilt": {
            "panel_01": {
                "lim": [-4.8, 1.6],
                "nam": "det. East-West SST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-48, 17, 16)],
            },
        },
        "sst--rel--dhsn": {
            "panel_01": {
                "lim": [-3.6, 1.2],
                "nam": "South-North rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-36, 13, 12)],
            },
        },
        "sst--rel--n30e": {
            "panel_01": {
                "lim": [-6, 2],
                "nam": "N3 rSST ($^\circ$C)",
                "tic": list(range(-6, 3, 2)),  # [round(k / 10, 1) for k in range(235, 296, 15)],
            },
        },
        "sst--rel--n34e": {
            "panel_01": {
                "lim": [-3.0, 3.0],
                "nam": "N3.4 rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "sst--rel--peqe": {
            "panel_01": {
                "lim": [-6, 2],
                "nam": "East EP rSST ($^\circ$C)",
                "tic": list(range(-6, 3, 2)),  # [round(k / 10, 1) for k in range(235, 296, 15)],
            },
        },
        "sst--rel--pequ": {
            "panel_01": {
                "lim": [-1.8, 1.8],
                "nam": "EP rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-18, 19, 9)],  # list(range(-2, 3, 1)),  #
            },
        },
        "sst--rel--roll": {
            "panel_01": {
                "lim": [-3.0, 3.0],
                "nam": "South-North rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "sst--rel--tilt": {
            "panel_01": {
                "lim": [-5.1, 1.7],
                "nam": "East-West rSST ($^\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-51, 18, 17)],
            },
        },
        "month": {
            "panel_01": {
                "lab": [str(k2) + "$_{ " + str((k1 + 1) // 12) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 2)
                        if k1 % 3 == 0],
                "lim": [1, 24],
                "nam": "",
                "nbr_minor": 2,
                "tic": list(range(1, 25, 3)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "other": "mod. El Nino",
        # regions
        "dhsn": "South minus North tropic",
        "n30e": "Nino3",
        "n34e": "Nino3.4",
        "n40e": "Nino4",
        "peqe": "East EP [5S/N - 80-155$^\circ$W]",
        "pequ": "EP [5S/N - 120$^\circ$E-80$^\circ$W]",
        "peqw": "West EP [5S/N - 120$^\circ$E-155$^\circ$W]",
        "roll": "South minus North Pac.",
        "tilt": "East minus West EP",
        # variables
        "prc--det--n30e": "Nino3 PR",
        "prc--det--n34e": "Nino3.4 PR",
        "prc--det--n40e": "Nino4 PR",
        "prc--det--peqe": "East EP PR",
        "prc--det--pequ": "EP PR",
        "sst--det--dhsn": "South minus North tropic SST",
        "sst--det--n30e": "Nino3 SST",
        "sst--det--n34e": "Nino3.4 SST",
        "sst--det--n40e": "Nino4 SST",
        "sst--det--peqe": "East EP SST",
        "sst--det--pequ": "EP SST",
        "sst--det--roll": "North minus South Pac. SST",
        "sst--det--tilt": "East minus West EP SST",
        "sst--rel--dhsn": "South minus North tropic rSST",
        "sst--rel--n30e": "Nino3 rSST",
        "sst--rel--n34e": "Nino3.4 rSST",
        "sst--rel--n40e": "Nino4 rSST",
        "sst--rel--peqe": "East EP rSST",
        "sst--rel--pequ": "EP rSST",
        "sst--rel--roll": "North minus South Pac. rSST",
        "sst--rel--tilt": "East minus West EP rSST",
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
def e17_time_series_seasonal_cycle_plot(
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
        data_region={"X": (20, 380), "Y": (-20, 20)})
    #
    # -- Processing
    #
    # -- detrend
    processed = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # detrend
            da = detrend(da, dim=dim_t) + da.mean(dim=dim_t)
            # save
            put_in_dict(processed, copy__deepcopy(da), "--".join([dia, "det"]), dat)
    for dia in list(values_netcdf.keys()):
        if dia not in ["sosstsst", "sst"]:
            continue
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # compute rSST
            reg = "tron"
            kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition[reg].keys())}
            da_tr = da.sel(indexers=kw)
            da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
            da_o = copy__deepcopy(da) - da_tr
            # adjust variance
            da_o *= da.var(dim=dim_t, skipna=True) / da_o.var(dim=dim_t, skipna=True)
            # save
            put_in_dict(processed, copy__deepcopy(da_o), "--".join([dia, "rel"]), dat)
    # -- splice time series
    dict_spliced = {}
    for dia in list(processed.keys()):
        for dat in list(processed[dia].keys()):
            # array
            da = copy__deepcopy(processed[dia][dat])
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
            add_y = proc_sp // 12 - 1 if proc_sp % 12 == 0 else 0
            end_year += add_y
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
            da_o = da_o.assign_coords(year=da_o[dim_t].dt.year - add_y, month=numpy__arange(1, proc_sp + 1))
            da_o = da_o.swap_dims({dim_t: "year"}).drop_vars(dim_t).transpose("year", "month", ...)
            # -- 5. select el nino
            # da_o = da_o.sel(indexers={"year": sorted(proc_ye["nino_ext"] + proc_ye["nino_mod"])})
            # save
            put_in_dict(dict_spliced, copy__deepcopy(da_o), dia, dat)
    # -- regional mean
    dict_spliced_reg = {}
    for dia in list(dict_spliced.keys()):
        for dat in list(dict_spliced[dia].keys()):
            # array
            da = copy__deepcopy(dict_spliced[dia][dat])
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
                put_in_dict(dict_spliced_reg, copy__deepcopy(da_o), "--".join([dia, reg]), dat)
    # min-max
    # for dia in sorted(list(dict_spliced_reg.keys()), key=lambda s: s.lower()):
    #     tmp = []
    #     for da in dict_spliced_reg[dia].values():
    #         tmp += [float(da.min(skipna=True).values), float(da.max(skipna=True).values)]
    #     print(dia.ljust(14), "{0:.2f}".format(round(min(tmp), 2)).rjust(10),
    #           "{0:.2f}".format(round(max(tmp), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    list_typ = sorted(list(set([k.split("--")[1] for k in list(dict_spliced_reg.keys())
                                if k.split("--")[0] == "sst"])), key=lambda s: s.lower())
    for typ in list_typ:
        list_dia_x = [k for k in list(dict_spliced_reg.keys()) if k.split("--")[:2] == ["sst", typ]]
        list_dia_y = [k for k in list(dict_spliced_reg.keys()) if k.split("--")[0] == "prc"]
        for ii, dia_x in enumerate(list_dia_x):
            for jj, dia_y in enumerate(list_dia_y):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                tuple_k = (typ, grp, pan)
                print(dia_x.ljust(14), dia_y.ljust(14), tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_", "y2_"], ["month", dia_x, dia_y]
                for vv, d1 in zip(l1, l2):
                    if not check_dict_levels(fig_ticks, d1, panel):
                        continue
                    for k1, k2 in fig_ticks[d1][panel].items():
                        k3 = str(vv) + str(k1)
                        if k3 in ["y_lab", "y2_lab"]:
                            continue
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                            continue
                        tmp = copy__deepcopy(k2)
                        if k1 == "nam":
                            tmp = ""
                        put_in_dict(figure_axes, copy__deepcopy(tmp), *tuple_k + (k3,))
                        if k3 in ["y_tic", "y2_tic"]:
                            tmp = [""] * len(tmp)
                            put_in_dict(figure_axes, copy__deepcopy(tmp), *tuple_k + (str(vv) + "lab",))
                dt = {}
                if check_dict_levels(figure_axes, *tuple_k):
                    dt = read_from_dict(figure_axes, *tuple_k)
                # test possibility to plot text / legend
                do_legend = False
                if "x_lim" in list(dt.keys()) and "y_lim" in list(dt.keys()) and dt["x_lim"] is not None and \
                        dt["y_lim"] is not None:
                    do_legend = True
                # -- title
                if ii == 0:
                    val = fig_titles[dia_y] if dia_y in list(fig_titles.keys()) else copy__deepcopy(dia_y)
                    put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                if jj == 0:
                    val = fig_titles[dia_x] if dia_x in list(fig_titles.keys()) else copy__deepcopy(dia_x)
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                # -- curve 1
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                for dat, da in dict_spliced_reg[dia_x].items():
                    lc += [
                        fig_colors[dia_x.split("--")[0]] if dia_x.split("--")[0] in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[dat] if dat in list(fig_linestyles.keys()) else ":"]
                    lw += [3]
                    lx += [da["month"].values]
                    ly += [da.mean(dim="year").values]
                    lz += [2]
                    lc += ["firebrick"]
                    ls += [fig_linestyles[dat] if dat in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["month"].values]
                    ly += [da.sel(indexers={"year": 1997}).values]
                    lz += [3]
                list_leg = sorted(list(fig_linestyles.keys()), key=lambda s: s.lower())
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # y = 0
                    if y1 < 0 < y2:
                        lc += ["k"]
                        ls += [":"]
                        lw += [1]
                        lx += [dt["x_lim"]]
                        ly += [[0] * 2]
                        lz += [10]
                    # legend
                    # for kk, leg in enumerate(list_leg):
                    #     lc += [fig_colors[leg] if leg in list(fig_colors.keys()) else "k"]
                    #     ls += [fig_linestyles[leg] if leg in list(fig_linestyles.keys()) else ":"]
                    #     lw += [3]
                    #     lx += [[x1 + (kk * 35 + 2) * dx, x1 + (kk * 35 + 10) * dx]]
                    #     ly += [[y1 + 5 * dy] * 2]
                    #     lz += [1]
                plot_type = "cur"
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- curve 2
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                for dat, da in dict_spliced_reg[dia_y].items():
                    lc += [
                        fig_colors[dia_y.split("--")[0]] if dia_y.split("--")[0] in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[dat] if dat in list(fig_linestyles.keys()) else ":"]
                    lw += [3]
                    lx += [da["month"].values]
                    ly += [da.mean(dim="year").values]
                    lz += [2]
                    lc += ["dodgerblue"]
                    ls += [fig_linestyles[dat] if dat in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["month"].values]
                    ly += [da.sel(indexers={"year": 1997}).values]
                    lz += [3]
                plot_type = "cur2"
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- text
                lc, lf, lh, lr, lt, lv, lx, ly = [], [], [], [], [], [], [], []
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    # for kk, yy in enumerate(list_leg):
                    #     lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                    #     lf += [15]
                    #     lh += ["left"]
                    #     lt += [fig_titles[yy] if yy in list(fig_titles.keys()) else yy]
                    #     lv += ["center"]
                    #     lx += [x1 + 22 * dx if yy == "other" else x1 + (kk * 35 + 12) * dx]
                    #     ly += [y2 - 5 * dy if yy == "other" else y1 + 5 * dy]
                    # axes
                    l1, l2 = ["y_", "y2_"], [dia_x, dia_y]
                    for vv, d1 in zip(l1, l2):
                        d2 = d1.split("--")[0]
                        if not check_dict_levels(fig_ticks, d1, panel):
                            continue
                        for k1, k2 in fig_ticks[d1][panel].items():
                            if k1 not in ["nam", "tic"]:
                                continue
                            k3 = str(vv) + str(k1)
                            tmp = copy__deepcopy(k2)
                            if k3 == "y_nam" and jj != 0:
                                tmp = ""
                            if not ((k1 in ["tic"] and isinstance(tmp, list)) or (
                                    k1 in ["nam"] and isinstance(tmp, str))):
                                continue
                            tmp = [tmp] if isinstance(tmp, str) else copy__deepcopy(tmp)
                            lc += [fig_colors[d2] if d2 in list(fig_colors.keys()) else "cyan"] * len(tmp)
                            lf += [15] * len(tmp)
                            lh += ["left" if k3 == "y2_tic" else "right"] * len(tmp)
                            lr += [90 if k1 == "nam" else 0] * len(tmp)
                            lt += copy__deepcopy([str(k) for k in tmp])
                            lv += ["center"] * len(tmp)
                            if k1 in ["tic"]:
                                lx += [x1 - 5 * dx if vv == "y_" else x2 + 5 * dx] * len(tmp)
                                ly += [y1 + (k4 - min(dt[str(vv) + "lim"])) * (y2 - y1) /
                                       (max(dt[str(vv) + "lim"]) - min(dt[str(vv) + "lim"])) for k4 in tmp]
                            else:
                                lx += [x1 - 20 * dx if vv == "y_" else x2 + 30 * dx] * len(tmp)
                                ly += [(y1 + y2) / 2] * len(tmp)
                plot_type = "text"
                if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                    put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                    put_in_dict(plot_data, copy__deepcopy(lr), *tuple_k + (str(plot_type) + "_r",))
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
    for k in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[k].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", k)))
        # plot
        fig_basic(plot_data[k], list_names, 1, figure_axes[k], fig_format, figure_name_and_path,
                  figure_panel_size[k], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e17_time_series_seasonal_cycle_plot()
