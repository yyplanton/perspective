# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Hovmoellers of 2026 vs. 1997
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

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.xarray_base import numpy__array, cf_dim_to_dim, concatenate, mean_weighted
from perspective.wrapper.xarray_tools import detrend, internanual_anomalies, splice
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst", "taux", "t300"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "sst": ["GODAS", "ORAS5"],
        "t300": ["GODAS", "ORAS5"],
        "taux": ["GODAS", "ORAS5"],
    },
    #
    # -- Data processing
    #
    # splice time series: int
    "proc_sp": 2,
    # select year
    "proc_ye": {
        "nino_mod": [1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1982, 1997, 2015, 2026],
    },
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "equa": {"X": (120, 275), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "peqe": {"X": (180, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 180), "Y": (-5, 5)},
        "trop": {"Y": (-20, 20)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "sst": ["equa"],
        "t300": ["equa"],
        "taux": ["equa"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "equa",
        "nhf": "n34e",
        "olr": "equa",
        "prc": "equa",
        "ssh": "equa",
        "sst": "n34e",
        "taux": "n40e",
        "t300": "equa",
    },
    #
    # -- Figure
    #
    # figure format: eps, pdf, png, svg
    "fig_format": "pdf",
    # size of each panel
    "fig_panel_size": {
        "frac": {"x": 0.25, "y": 0.25},
        "panel_01": {"x_delt": 5, "x_size": 12, "y_delt": 5, "y_size": 18},
        "panel_11": {"x_delt": 8, "x_size": 12, "y_delt": 5, "y_size": 18},
    },
    # colors
    "fig_colors": {
        "1972": "green",
        "1982": "b",
        "1997": "peru",
        "2015": "darkorchid",
        "2026": "r",
        "other": "grey",
    },
    # line styles
    "fig_linestyles": {
        "1972": "-.",
        "1982": ":",
        "1997": "--",
        "2015": "-.",
        "2026": "-",
        "other": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "sst--equa--ano--det": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": [-1, 1],
                "hov_l2_tic": [-1, 1],
            },
        },
        "sst--equa--ano--raw": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": [-1, 1],
                "hov_l2_tic": [-1, 1],
            },
        },
        "sst--equa--ano--rel": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": [-1, 1],
                "hov_l2_tic": [-1, 1],
            },
        },
        "sst--equa--val--det": {
            "panel_01": {
                "hov_c_cbar": "cmo.thermal",
                "hov_c_nam": "",
                # "hov_c_tic": [round(k / 10, 1) for k in range(210, 311, 25)],
                "hov_c_tic": list(range(22, 31, 2)),
                "hov_l1_tic": [29, 30],
                "hov_l2_tic": [29, 30],
            },
        },
        "sst--equa--val--raw": {
            "panel_01": {
                "hov_c_cbar": "cmo.thermal",
                "hov_c_nam": "",
                # "hov_c_tic": [round(k / 10, 1) for k in range(210, 311, 25)],
                "hov_c_tic": list(range(22, 31, 2)),
                "hov_l1_tic": [29, 30],
                "hov_l2_tic": [29, 30],
            },
        },
        "sst--equa--val--rel": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": [-1, 1],
                "hov_l2_tic": [-1, 1],
            },
        },
        "t300--equa--ano--det": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": [-1, 1],
                "hov_l2_tic": [-1, 1],
            },
        },
        "t300--equa--ano--raw": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": [-1, 1],
                "hov_l2_tic": [-1, 1],
            },
        },
        "taux--equa--ano--det": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-6, 7, 3)),
                "hov_l1_tic":[-2, 2],
                "hov_l2_tic": [-2, 3],
            },
        },
        "taux--equa--ano--raw": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-6, 7, 3)),
                "hov_l1_tic":[-2, 2],
                "hov_l2_tic": [-2, 2],
            },
        },
        "longitude": {
            "panel_01": {
                "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                        for k in list(range(130, 291, 50))],
                "lim": [120, 280],
                "nam": "",
                "tic": list(range(130, 291, 50)),
            },
        },
        "month": {
            "panel_01": {
                "lab": [str(k2) + "$_{ "+ str(((k1 + 1) // 12) - 1) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 2)
                        if k1 % 3 == 0],
                "lim": [9, 24],
                "nam": "",
                "nbr_minor": 2,
                "tic": list(range(1, 25, 3)),
            },
        },
    },
    # titles
    "fig_titles": {
        "sst--equa--ano--det": "det. SSTA ($^\\circ$C)",
        "sst--equa--ano--raw": "SSTA ($^\\circ$C)",
        "sst--equa--ano--rel": "rSSTA ($^\\circ$C)",
        "sst--equa--val--det": "det. SST ($^\\circ$C)",
        "sst--equa--val--raw": "SST ($^\\circ$C)",
        "sst--equa--val--rel": "rSST ($^\\circ$C)",
        "t300--equa--ano--det": "det. T300A ($^\\circ$C)",
        "t300--equa--ano--raw": "T300A ($^\\circ$C)",
        "taux--equa--ano--det": "det. TauxA (10$^{-2}$ Pa)",
        "taux--equa--ano--raw": "TauxA (10$^{-2}$ Pa)",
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
def e32_hovmoellers_plot(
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
    print("reader_netcdf", list(values_netcdf.keys()))
    # adjust time and units
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            del values_netcdf[dia][dat]
            # units
            if dat == "GODAS":
                da = da.where(da < 1000).where(da > -1000)
            elif dat == "HadISST":
                da = da.where(da < 400).where(da > -100)
            if dia == "sst" and float(da.max(skipna=True).values) > 100:
                da -= 273.15
            elif dia == "ssh":
                da *= 10
            elif dia == "taux":
                da *= 100
            # new time
            dim_t = cf_dim_to_dim(da, "T")
            time = pandas.DatetimeIndex(da[dim_t].values)
            new_time = pandas.to_datetime({"year": time.year, "month": time.month, "day": 1})
            da = da.assign_coords({dim_t: numpy__array(new_time)})
            if dim_t != "time":
                da = da.rename(new_name_or_name_dict={dim_t: "time"})
            dims = list(set(list(da.coords)) - set(list(da.dims)))
            if len(dims) > 0:
                da = da.drop_vars(dims)
            # save
            put_in_dict(values_netcdf, copy__deepcopy(da), dia, dat)
    #
    # -- Processing
    #
    dict_processed = {}
    # -- mean state
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # raw
            put_in_dict(dict_processed, copy__deepcopy(da), "val", "raw", dia, dat)
            # relative value
            kw = {k2: slice(*proc_region_definition["trop"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition["trop"].keys())}
            da_o = copy__deepcopy(da) - mean_weighted(da.sel(indexers=kw), dim=("X", "Y"), skipna=True)
            put_in_dict(dict_processed, copy__deepcopy(da_o), "val", "rel", dia, dat)
            # detrended
            da = detrend(da, dim=dim_t)
            put_in_dict(dict_processed, copy__deepcopy(da), "val", "det", dia, dat)
    # -- interannual anomalies
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # anomalies
            da = internanual_anomalies(da)
            # raw
            put_in_dict(dict_processed, copy__deepcopy(da), "ano", "raw", dia, dat)
            # relative value
            kw = {k2: slice(*proc_region_definition["trop"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition["trop"].keys())}
            da_tr = mean_weighted(da.sel(indexers=kw), dim=("X", "Y"), skipna=True)
            da_o = copy__deepcopy(da) - da_tr
            da_o *= da.std(dim=dim_t) / da_o.std(dim=dim_t)
            put_in_dict(dict_processed, copy__deepcopy(da_o), "ano", "rel", dia, dat)
            # detrended
            da = detrend(da, dim=dim_t)
            put_in_dict(dict_processed, copy__deepcopy(da), "ano", "det", dia, dat)
    # -- region average
    print("region")
    dict_processed_reg = {}
    for val in list(dict_processed.keys()):
        for det in list(dict_processed[val].keys()):
            for dia in list(dict_processed[val][det].keys()):
                for dat in list(dict_processed[val][det][dia].keys()):
                    # array
                    da = copy__deepcopy(dict_processed[val][det][dia][dat])
                    # dimensions
                    dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                    for reg in proc_region[dia]:
                        l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                        da_o = None
                        for re2 in l2:
                            # select region
                            kw = {k2: slice(*proc_region_definition[re2][k1])
                                  for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                                  if k1 in list(proc_region_definition[re2].keys())}
                            da_t = da.sel(indexers=kw)
                            # horizontal average
                            da_t = mean_weighted(da_t, dim="Y", skipna=True)
                            # compute region diff
                            da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                        # save
                        lk = (val, det, "--".join([dia, reg]), dat)
                        put_in_dict(dict_processed_reg, copy__deepcopy(da_o), *lk)
    # splice time series
    print("splice")
    dict_spliced = {}
    for val in list(dict_processed_reg.keys()):
        for det in list(dict_processed_reg[val].keys()):
            for dia in list(dict_processed_reg[val][det].keys()):
                for dat in list(dict_processed_reg[val][det][dia].keys()):
                    # array
                    da = copy__deepcopy(dict_processed_reg[val][det][dia][dat])
                    # dimensions
                    dim_t = cf_dim_to_dim(da, "T")
                    # splice time series
                    da = splice(da, alignment="center", dim=dim_t, freq="M", window=proc_sp)
                    # select extreme el nino
                    da = da.sel(indexers={"year": sorted(proc_ye["nino_ext"])})
                    # save
                    put_in_dict(dict_spliced, copy__deepcopy(da).compute(), val, det, dia, dat)
    # -- dataset average
    print("concatenate")
    to_plot = {}
    for val in list(dict_spliced.keys()):
        for det in list(dict_spliced[val].keys()):
            for dia in list(dict_spliced[val][det].keys()):
                # concatenate datasets
                da = tuple(da for dat, da in dict_spliced[val][det][dia].items())
                da = concatenate(da, "dataset").mean(dim="dataset").compute()
                # average
                # print("concatenate", val, det, dia.ljust(10), da.shape, da.dims)
                print("concatenate", val, det, dia.ljust(10),
                      "{0:.2f}".format(round(float(da.min(skipna=True)), 2)).rjust(10),
                      "{0:.2f}".format(round(float(da.max(skipna=True)), 2)).rjust(10))
                # save
                put_in_dict(to_plot, copy__deepcopy(da), val, det, dia)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: hovmoellers
    group, panel = "group_01", "panel_01"
    print("hovmoellers", panel)
    for t1, t2 in zip(["raw", "det", "rel"], ["raw", "det", "det"]):
        list_grp1 = [("sst--equa", "sst--equa"), ("taux--equa", "t300--equa")]
        list_grp2, list_grp3 = [("val", "ano"), ("ano", "ano")], [(t1, t1), (t2, t2)]
        list_yea = [1997, 2026]
        for ii, (list_dia, list_val, list_det) in enumerate(zip(list_grp1, list_grp2, list_grp3)):
            jj = -1
            for yea in list_yea:
                for kk, (dia, val, det) in enumerate(zip(list_dia, list_val, list_det)):
                    jj += 1
                    tp = "panel_11" if kk + 1 == len(list_dia) else "panel_01"
                    pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                    grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                    tuple_k = ("_".join([t1, t2]), grp, pan)
                    print(t1, t2, yea, dia.ljust(10), val, det, tuple_k)
                    # panel size
                    tk = tuple_k[:-2]
                    if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                        put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[tp]), *tk + (pan,))
                        for k1, k2 in fig_panel_size.items():
                            if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                                put_in_dict(figure_panel_size, k2, *tk + (k1,))
                    # panel axes definition
                    dia_t = "--".join([dia, val, det])
                    l1, l2 = ["x_", "y_", "z_"], ["longitude", "month", dia_t]
                    for vv, dd in zip(l1, l2):
                        if check_dict_levels(fig_ticks, dd, panel):
                            for k1, k2 in fig_ticks[dd][panel].items():
                                k3 = str(vv) + str(k1) if vv != "z_" else copy__deepcopy(k1)
                                if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                    continue
                                tmp = copy__deepcopy(k2)
                                if kk != 0 and k3 == "y_lab" and isinstance(tmp, list):
                                    tmp = [""] * len(tmp)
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
                    tmp = fig_titles[dia_t] if dia_t in list(fig_titles.keys()) else copy__deepcopy(dia_t)
                    put_in_dict(plot_data, tmp, *tuple_k + ("title_col",))
                    # -- hovmoeller
                    da_s = to_plot[val][det][dia].sel(indexers={"year": yea})
                    leg = "right"
                    da_l1 = copy__deepcopy(da_s)
                    ct1 = "l1"
                    dd_l1 = {
                        "colors": ["k"] * len(dt["hov_" + str(ct1) + "_tic"]),
                        "linestyles": ["-" if k >= 0 else "--" for k in dt["hov_" + str(ct1) + "_tic"]],
                        "linewidths": [1 if k != 0 else 2 for k in dt["hov_" + str(ct1) + "_tic"]],
                    }
                    plot_type = "hov"
                    put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(da_l1), *tuple_k + (str(plot_type) + "_" + str(ct1),))
                    put_in_dict(plot_data, copy__deepcopy(dd_l1), *tuple_k + ("kwargs_" + str(ct1),))
                    put_in_dict(plot_data, copy__deepcopy(leg), *tuple_k + ("legend_position",))
                    # -- curve
                    lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                    # if isinstance(do_legend, bool) and do_legend:
                    #     # horizontal lines
                    #     for ll in [16, 21]:
                    #         lc += ["limegreen"]
                    #         ls += ["--"]
                    #         lw += [2]
                    #         lx += [dt["x_lim"]]
                    #         ly += [[ll] * 2]
                    #         lz += [10]
                    #     # vertical lines
                    #     for ll in [190]:
                    #         lc += ["limegreen"]
                    #         ls += ["--"]
                    #         lw += [2]
                    #         lx += [[ll] * 2]
                    #         ly += [dt["y_lim"]]
                    #         lz += [10]
                    plot_type = "cur"
                    if len(lx) > 0 and len(lx) == len(ly):
                        put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                        put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                        put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                        put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                        put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                        put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                    # -- text
                    lc, lf, lh, lt, lv, lw, lx, ly = [], [], [], [], [], [], [], []
                    if isinstance(do_legend, bool) and do_legend:
                        df = read_from_dict(figure_panel_size, *tk)
                        x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                        dx = (x2 - x1) / (100 * df[pan]["x_size"] * df["frac"]["x"])
                        dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                        # variable
                        if ii == 0 and kk == 0:
                            # plot size
                            x1_d, x1_s = fig_panel_size[panel]["x_delt"], fig_panel_size[panel]["x_size"]
                            # add to text
                            lc += ["k"]
                            lf += [30]
                            lh += ["center"]
                            lt += [str(yea)]
                            lv += ["bottom"]
                            lw += ["bold"]
                            a1 = (x1_d + x1_s) * len(list_dia) - x1_d
                            lx += [x1 + (a1 / (2 * x1_s)) * (x2 - x1) + 6 * dx]
                            ly += [y2 + 5 * dy]
                    plot_type = "text"
                    if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                        put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                        put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                        put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                        put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                        put_in_dict(plot_data, copy__deepcopy(lv), *tuple_k + (str(plot_type) + "_va",))
                        put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_w",))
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
    for tt in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[tt].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", tt)))
        # plot
        fig_basic(plot_data[tt], list_names, 1, figure_axes[tt], fig_format, figure_name_and_path,
                  figure_panel_size[tt], fig_title_bool=False, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e32_hovmoellers_plot()
