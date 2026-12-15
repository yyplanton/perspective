# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Hovmoellers of decadal variability of the atmospheric feedbacks (SSTA-OLRA, SSTA-PRA)
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from datetime import datetime
from os.path import dirname as os__path__dirname
from os.path import join as os__path__join
import sys
from typing import Literal

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.xarray_base import cf_dim_to_dim, mean_weighted, concatenate
from perspective.wrapper.xarray_tools import numpy__array, cross_linear_regression, detrend, internanual_anomalies
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst", "olr", "prc", "taux"],
    # "data_diagnostics": ["sst", "taux"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "olr": ["NOAA-OLRv03r00"],
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "HadISST", "GODAS", "ORAS5"],
        "taux": ["GODAS", "ORAS5"],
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
        "equa": {"X": (100, 300), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "olr": ["equa"],
        "prc": ["equa"],
        "sst": ["n34e"],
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
        "panel_01": {"x_delt": 2, "x_size": 12, "y_delt": 2, "y_size": 18},
    },
    # colors
    "fig_colors": {},
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "ano___sst--n34e___olr": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "W.m$^{-2}$.K$^{-1}$",
                "hov_c_tic": list(range(-20, 21, 10)),
                "hov_l1_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
                "hov_l2_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
            },
        },
        "ano___sst--n34e___prc": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "mm.day$^{-1}$.K$^{-1}$",
                "hov_c_tic": [round(k / 10, 1) for k in range(-34, 35, 17)],
                "hov_l1_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 100, 2) for k in range(-65, 66, 130)]),
                "hov_l2_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 100, 2) for k in range(-65, 66, 130)]),
            },
        },
        "ano___sst--n34e___taux": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "10$^{-3}$ Pa.K$^{-1}$",
                "hov_c_tic": list(range(-18, 19, 9)),  # list(range(-16, 17, 8)),  #
                "hov_l1_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
                "hov_l2_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
            },
        },
        "det___sst--n34e___olr": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "W.m$^{-2}$.K$^{-1}$",
                "hov_c_tic": list(range(-20, 21, 10)),
                "hov_l1_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
                "hov_l2_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
            },
        },
        "det___sst--n34e___prc": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "mm.day$^{-1}$.K$^{-1}$",
                "hov_c_tic": [round(k / 10, 1) for k in range(-34, 35, 17)],
                "hov_l1_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 100, 2) for k in range(-65, 66, 130)]),
                "hov_l2_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 100, 2) for k in range(-65, 66, 130)]),
            },
        },
        "det___sst--n34e___taux": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "10$^{-3}$ Pa.K$^{-1}$",
                "hov_c_tic": list(range(-18, 19, 9)),  # list(range(-16, 17, 8)),  #
                "hov_l1_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
                "hov_l2_tic": sorted([round(k / 10, 1) for k in range(-4, 5, 8)] +
                                     [round(k / 10, 1) for k in range(-7, 8, 14)]),
            },
        },
        "longitude": {
            "panel_01": {
                "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                        for k in list(range(130, 291, 50))],
                "lim": [140, 285],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(130, 291, 50)),
            },
        },
        "year": {
            "panel_01": {
                "lab": [str(k) for k in range(1990, 2016, 5)],
                "lim": [1989, 2016],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(1990, 2016, 5)),
            },
        },
    },
    # titles
    "fig_titles": {
        "ano___sst--n34e___olr": "OLRA onto N3.4 SSTA",
        "ano___sst--n34e___prc": "PRA onto N3.4 SSTA",
        "ano___sst--n34e___taux": "TauxA onto N3.4 SSTA",
        "det___sst--n34e___olr": "det. OLRA onto N3.4 SSTA",
        "det___sst--n34e___prc": "det. PRA onto N3.4 SSTA",
        "det___sst--n34e___taux": "det. TauxA onto N3.4 SSTA",
        "olr": "OLRA",
        "prc": "PRA",
        "sst--n34e": "SSTA",
        "taux": "TauxA",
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
def e25_hovmoeller_atm_feedback_plot(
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
    t1 = datetime.now()
    # values_netcdf = {"diagnostic": {"dataset": DataArray}}
    values_netcdf, metadata_netcdf = reader_netcdf(
        data_diagnostics=data_diagnostics, data_observational_datasets=data_observational_datasets,
        data_region={"X": (139, 286), "Y": (-6, 6)})
    print("reader_netcdf", list(values_netcdf.keys()))
    for dia in list(values_netcdf.keys()):
        if not isinstance(values_netcdf[dia], dict):
            print(dia.ljust(15), type(values_netcdf[dia]))
            continue
        for dat in list(values_netcdf[dia].keys()):
            print(dia.ljust(15), dat.ljust(15), type(values_netcdf[dia][dat]))
            # if not isinstance(values_netcdf[dia][dat], dict):
            #     print(dia.ljust(15), dat.ljust(15), type(values_netcdf[dia][dat]))
            #     continue
    #
    # -- Processing
    #
    # -- interannual anomalies
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            if dat == "GODAS":
                da = da.where(da < 1000).where(da > -1000)
            elif dat == "HadISST":
                da = da.where(da < 400).where(da > -100)
            if dia == "sst" and float(da.max(skipna=True).values) > 100:
                da -= 273.15
            elif dia == "ssh":
                da *= 10
            elif dia == "taux":
                da *= 1000
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # compute anomalies relative to 20-year sliding window
            list_year = list(range(1980 + 10, 2025 + 1 - 10))
            for yea in list_year:
                da_o = da.sel(indexers={dim_t: slice(str(yea - 10) + "-01-01", str(yea + 9) + "-12-31")})
                # anomalies
                da_o = internanual_anomalies(da_o)
                put_in_dict(dict_anom, copy__deepcopy(da_o), "ano", dia, dat, yea)
                # detrend
                da_o = detrend(da_o, dim=dim_t)
                put_in_dict(dict_anom, copy__deepcopy(da_o), "det", dia, dat, yea)
    # -- region average
    dict_anom_reg = {}
    for typ in list(dict_anom.keys()):
        for dia in list(dict_anom[typ].keys()):
            for dat in list(dict_anom[typ][dia].keys()):
                if dia != "sst":
                    continue
                for yea in list(dict_anom[typ][dia][dat].keys()):
                    # array
                    da = copy__deepcopy(dict_anom[typ][dia][dat][yea])
                    # dimensions
                    dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                    for reg in proc_region[dia.split("--")[0]]:
                        l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                        da_o = None
                        for re2 in l2:
                            # select region
                            kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in
                                  zip(["X", "Y"], [dim_x, dim_y])
                                  if k1 in list(proc_region_definition[re2].keys())}
                            da_t = da.sel(indexers=kw)
                            # horizontal average
                            da_t = mean_weighted(da_t, dim=("X", "Y"), skipna=True)
                            # compute region diff
                            da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                        # save
                        put_in_dict(dict_anom_reg, copy__deepcopy(da_o), typ, "--".join([dia, reg]), dat, yea)
    # compute atm feedback
    regression = {}
    print("regression")
    for typ in list(dict_anom_reg.keys()):
        for dia_x in list(dict_anom_reg[typ].keys()):
            if "sst" not in dia_x:
                continue
            for dat_x in list(dict_anom_reg[typ][dia_x].keys()):
                if typ not in list(dict_anom.keys()):
                    continue
                for dia_y in list(dict_anom[typ].keys()):
                    if dia_y not in ["olr", "prc", "taux"] or (dia_y in ["olr", "prc"] and dat_x in ["GODAS", "ORAS5"]):
                        continue
                    for dat_y in list(dict_anom[typ][dia_y].keys()):
                        if dia_y == "taux" and dat_x != dat_y:
                            continue
                        print(typ, dia_x, dat_x.ljust(14), dia_y.ljust(4), dat_y)
                        list_year = sorted(list(set(list(dict_anom_reg[typ][dia_x][dat_x].keys())) &
                                                set(list(dict_anom[typ][dia_y][dat_y].keys()))))
                        for yea in list_year:
                            # arrays
                            da_x = copy__deepcopy(dict_anom_reg[typ][dia_x][dat_x][yea])
                            da_y = copy__deepcopy(dict_anom[typ][dia_y][dat_y][yea])
                            # dimensions
                            dim_t = cf_dim_to_dim(da_y, "T")
                            dim_x, dim_y = cf_dim_to_dim(da_y, "X"), cf_dim_to_dim(da_y, "Y")
                            for sta in ["corr", "slope"]:
                                # regression
                                da_o = cross_linear_regression(
                                    da_x, da_y, list(range(-2, 3, 1)), dim=dim_t, stat=sta, skipna=True)
                                # meridional average
                                reg = "equa"
                                kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in
                                      zip(["X", "Y"], [dim_x, dim_y])
                                      if k1 in list(proc_region_definition[reg].keys())}
                                da_o = da_o.sel(indexers=kw)
                                da_o = mean_weighted(da_o, dim="Y", skipna=True)
                                # if sta == "slope":
                                #     print("___".join([typ, dia_x, dia_y]), sta, "___".join([dat_x, dat_y]), yea,
                                #           "x", da_x.shape,
                                #           "{0:.2f}".format(round(float(da_x.min(skipna=True)), 2)).rjust(10),
                                #           "{0:.2f}".format(round(float(da_x.max(skipna=True)), 2)).rjust(10),
                                #           "y", da_y.shape,
                                #           "{0:.2f}".format(round(float(da_y.min(skipna=True)), 2)).rjust(10),
                                #           "{0:.2f}".format(round(float(da_y.max(skipna=True)), 2)).rjust(10),
                                #           "z", da_o.shape,
                                #           "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                                #           "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
                                #     print("x", da_x.shape, da_x.dims)
                                #     print("da_x.time", da_x["time"].values[:12])
                                #     print("y", da_y.shape, da_y.dims)
                                #     print("da_y.time", da_y["time"].values[:12])
                                #     stop
                                # save
                                lk = ("___".join([typ, dia_x, dia_y]), sta, "___".join([dat_x, dat_y]), yea)
                                put_in_dict(regression, copy__deepcopy(da_o), *lk)
    # concatenate
    to_plot = {}
    for dia in list(regression.keys()):
        for sta in list(regression[dia].keys()):
            # concatenate datasets
            da_o = ()
            for dat in list(regression[dia][sta].keys()):
                # concatenate epochs
                list_years = sorted(list(regression[dia][sta][dat].keys()))
                da = concatenate(tuple(regression[dia][sta][dat][yea] for yea in list_years), "year")
                da_o += (da.assign_coords({"year": numpy__array(list_years)}),)
            da_o = concatenate(da_o, "dataset")
            # average
            da_o = da_o.mean(dim="dataset", skipna=True).compute()
            print("concatenate".ljust(25), dia.rjust(27), sta.ljust(5), da_o.shape, da_o.dims)
            print(dia.rjust(53), sta.ljust(5), "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
            # save
            put_in_dict(to_plot, copy__deepcopy(da_o), dia, sta)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: hovmoellers
    panel = "panel_01"
    print("hovmoellers", panel)
    for typ in ["ano", "det"]:
        list_dia = sorted(list(set([k for k in list(to_plot.keys()) if k.split("___")[0] == typ])),
                          key=lambda s: s.lower())
        for ii, dia in enumerate(list_dia):
            dia_x, dia_y = dia.split("___")[1], dia.split("___")[2]
            list_lag = list(range(-2, 3, 1))
            for jj, lag in enumerate(list_lag):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = copy__deepcopy(dia)
                tuple_k = (typ, grp, pan)
                print(dia.ljust(20), str(lag).rjust(3), tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_", "z_"], ["longitude", "year", dia]
                for vv, dd in zip(l1, l2):
                    if check_dict_levels(fig_ticks, dd, panel):
                        for k1, k2 in fig_ticks[dd][panel].items():
                            k3 = str(vv) + str(k1) if vv != "z_" else copy__deepcopy(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
                            if k3 == "y_lab" and jj != 0:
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
                if ii == 0:
                    if lag == 0:
                        val = "simultaneous"
                    else:
                        val = fig_titles[dia_x] if dia_x in list(fig_titles.keys()) else copy__deepcopy(dia_x)
                        val += " " + ("lead" if lag < 0 else "lag") + " by " + str(abs(lag)) + "mo"
                    put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                if jj == 0:
                    val = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                # -- hovmoeller
                # shading
                da_s = to_plot[dia]["slope"].sel(indexers={"lag": lag})
                leg = "right" if lag == list_lag[-1] else None
                plot_type = "hov"
                put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(leg), *tuple_k + ("legend_position",))
                # contours
                da_l1 = to_plot[dia]["corr"].sel(indexers={"lag": lag})
                if da_l1 is not None:
                    ctype = "l1"
                    dd_l1 = {
                        "colors": ["k"] * len(dt["hov_" + str(ctype) + "_tic"]),
                        "linestyles": ["-" if k >= 0 else "--" for k in dt["hov_" + str(ctype) + "_tic"]],
                        "linewidths": [1 if k != 0 else 2 for k in dt["hov_" + str(ctype) + "_tic"]],
                    }
                    put_in_dict(plot_data, copy__deepcopy(da_l1), *tuple_k + (str(plot_type) + "_" + str(ctype),))
                    put_in_dict(plot_data, copy__deepcopy(dd_l1), *tuple_k + ("kwargs_" + str(ctype),))
                da_l2 = None
                if da_l2 is not None:
                    ctype = "l2"
                    dd_l2 = {
                        "colors": ["limegreen"] * len(dt["hov_" + str(ctype) + "_tic"]),
                        "linestyles": ["-" if k >= 0 else "--" for k in dt["hov_" + str(ctype) + "_tic"]],
                        "linewidths": [1 if k != 0 else 2 for k in dt["hov_" + str(ctype) + "_tic"]],
                    }
                    put_in_dict(plot_data, copy__deepcopy(da_l2), *tuple_k + (str(plot_type) + "_" + str(ctype),))
                    put_in_dict(plot_data, copy__deepcopy(dd_l2), *tuple_k + ("kwargs_" + str(ctype),))
    #
    # -- Plot
    #
    delta_t = datetime.now() - t1
    hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
    mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
    ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
    print("plot", ":".join([hh, mm, ss]))
    # output plot directory (relative to current file directory)
    figure_directory = "/".join(os__path__dirname(__file__).split("/")[:-2]) + "/figures"
    # figure name
    figure_name = __file__.split("/")[-1].split(".")[0]
    # figure loop
    for dia in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dia].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dia, data_diagnostics[-1])))
        # plot
        fig_basic(plot_data[dia], list_names, 1, figure_axes[dia], fig_format, figure_name_and_path,
                  figure_panel_size[dia], fig_title_bool=False, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e25_hovmoeller_atm_feedback_plot()
