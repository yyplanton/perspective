# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Scatterplot of SSTA-TauxA (all years) and time series of SSTA-TauxA slope (overlaping N-year epochs)
#         Here a threshold is applied to anomalies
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
from perspective.wrapper.statistics import linear_regression, linear_regression_slope, numpy__array
from perspective.wrapper.xarray_base import cf_dim_to_dim, concatenate, mean_weighted, polyval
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
    "data_diagnostics": ["sst", "taux"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "sst": ["GODAS", "ORAS5"],
        "taux": ["GODAS", "ORAS5"],
    },
    #
    # -- Data processing
    #
    # splice time series: int (must be multiple of 12)
    "proc_sp": 12,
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
        "sst": ["n34e"],
        "taux": ["n40e", "pequ"],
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
        "panel_01": {"x_delt": 10, "x_size": 16, "y_delt": 4, "y_size": 16},
        "panel_11": {"x_delt": 10, "x_size": 32, "y_delt": 4, "y_size": 16},
    },
    # colors
    "fig_colors": {
        "1972": "green",
        "1982": "b",
        "1997": "peru",
        "2015": "darkorchid",
        "2026": "r",
        "nino_mod": "pink",
        "other": "grey",
        "tre": "r",
        "sst--n34e___taux--n40e": "k",
        "sst--n34e___taux--pequ": "k",
    },
    # line styles
    "fig_linestyles": {
        "tre": "--",
        "sst--n34e___taux--n40e": "-",
        "sst--n34e___taux--pequ": "-",
    },
    # markers
    "fig_markers": {
        "1972": "D",
        "1982": "D",
        "1997": "D",
        "2015": "D",
        "2026": "D",
        "nino_mod": "P",
        "other": "o",
    },
    # ticks
    "fig_ticks": {
        "sst--n34e": {
            "panel_01": {
                "lim": [-3.4, 3.4],
                "nam": "N3.4 SSTA ($^\\circ$C)",
                "tic": [round(k / 10, 1) for k in range(-34, 35, 17)],
            },
        },
        "sst--n34e___taux--n40e": {
            "panel_11": {
                5: {
                    "lim": [6, 22],
                    "nam": "N4 TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": list(range(6, 23, 4)),
                },
                7: {
                    "lim": [8, 16],
                    "nam": "N4 TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": list(range(8, 17, 2)),
                },
                10: {
                    "lim": [8.5, 15.7],
                    "nam": "N4 TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": [round(k / 10, 1) for k in range(85, 158, 18)],
                },
                15: {
                    "lim": [9.8, 15.4],
                    "nam": "N4 TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": [round(k / 10, 1) for k in range(98, 155, 14)],
                },
            },
        },
        "sst--n34e___taux--pequ": {
            "panel_11": {
                5: {
                    "lim": [0, 8],
                    "nam": "EP TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": list(range(0, 9, 2)),
                },
                7: {
                    "lim": [2, 6],
                    "nam": "EP TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": list(range(2, 7, 1)),
                },
                10: {
                    "lim": [2.1, 5.7],
                    "nam": "N4 TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": [round(k / 10, 1) for k in range(21, 58, 9)],
                },
                15: {
                    "lim": [2.6, 5.4],
                    "nam": "N4 TauxA onto N3.4 SSTA\n(10$^{-3}$ Pa.$^\\circ$C$^{-1}$)",
                    "tic": [round(k / 10, 1) for k in range(26, 55, 7)],
                },
            },
        },
        "taux--n40e": {
            "panel_01": {
                "lim": [-70, 70],
                "nam": "N4 TauxA (10$^{-3}$ Pa)",
                "tic": list(range(-70, 71, 35)),
            },
        },
        "taux--pequ": {
            "panel_01": {
                "lim": [-30, 30],
                "nam": "EP TauxA (10$^{-3}$ Pa)",
                "tic": list(range(-30, 31, 15)),
            },
        },
        "year": {
            "panel_11": {
                "lab": [str(k) for k in range(1980, 2027, 10)],
                "lim": [1980, 2026],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(1980, 2027, 10)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "nino_mod": "mod. El Nino",
        "other": "other",
        # detrend
        "ano--full": "anomalies (1980-2026)",
        "ano--part": "anomalies YY-year window",
        "det--full": "detrended anomalies (1980-2026)",
        "det--part": "detrended anomalies YY-year window",
        # variables
        "sst--n34e___taux--n40e": "N4 TauxA onto N3.4 SSTA",
        "sst--n34e___taux--pequ": "EP TauxA onto N3.4 SSTA",
        "taux--n40e": "Nino4 (N4) TauxA",
        "taux--pequ": "Equatorial Pacific (EP) TauxA",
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
def e31_wind_stress_fbk_plot(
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
                da *= 1000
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
    # -- interannual anomalies
    nbr_y, thr = 15, 0.2
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # -- full time series
            # anomalies
            da_o = internanual_anomalies(da)
            # select equatorial Pacific
            kw = {k2: slice(*proc_region_definition["equa"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition["equa"].keys())}
            da_e = thr * mean_weighted(da_o.sel(indexers=kw).std(dim=dim_t), dim=("X", "Y"), skipna=True)
            # mask
            cond = (da_o > - da_e) & (da_o < da_e)
            put_in_dict(dict_processed, da_o.where(~cond), "ano", "full", dia, dat, y1)
            # detrend
            da_o = detrend(da_o, dim=dim_t)
            # select equatorial Pacific
            kw = {k2: slice(*proc_region_definition["equa"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition["equa"].keys())}
            da_e = thr * mean_weighted(da_o.sel(indexers=kw).std(dim=dim_t), dim=("X", "Y"), skipna=True)
            # mask
            cond = (da_o > - da_e) & (da_o < da_e)
            put_in_dict(dict_processed, da_o.where(~cond), "det", "full", dia, dat, y1)
            # -- partial time series
            # compute anomalies relative to N-year sliding window
            y1, y2 = years[0], years[-1]
            dy = nbr_y // 2
            list_year = list(range(y1 + dy, y2 + 1 - dy + (dy + 1) % 2))
            for yea in list_year:
                yea_b, yea_e = yea - dy, yea + dy - (1 if dy % 2 == 0 else 0)
                da_o = da.sel(indexers={dim_t: slice(str(yea_b) + "-01-01", str(yea_e) + "-12-31")})
                # anomalies
                da_o = internanual_anomalies(da_o)
                # select equatorial Pacific
                kw = {k2: slice(*proc_region_definition["equa"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                      if k1 in list(proc_region_definition["equa"].keys())}
                da_e = thr * mean_weighted(da_o.sel(indexers=kw).std(dim=dim_t), dim=("X", "Y"), skipna=True)
                # mask
                cond = (da_o > - da_e) & (da_o < da_e)
                put_in_dict(dict_processed, da_o.where(~cond), "ano", "part", dia, dat, yea)
                # detrend
                da_o = detrend(da_o, dim=dim_t)
                # select equatorial Pacific
                kw = {k2: slice(*proc_region_definition["equa"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                      if k1 in list(proc_region_definition["equa"].keys())}
                da_e = thr * mean_weighted(da_o.sel(indexers=kw).std(dim=dim_t), dim=("X", "Y"), skipna=True)
                # mask
                cond = (da_o > - da_e) & (da_o < da_e)
                put_in_dict(dict_processed, da_o.where(~cond), "det", "part", dia, dat, yea)
    # -- region average
    dict_processed_reg = {}
    for det in list(dict_processed.keys()):
        for par in list(dict_processed[det].keys()):
            for dia in list(dict_processed[det][par].keys()):
                for dat in list(dict_processed[det][par][dia].keys()):
                    for yea in list(dict_processed[det][par][dia][dat].keys()):
                        # array
                        da = copy__deepcopy(dict_processed[det][par][dia][dat][yea])
                        # dimensions
                        dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                        for reg in proc_region[dia]:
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
                            lk = (det, par, "--".join([dia, reg]), dat, yea)
                            put_in_dict(dict_processed_reg, copy__deepcopy(da_o).compute(), *lk)
    # compute atm feedback
    regression = {}
    print("regression")
    for det in list(dict_processed_reg.keys()):
        for par in list(dict_processed_reg[det].keys()):
            if par != "part":
                continue
            for dia_x in list(dict_processed_reg[det][par].keys()):
                if dia_x not in ["sst--n34e"]:
                    continue
                for dat_x in list(dict_processed_reg[det][par][dia_x].keys()):
                    for dia_y in list(dict_processed_reg[det][par].keys()):
                        if dia_y.split("--")[0] not in ["olr", "prc", "taux"] or (
                                dia_y.split("--")[0] in ["olr", "prc"] and dat_x in ["GODAS", "ORAS5"]):
                            continue
                        for dat_y in list(dict_processed_reg[det][par][dia_y].keys()):
                            if not (dia_y.split("--")[0] != "taux" or
                                    (dia_y.split("--")[0] == "taux" and dat_x == dat_y) or
                                    (dia_y.split("--")[0] == "taux" and dat_x not in ["GODAS", "ORAS5"] and
                                     dat_y not in ["GODAS", "ORAS5"])):
                                continue
                            print(det, par, dia_x.ljust(10), dat_x.ljust(14), dia_y.ljust(10), dat_y)
                            list_year = sorted(list(set(list(dict_processed_reg[det][par][dia_x][dat_x].keys())) &
                                                    set(list(dict_processed_reg[det][par][dia_y][dat_y].keys()))))
                            for yea in list_year:
                                # arrays
                                da_x = copy__deepcopy(dict_processed_reg[det][par][dia_x][dat_x][yea])
                                da_y = copy__deepcopy(dict_processed_reg[det][par][dia_y][dat_y][yea])
                                # dimensions
                                dim_t = cf_dim_to_dim(da_y, "T")
                                # slope of the linear regression
                                da_o = linear_regression_slope(da_x, da_y, dim=dim_t)
                                # save
                                lk = (det, par, "___".join([dia_x, dia_y]), "___".join([dat_x, dat_y]), yea)
                                put_in_dict(regression, copy__deepcopy(da_o), *lk)
    # concatenate
    to_plot = {}
    for det in list(dict_processed_reg.keys()):
        for par in list(dict_processed_reg[det].keys()):
            if par != "full":
                continue
            for dia in list(dict_processed_reg[det][par].keys()):
                # concatenate datasets
                da_o = ()
                for dat in list(dict_processed_reg[det][par][dia].keys()):
                    # concatenate epochs
                    list_years = sorted(list(dict_processed_reg[det][par][dia][dat].keys()))
                    da = concatenate(tuple(dict_processed_reg[det][par][dia][dat][yea] for yea in list_years),
                                     "year", join="exact")
                    da_o += (da.assign_coords({"year": numpy__array(list_years)}),)
                da_o = concatenate(da_o, "dataset", join="exact").mean(dim="year").compute()
                # average
                print("concatenate", det, par, dia.rjust(28), da_o.shape, da_o.dims)
                print(det.rjust(15), par, dia.rjust(28),
                      "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                      "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
                print("mean".rjust(49), "{0:.2f}".format(round(float(da_o.mean(skipna=True)), 2)).rjust(10))
                # save
                put_in_dict(to_plot, copy__deepcopy(da_o), det, par, dia)
    for det in list(regression.keys()):
        for par in list(regression[det].keys()):
            if par != "part":
                continue
            for dia in list(regression[det][par].keys()):
                # concatenate datasets
                da_o = ()
                for dat in list(regression[det][par][dia].keys()):
                    # concatenate epochs
                    list_years = sorted(list(regression[det][par][dia][dat].keys()))
                    da = concatenate(tuple(regression[det][par][dia][dat][yea] for yea in list_years), "year")
                    da_o += (da.assign_coords({"year": numpy__array(list_years)}),)
                da_o = concatenate(da_o, "dataset").compute()
                # average
                print("concatenate", det, par, dia.rjust(28), da_o.shape, da_o.dims)
                print(det.rjust(15), par, dia.rjust(28),
                      "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                      "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
                # save
                put_in_dict(to_plot, copy__deepcopy(da_o), det, par, dia)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: scatter
    group, panel = "group_01", "panel_01"
    print("scatter", panel)
    for det in list(to_plot.keys()):
        for par in list(to_plot[det].keys()):
            if par != "full":
                continue
            list_dia_x = sorted([k for k in list(to_plot[det][par].keys()) if "sst" in k], key=lambda s: s.lower())
            for dia_x in list_dia_x:
                list_dia_y = sorted([k for k in list(to_plot[det][par].keys()) if "taux" in k], key=lambda s: s.lower())
                for ii, dia_y in enumerate(list_dia_y):
                    pan = copy__deepcopy(panel)
                    grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                    tuple_k = ("_".join([det, dia_x]), grp, pan)
                    print(det, par, dia_x.ljust(20), dia_y.ljust(20), tuple_k)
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
                        val = "--".join([det, par])
                        val = fig_titles[val] if val in list(fig_titles.keys()) else copy__deepcopy(det)
                        put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                    val = fig_titles[dia_y] if dia_y in list(fig_titles.keys()) else copy__deepcopy(dia_y)
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                    # -- marker
                    lc, lm, ls, lw, lx, ly, lz = [], [], [], [], [], [], []
                    arr_x, arr_y = [], []
                    if check_dict_levels(to_plot, det, par, dia_x) and \
                            check_dict_levels(to_plot, det, par, dia_y):
                        da_x = copy__deepcopy(to_plot[det][par][dia_x]).mean(dim="dataset")
                        da_y = copy__deepcopy(to_plot[det][par][dia_y]).mean(dim="dataset")
                        time = pandas.DatetimeIndex(da_x["time"].values)
                        for xx, yy, tt in zip(da_x.values, da_y.values, time):
                            year, year_as_str = int(tt.year), str(tt.year)
                            lc += [fig_colors[year_as_str] if year_as_str in list(fig_colors.keys()) else
                                   (fig_colors["nino_mod"] if year in proc_ye["nino_mod"] else fig_colors["other"])]
                            lm += [fig_markers[year_as_str] if year_as_str in list(fig_markers.keys()) else
                                   (fig_markers["nino_mod"] if year in proc_ye["nino_mod"] else fig_markers["other"])]
                            ls += [50]
                            lw += [0.5]
                            arr_x += [float(xx)]
                            arr_y += [float(yy)]
                            lz += [5 if year in proc_ye["nino_ext"] else (4 if year in proc_ye["nino_mod"] else 3)]
                    lx, ly = copy__deepcopy(arr_x), copy__deepcopy(arr_y)
                    legend = list(fig_markers.keys())
                    if isinstance(do_legend, bool) and do_legend:
                        df = read_from_dict(figure_panel_size, *tk)
                        x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                        dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                        dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                        # legend
                        for n, k in enumerate(legend):
                            lc += [fig_colors[k] if k in list(fig_colors.keys()) else "cyan"]
                            lm += [fig_markers[k] if k in list(fig_markers.keys()) else "X"]
                            ls += [50]
                            lw += [0.5]
                            lx += [x1 + 3 * dx if k not in ["other"] else x1 + 12 * dx]
                            ly += [y2 - (n * 8 + 12) * dy if k not in ["nino_mod", "other"] else
                                   (y1 + 3 * dy if k == "nino_mod" else y2 - 4 * dy)]
                            lz += [1]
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
                        x1, x2 = dt["x_lim"]
                        dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                        # x = 0 and y = 0
                        for n1, k1 in zip(["x", "y"], [dt["x_lim"], dt["y_lim"]]):
                            if k1[0] < 0 < k1[1]:
                                lc += ["k"]
                                ls += [":"]
                                lw += [1]
                                lx += [[0] * 2 if n1 == "x" else dt["x_lim"]]
                                ly += [dt["y_lim"] if n1 == "x" else [0] * 2]
                                lz += [13]
                        # regression
                        ln = linear_regression(numpy__array(arr_x), numpy__array(arr_y))
                        xx = [x1 + 5 * dx, x2 - 5 * dx]
                        lc += ["k"]
                        ls += ["-"]
                        lw += [2]
                        lx += [xx]
                        ly += [[ln["s"] * k + ln["i"] for k in xx]]
                        lz += [11]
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
                        for n, k in enumerate(legend):
                            lc += [fig_colors[k] if k in list(fig_colors.keys()) else "cyan"]
                            lf += [15]
                            lh += ["left"]
                            lt += [fig_titles[k] if k in list(fig_titles.keys()) else k]
                            lv += ["center"]
                            lx += [x1 + 5 * dx if k not in ["other"] else x1 + 14 * dx]
                            ly += [y2 - (n * 8 + 12) * dy if k not in ["nino_mod", "other"] else
                                   (y1 + 3 * dy if k == "nino_mod" else y2 - 4 * dy)]
                        # regression
                        if "p" in list(ln.keys()) and "r" in list(ln.keys()):
                            lc += ["k"] * 3
                            lf += [15] * 3
                            lh += ["left", "right", "left"]
                            val = "***" if ln["p"] < 1e-3 else ("**" if ln["p"] < 1e-2 else (
                                "*" if ln["p"] < 0.05 else ""))
                            lt += ["r=", "{0:.2f}".format(round(ln["r"], 2)), str(val)]
                            lv += ["center"] * 3
                            lx += [x2 - 37 * dx, x2 - 11 * dx, x2 - 10.5 * dx]
                            ly += [y1 + 5 * dy] * 3
                    plot_type = "text"
                    if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                        put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                        put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                        put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                        put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                        put_in_dict(plot_data, copy__deepcopy(lv), *tuple_k + (str(plot_type) + "_va",))
                        put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                        put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
    # panel 11: time series
    panel = "panel_11"
    print("time series", panel)
    for det in list(to_plot.keys()):
        for par in list(to_plot[det].keys()):
            if par != "part":
                continue
            list_dia = sorted(list(to_plot[det][par].keys()), key=lambda s: s.lower())
            for ii, dia in enumerate(list_dia):
                pan = copy__deepcopy(panel)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                tuple_k = ("_".join([det, dia.split("___")[0]]), grp, pan)
                print(det, par, dia.ljust(40), tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], ["year", dia]
                for vv, dd in zip(l1, l2):
                    if check_dict_levels(fig_ticks, dd, panel):
                        dict_t = fig_ticks[dd][panel]
                        if isinstance(dict_t, dict) and nbr_y in list(dict_t.keys()):
                            dict_t = dict_t[nbr_y]
                        for k1, k2 in dict_t.items():
                            k3 = str(vv) + str(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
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
                    val = "--".join([det, par])
                    val = fig_titles[val] if val in list(fig_titles.keys()) else copy__deepcopy(val)
                    val = val.replace("YY", str(nbr_y))
                    put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                # -- curve
                da = copy__deepcopy(to_plot[det][par][dia])
                coeff = da.polyfit("year", 1)["polyfit_coefficients"]
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                lc += [fig_colors[dia] if dia in list(fig_colors.keys()) else "cyan"]
                ls += [fig_linestyles[dia] if dia in list(fig_linestyles.keys()) else ":"]
                lw += [2]
                lx += [da["year"].values]
                ly += [da.mean(dim="dataset", skipna=True).values]
                lz += [2]
                lc += [fig_colors["tre"]]
                ls += [fig_linestyles["tre"]]
                lw += [2]
                lx += [da["year"].values]
                ly += [polyval(da["year"], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
                lz += [4]
                legend = ["obs. mean"]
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
                    for k, v in enumerate(legend):
                        lc += ["k"]
                        ls += ["-"]
                        lw += [2]
                        lx += [[x2 - 12 * dx, x2 - 2 * dx]]
                        ly += [[y1 + (k * 8 + 5) * dy] * 2]
                        lz += [1]
                plot_type = "cur"
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- shading
                la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
                la += [0.3]
                lc += ["k"]
                lx += [da["year"].values]
                ly1 += [da.min(dim="dataset", skipna=True).values]
                ly2 += [da.max(dim="dataset", skipna=True).values]
                lz += [2]
                legend += ["obs. range"]
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    for k, v in enumerate(legend):
                        if "range" in v:
                            la += [0.3]
                            lc += ["k"]
                            lx += [[x2 - 12 * dx, x2 - 2 * dx]]
                            ly1 += [[y1 + (k * 8 + 5 + 3) * dy] * 2]
                            ly2 += [[y1 + (k * 8 + 5 - 3) * dy] * 2]
                            lz += [1]
                plot_type = "sha"
                if len(lx) > 0 and len(lx) == len(ly1) and len(lx) == len(ly2):
                    put_in_dict(plot_data, copy__deepcopy(la), *tuple_k + (str(plot_type) + "_a",))
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly1), *tuple_k + (str(plot_type) + "_y1",))
                    put_in_dict(plot_data, copy__deepcopy(ly2), *tuple_k + (str(plot_type) + "_y2",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- text
                lc, lf, lh, lt, lv, lx, ly = [], [], [], [], [], [], []
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    for k, v in enumerate(legend):
                        lc += ["k"]
                        lf += [15]
                        lh += ["right"]
                        lt += [v]
                        lv += ["center"]
                        lx += [x2 - 14 * dx]
                        ly += [y1 + (k * 8 + 5) * dy]
                    # trend
                    coeff = coeff.sel(indexers={"degree": 1}).values * 100
                    lc += [fig_colors["tre"]] * 2
                    lf += [15] * 2
                    lh += ["left"] * 2
                    t1, t2, t3 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
                    mm = float(da.mean(skipna=True))
                    lt += ["trend = " + "{0:.1f}".format(round(t1, 1)) + " (" +
                           " to ".join(["{0:.1f}".format(round(k, 1)) for k in [t2, t3]]) + ") century$^{-1}$",
                           "trend = " + str(int(round(t1 * 100 / mm, 0))) + " (" +
                           " to ".join([str(int(round(k * 100 / mm, 0))) for k in [t2, t3]]) + ") %.century$^{-1}$"]
                    lv += ["center"] * 2
                    lx += [x1 + 10 * dx, x1 + 2 * dx]
                    ly += [y2 - 6 * dy, y2 - 14 * dy]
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
    for kk in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[kk].keys())
        # path to output figure
        figure_name_and_path = os__path__join(
            figure_directory, figure_name + "_".join(("", kk, str(nbr_y).zfill(2), str(int(thr * 10)).zfill(2))))
        # plot
        fig_basic(plot_data[kk], list_names, 1, figure_axes[kk], fig_format, figure_name_and_path,
                  figure_panel_size[kk], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e31_wind_stress_fbk_plot()
