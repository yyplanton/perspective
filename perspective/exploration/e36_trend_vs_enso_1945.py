# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Time series and scatter plot of trend vs. enso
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
from perspective.wrapper.statistics import correlation_pearson, skewness, standard_deviation
from perspective.wrapper.xarray_base import numpy__array, cf_dim_to_dim, concatenate, mean_weighted
from perspective.wrapper.xarray_tools import cross_linear_regression, detrend, internanual_anomalies
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst"],
    # experiment: str
    "data_experiment": "historical170",
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "sst": ["COBE2", "ERSSTv5", "ERSSTv6", "HadISST"],
    },
    #
    # -- Data processing
    #
    # splice time series: int (must be multiple of 12)
    "proc_sp": 24,
    # select year
    "proc_ye": {
        "nino_mod": [1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1982, 1997, 2015, 2026],
    },
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "equa": {"X": (120, 285), "Y": (-5, 5)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "n50e": {"X": (120, 180), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "sst": ["equa", "n30e", "n34e", "n50e"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "pequ",
        "nhf": "n34e",
        "prc": "n34e",
        "ssh": "pequ",
        "sst": "n34e",
        "taux": "n40e",
        "t300": "pequ",
    },
    #
    # -- Figure
    #
    # figure format: eps, pdf, png, svg
    "fig_format": "pdf",
    # size of each panel
    "fig_panel_size": {
        "frac": {"x": 0.5, "y": 0.5},
        "panel_01": {"x_delt": 2, "x_size": 18, "y_delt": 1, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "COBE2": "b",
        "ERSSTv5": "peru",
        "ERSSTv6": "r",
        "HadISST": "limegreen",
        "ske_ano": "b",
        "ske_det": "b",
        "ske_rel": "b",
        "std_ano": "r",
        "std_det": "r",
        "std_rel": "r",
        "tre_rel": "sienna",
        "tre_val": "k",
    },
    # line styles
    "fig_linestyles": {
        "ano": ":",
        "det": "--",
        "rel": "-",
        "COBE2": ":",
        "ERSSTv5": "-.",
        "ERSSTv6": "--",
        "HadISST": "-",
    },
    # markers
    "fig_markers": {
        "1982": "D",
        "1997": "D",
        "2015": "D",
        "2026": "D",
        "nino_mod": "P",
        "other": "o",
    },
    # ticks
    "fig_ticks": {
        "std": {
            "panel_01": {
                "axe": "right",
                "lim": [0.6, 1.2],
                "nam": "standard deviation",
                "nbr_minor": 1,
                "tic": [round(k / 100, 2) for k in range(60, 121, 15)],
            },
        },
        "tre": {
            "panel_01": {
                "axe": "left",
                "lim": [-2.2, 2.2],
                "nam": "N5 trend and skewness (x2)",
                "nbr_minor": 1,
                "tic": [round(k / 10, 1) for k in range(-22, 23, 11)],
            },
        },
        "correlation": {
            "panel_01": {
                "lim": [-1, 1],
                "nam": "correlation",
                "nbr_minor": 4,
                "tic": [round(k / 10, 1) for k in range(-10, 11, 5)],
            },
        },
        "longitude": {
            "panel_01": {
                "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                        for k in list(range(140, 276, 40))],
                "lim": [120, 275],
                "nam": "longitude",
                "nbr_minor": 3,
                "tic": list(range(140, 276, 40)),
            },
        },
        "lag": {
            "panel_01": {
                "lim": [20, -10],
                "nam": "lag (year)",
                "nbr_minor": 9,
                "tic": list(range(30, -9, -10)),
            },
        },
        "year": {
            "panel_01": {
                "lim": [1945, 2030],
                "nam": "year",
                "nbr_minor": 4,
                "tic": list(range(1940, 2031, 20)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "nino_mod": "mod. El Nino",
        "other": "other",
        # regions
        "n30e": "Nino3",
        "n34e": "Nino3.4",
        "n40e": "Nino4",
        "n50e": "Nino5",
        # statistics
        "ske": "skewness",
        "std": "standard deviation",
        "tre": "linear trend",
        # detrends
        "ano": "anomalies",
        "det": "detrended anomalies",
        "rel": "relative anomalies",
        # variables
        "sst--n30e": "N3 SSTA ($^\\circ$C)",
        "sst--n34e": "N3.4 SSTA ($^\\circ$C)",
        "sst--n40e": "N4 SSTA ($^\\circ$C)",
    },
    # panel parameters (to modify default values in enso_evolution_with_cc.lib_plot.panels)
    "panel_param": {
        "title_col_h": "center",
        "title_col_x": 50,
        "title_col_y": 5,
        "title_row_x": 35,
    },
}
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Main
# ---------------------------------------------------------------------------------------------------------------------#
def e36_trend_vs_enso_1945_plot(
        data_diagnostics: list = None,
        data_experiment: str = None,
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
    data_experiment = none_to_default(data_experiment, default["data_experiment"])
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
        data_diagnostics=data_diagnostics, data_experiment=data_experiment,
        data_observational_datasets=data_observational_datasets, data_region={"X": (20, 380), "Y": (-20, 20)})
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
            put_in_dict(values_netcdf, copy__deepcopy(da).compute(), dia, dat)
    #
    # -- Processing
    #
    # -- trend
    nbr_y = 30
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            years = da[dim_t].dt.year.values
            # compute anomalies relative to YY-year sliding window
            y1, y2 = max(years[0], 1945), years[-1]
            dy = nbr_y // 2
            list_years = list(range(y1 + dy, y2 + 1 - dy + (dy + 1) % 2))
            da_o1, da_o2, da_o3, da_o4, da_o5, da_o6, da_o7, da_o8 = (), (), (), (), (), (), (), ()
            for yea in list_years:
                # select
                yea_b, yea_e = yea - dy, yea + dy - (1 if dy % 2 == 0 else 0)
                da_s = da.sel(indexers={dim_t: slice(str(yea_b) + "-01-01", str(yea_e) + "-12-31")})
                # -- trend per century
                da_t = da_s.polyfit(dim_t, 1)["polyfit_coefficients"].sel(indexers={"degree": 1})
                da_t *= 1e9 * 60 * 60 * 24 * 36525
                da_o1 += (da_t,)
                # compute relative trend
                reg = "tron"
                kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                      if k1 in list(proc_region_definition[reg].keys())}
                da_o2 += (da_t - mean_weighted(da_t.sel(indexers=kw), dim=("X", "Y"), skipna=True),)
                # -- interannual anomalies
                da_a = internanual_anomalies(da_s)
                # -- skewness and std
                da_o3 += (skewness(da_a, dim=dim_t),)
                da_o4 += (standard_deviation(da_a, dim=dim_t),)
                # -- detrended skewness and std
                # da_d = detrend(da_a, dim=dim_t)
                # da_o5 += (skewness(da_d, dim=dim_t),)
                # da_o6 += (standard_deviation(da_d, dim=dim_t),)
                # -- relative skewness and std
                # if dia in ["sst"]:
                #     # compute rSST
                #     reg = "tron"
                #     kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                #           if k1 in list(proc_region_definition[reg].keys())}
                #     da_tr = da_a.sel(indexers=kw)
                #     da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                #     da_d = copy__deepcopy(da_a) - da_tr
                #     # adjust variability
                #     da_d *= da_a.std(dim=dim_t) / da_d.std(dim=dim_t)
                #     da_o7 += (skewness(da_d, dim=dim_t),)
                #     da_o8 += (standard_deviation(da_d, dim=dim_t),)
            if len(da_o1) > 0:
                da_o1 = concatenate(da_o1,"year", join="exact")
                da_o1 = da_o1.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o1), dat, dia, "tre_val")
                da_o2 = concatenate(da_o2, "year", join="exact")
                da_o2 = da_o2.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o2), dat, dia, "tre_rel")
            if len(da_o3) > 0:
                da_o3 = concatenate(da_o3, "year", join="exact")
                da_o3 = da_o3.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o3), dat, dia, "ske_ano")
                da_o4 = concatenate(da_o4, "year", join="exact")
                da_o4 = da_o4.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o4), dat, dia, "std_ano")
            if len(da_o5) > 0:
                da_o5 = concatenate(da_o5, "year", join="exact")
                da_o5 = da_o5.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o5), dat, dia, "ske_det")
                da_o6 = concatenate(da_o6, "year", join="exact")
                da_o6 = da_o6.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o6), dat, dia, "std_det")
            if len(da_o7) > 0:
                da_o7 = concatenate(da_o7, "year", join="exact")
                da_o7 = da_o7.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o7), dat, dia, "ske_rel")
                da_o8 = concatenate(da_o8, "year", join="exact")
                da_o8 = da_o8.assign_coords({"year": numpy__array(list_years)})
                put_in_dict(dict_anom, copy__deepcopy(da_o8), dat, dia, "std_rel")
    # -- region average
    dict_anom_reg = {}
    for dat in list(dict_anom.keys()):
        for dia in list(dict_anom[dat].keys()):
            for det in list(dict_anom[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_anom[dat][dia][det])
                # dimensions
                dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                for reg in proc_region[dia.split("--")[0]]:
                    l2 = ["peqe", "peqw"] if reg == "tilt" else (["gxe1", "gxw1"] if reg == "grx1" else [reg])
                    da_o = None
                    for re2 in l2:
                        # select region
                        kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                              if k1 in list(proc_region_definition[re2].keys())}
                        da_t = da.sel(indexers=kw)
                        # horizontal average
                        dims = "Y" if re2 == "equa" else ("X", "Y")
                        da_t = mean_weighted(da_t, dim=dims, skipna=True)
                        # compute region diff
                        da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                    # save
                    put_in_dict(dict_anom_reg, copy__deepcopy(da_o).compute(), dat, dia, reg, det)
    # min-max
    print("min-max")
    dt = {}
    for dat in list(dict_anom_reg.keys()):
        for dia in list(dict_anom_reg[dat].keys()):
            for reg in list(dict_anom_reg[dat][dia].keys()):
                for sta, da in dict_anom_reg[dat][dia][reg].items():
                    if not ((sta in ["tre_rel", "tre_val"] and reg == "n50e") or
                            (sta in ["ske_ano", "ske_det", "ske_rel", "std_ano", "std_det", "sdt_rel"] and
                             reg in ["n30e", "n34e"])):
                        continue
                    dia_o = "_".join([sta.split("_")[0], dia])
                    put_in_dict(dt, [float(da.min().values), float(da.max().values)], dia_o)
    for dia in sorted(list(dt.keys()), key=lambda s: s.lower()):
        print(dia.ljust(10), "{0:.2f}".format(round(min(dt[dia]), 2)).rjust(10),
              "{0:.2f}".format(round(max(dt[dia]), 2)).rjust(10))
    # -- correlation trend vs. enso
    correlation = {}
    print("regression")
    for dat in list(dict_anom_reg.keys()):
        for dia in list(dict_anom_reg[dat].keys()):
            reg_x = "equa"
            if not check_dict_levels(dict_anom_reg, dat, dia, reg_x):
                continue
            for sta_x in list(dict_anom_reg[dat][dia][reg_x].keys()):
                if sta_x not in ["tre_rel", "tre_val"]:
                    continue
                for reg_y in list(dict_anom_reg[dat][dia].keys()):
                    if reg_y not in ["n30e", "n34e"]:
                        continue
                    for sta_y in list(dict_anom_reg[dat][dia][reg_y].keys()):
                        if sta_y in ["tre_rel", "tre_val"]:
                            continue
                        # concatenate epochs
                        da_x = copy__deepcopy(dict_anom_reg[dat][dia][reg_x][sta_x])
                        da_y = copy__deepcopy(dict_anom_reg[dat][dia][reg_y][sta_y])
                        # correlation
                        da_o = correlation_pearson(da_x, da_y, dim="year")
                        # save
                        dia_x = "_".join([sta_x.split("_")[0], dia] + sta_x.split("_")[1:] + [reg_x])
                        sta_o, det_o = sta_y.split("_")[0], sta_y.split("_")[-1]
                        put_in_dict(correlation, copy__deepcopy(da_o), dia_x, sta_o, reg_y, dat, det_o)
    # -- lagged correlations
    correlation_lag = {}
    for dat in list(dict_anom_reg.keys()):
        for dia in list(dict_anom_reg[dat].keys()):
            reg_x = "n50e"
            if not check_dict_levels(dict_anom_reg, dat, dia, reg_x):
                continue
            for sta_x in list(dict_anom_reg[dat][dia][reg_x].keys()):
                if sta_x not in ["tre_rel", "tre_val"]:
                    continue
                for reg_y in list(dict_anom_reg[dat][dia].keys()):
                    if reg_y not in ["n30e", "n34e"]:
                        continue
                    for sta_y in list(dict_anom_reg[dat][dia][reg_y].keys()):
                        if sta_y in ["tre_rel", "tre_val"]:
                            continue
                        # concatenate epochs
                        da_x = copy__deepcopy(dict_anom_reg[dat][dia][reg_x][sta_x])
                        da_y = copy__deepcopy(dict_anom_reg[dat][dia][reg_y][sta_y])
                        # correlation
                        da_o = cross_linear_regression(da_x, da_y, list(range(-10, 21, 1)), dim="year", stat="corr",
                                                       skipna=True)
                        # save
                        dia_x = "_".join([sta_x.split("_")[0], dia] + sta_x.split("_")[1:] + [reg_x])
                        sta_o, det_o = sta_y.split("_")[0], sta_y.split("_")[-1]
                        put_in_dict(correlation_lag, copy__deepcopy(da_o), dia_x, sta_o, reg_y, dat, det_o)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: correlation along the equator
    group, panel = "group_01", "panel_01"
    print("correlation along the equator", panel)
    for dia_x in list(correlation.keys()):
        list_sta = list(reversed(list(correlation[dia_x].keys())))
        for ii, sta in enumerate(list_sta):
            list_reg = list(reversed(list(correlation[dia_x][sta].keys())))
            for jj, reg in enumerate(list_reg):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                tuple_k = (dia_x, grp, pan)
                print(dia_x.ljust(10), sta, reg, tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], ["longitude", "correlation"]
                for vv, d1 in zip(l1, l2):
                    if check_dict_levels(fig_ticks, d1, panel):
                        for k1, k2 in fig_ticks[d1][panel].items():
                            k3 = str(vv) + str(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
                            if (k3 == "x_nam" and sta != list_sta[-1]) or (k3 == "y_nam" and jj != 0):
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
                if ii == 0:
                    put_in_dict(plot_data, fig_titles[reg], *tuple_k + ("title_col",))
                if jj == 0:
                    put_in_dict(plot_data, fig_titles[sta], *tuple_k + ("title_row",))
                # -- curve
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                for dat in list(correlation[dia_x][sta][reg].keys()):
                    for det, da in correlation[dia_x][sta][reg][dat].items():
                        lc += [fig_colors[dat] if dat in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[det] if det in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [da["lon"].values]
                        ly += [da.values]
                        lz += [3]
                list_lc = list(reversed(sorted([k for k in list(fig_colors.keys())
                                                if k in ["COBE2", "ERSSTv5", "ERSSTv6", "HadISST"]],
                                               key=lambda s: s.lower())))
                list_ls = list(reversed(sorted([k for k in list(fig_linestyles.keys()) if k in ["ano", "det", "rel"]],
                                               key=lambda s: s.lower())))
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
                    # legend line style
                    for kk, nn in enumerate(list_ls):
                        lc += ["k"]
                        ls += [fig_linestyles[nn] if nn in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [[x1 + 2 * dx, x1 + 10 * dx]]
                        ly += [[y1 + (5 + kk * 7) * dy] * 2]
                        lz += [1]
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
                    for kk, nn in enumerate(list_lc):
                        lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                        lf += [15]
                        lh += ["right"]
                        lt += [nn]
                        lv += ["center"]
                        lx += [x2 - 2 * dx]
                        ly += [y1 + (5 + kk * 7) * dy]
                    for kk, nn in enumerate(list_ls):
                        lc += ["k"]
                        lf += [15]
                        lh += ["left"]
                        lt += [fig_titles[nn] if nn in list(fig_titles.keys()) else nn]
                        lv += ["center"]
                        lx += [x1 + 12 * dx]
                        ly += [y1 + (5 + kk * 7) * dy]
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
    for dat in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dat].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dat, str(nbr_y), "equ")))
        # plot
        fig_basic(plot_data[dat], list_names, 1, figure_axes[dat], fig_format, figure_name_and_path,
                  figure_panel_size[dat], fig_title_bool=True, panel_param=panel_param)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: lagged-correlation
    group, panel = "group_01", "panel_01"
    print("lagged-correlation", panel)
    for dia_x in list(correlation_lag.keys()):
        list_sta = list(reversed(list(correlation_lag[dia_x].keys())))
        for ii, sta in enumerate(list_sta):
            list_reg = list(reversed(list(correlation_lag[dia_x][sta].keys())))
            for jj, reg in enumerate(list_reg):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                tuple_k = (dia_x, grp, pan)
                print(dia_x.ljust(10), sta, reg, tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], ["lag", "correlation"]
                for vv, d1 in zip(l1, l2):
                    if check_dict_levels(fig_ticks, d1, panel):
                        for k1, k2 in fig_ticks[d1][panel].items():
                            k3 = str(vv) + str(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
                            if (k3 == "x_nam" and sta != list_sta[-1]) or (k3 == "y_nam" and jj != 0):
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
                if ii == 0:
                    put_in_dict(plot_data, fig_titles[reg], *tuple_k + ("title_col",))
                if jj == 0:
                    put_in_dict(plot_data, fig_titles[sta], *tuple_k + ("title_row",))
                # -- curve
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                for dat in list(correlation_lag[dia_x][sta][reg].keys()):
                    for det, da in correlation_lag[dia_x][sta][reg][dat].items():
                        lc += [fig_colors[dat] if dat in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[det] if det in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [da["lag"].values]
                        ly += [da.values]
                        lz += [3]
                list_lc = list(reversed(sorted([k for k in list(fig_colors.keys())
                                                if k in ["COBE2", "ERSSTv5", "ERSSTv6", "HadISST"]],
                                               key=lambda s: s.lower())))
                list_ls = list(reversed(sorted([k for k in list(fig_linestyles.keys()) if k in ["ano", "det", "rel"]],
                                               key=lambda s: s.lower())))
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
                    # legend line style
                    for kk, nn in enumerate(list_ls):
                        lc += ["k"]
                        ls += [fig_linestyles[nn] if nn in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [[x1 + 2 * dx, x1 + 10 * dx]]
                        ly += [[y1 + (5 + kk * 7) * dy] * 2]
                        lz += [1]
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
                    lc += ["k"] * 2
                    lf += [15] * 2
                    lh += ["right", "left"]
                    lt += ["SST trend leads", "SST trend lags"]
                    lv += ["top"] * 2
                    lx += [0 - 2 * dx, 0 + 2 * dx]
                    ly += [y2 - 2 * dy] * 2
                    for kk, nn in enumerate(list_lc):
                        lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                        lf += [15]
                        lh += ["right"]
                        lt += [nn]
                        lv += ["center"]
                        lx += [x2 - 2 * dx]
                        ly += [y1 + (5 + kk * 7) * dy]
                    for kk, nn in enumerate(list_ls):
                        lc += ["k"]
                        lf += [15]
                        lh += ["left"]
                        lt += [fig_titles[nn] if nn in list(fig_titles.keys()) else nn]
                        lv += ["center"]
                        lx += [x1 + 12 * dx]
                        ly += [y1 + (5 + kk * 7) * dy]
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
    for dat in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dat].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dat, str(nbr_y), "lag")))
        # plot
        fig_basic(plot_data[dat], list_names, 1, figure_axes[dat], fig_format, figure_name_and_path,
                  figure_panel_size[dat], fig_title_bool=True, panel_param=panel_param)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    for ii, reg1 in enumerate(["n30e", "n34e"]):
        pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1])).zfill(2)
        grp = copy__deepcopy(reg1)
        tuple_k = ("time", grp, pan)
        print(reg1, tuple_k)
        # panel size
        tk = tuple_k[:-2]
        if not check_dict_levels(figure_panel_size, *tk + (pan,)):
            put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
            for k1, k2 in fig_panel_size.items():
                if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                    put_in_dict(figure_panel_size, k2, *tk + (k1,))
        # panel axes definition
        l1, l2 = ["x_", "y_", "y2_"], ["year", "tre", "std"]
        for vv, d1 in zip(l1, l2):
            if check_dict_levels(fig_ticks, d1, panel):
                for k1, k2 in fig_ticks[d1][panel].items():
                    k3 = str(vv) + str(k1)
                    if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                        continue
                    tmp = copy__deepcopy(k2)
                    if (k3 == "x_nam" and ii != 1) or k3 == "y2_nam":
                        tmp = ""
                    put_in_dict(figure_axes, copy__deepcopy(tmp), *tuple_k + (k3,))
                    if k3 == "y2_tic":
                        tmp = [""] * len(tmp)
                        put_in_dict(figure_axes, copy__deepcopy(tmp), *tuple_k + ("y2_lab",))
        dt = {}
        if check_dict_levels(figure_axes, *tuple_k):
            dt = read_from_dict(figure_axes, *tuple_k)
        # test possibility to plot text / legend
        do_legend = False
        if "x_lim" in list(dt.keys()) and "y_lim" in list(dt.keys()) and dt["x_lim"] is not None and \
                dt["y_lim"] is not None:
            do_legend = True
        # -- title
        put_in_dict(plot_data, fig_titles[reg1], *tuple_k + ("title_row",))
        # -- curve
        lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
        for dat in list(dict_anom_reg.keys()):
            for dia in list(dict_anom_reg[dat].keys()):
                for reg2 in list(dict_anom_reg[dat][dia].keys()):
                    for typ, da in dict_anom_reg[dat][dia][reg2].items():
                        if not ((typ in ["tre_rel", "tre_val"] and reg2 == "n50e") or
                                (typ in ["ske_ano", "ske_det", "ske_rel"] and reg2 == reg1)):
                            continue
                        lc += [fig_colors[typ] if typ in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[dat] if dat in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [da["year"].values]
                        ly += [da.rolling(**{"year": 5}, min_periods=1, center=True).mean().values * (
                            1 if typ in ["tre_val"] else 2)]
                        lz += [3]
        list_lc = list(reversed(sorted([k for k in list(fig_colors.keys()) if k in ["ske", "std", "tre"]],
                                       key=lambda s: s.lower())))
        list_ls = list(reversed(sorted(
            [k for k in list(fig_linestyles.keys()) if k in ["COBE2", "ERSSTv5", "ERSSTv6", "HadISST"]],
            key=lambda s: s.lower())))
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
            # legend line style
            for kk, nn in enumerate(list_ls):
                lc += ["k"]
                ls += [fig_linestyles[nn] if nn in list(fig_linestyles.keys()) else ":"]
                lw += [2]
                lx += [[x1 + 2 * dx, x1 + 10 * dx]]
                ly += [[y1 + (5 + kk * 7) * dy] * 2]
                lz += [1]
        plot_type = "cur"
        if len(lx) > 0 and len(lx) == len(ly):
            put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
            put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
            put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
            put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
            put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
            put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
        lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
        for dat in list(dict_anom_reg.keys()):
            for dia in list(dict_anom_reg[dat].keys()):
                for reg2 in list(dict_anom_reg[dat][dia].keys()):
                    for typ, da in dict_anom_reg[dat][dia][reg2].items():
                        if not (typ in ["std_ano", "std_det", "std_rel"] and reg2 == reg1):
                            continue
                        lc += [fig_colors[typ] if typ in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[dat] if dat in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [da["year"].values]
                        ly += [da.rolling(**{"year": 5}, min_periods=1, center=True).mean().values]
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
            y1b, y2b = dt["y2_lim"] if "y2_lim" in list(dt.keys()) else (y1, y2)
            dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
            dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
            # legend
            for kk, nn in enumerate(list_lc):
                lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                lf += [15]
                lh += ["right"]
                lr += [0]
                lt += [nn]
                lv += ["center"]
                lx += [x2 - 2 * dx]
                ly += [y1 + (5 + kk * 7) * dy]
            for kk, nn in enumerate(list_ls):
                lc += ["k"]
                lf += [15]
                lh += ["left"]
                lr += [0]
                lt += [fig_titles[nn] if nn in list(fig_titles.keys()) else nn]
                lv += ["center"]
                lx += [x1 + 12 * dx]
                ly += [y1 + (5 + kk * 7) * dy]
            # second y axis
            l1, l2 = ["y2_"], ["std"]
            for vv, d1 in zip(l1, l2):
                if check_dict_levels(fig_ticks, d1, panel):
                    for k1, k2 in fig_ticks[d1][panel].items():
                        if k1 in ["nam"]:
                            lc += ["r"]
                            lf += [15]
                            lh += ["right"]
                            lr += [90]
                            lt += [k2]
                            lv += ["center"]
                            lx += [x2 + 30 * dx]  # [x2 + 22.15 * dx]
                            ly += [(y1 + y2) / 2]
                        elif k1 in ["tic"] and isinstance(k2, list):
                            lc += ["r"] * len(k2)
                            lf += [15] * len(k2)
                            lh += ["left"] * len(k2)
                            lr += [0] * len(k2)
                            lt += [str(k3) for k3 in k2]
                            lv += ["center"] * len(k2)
                            lx += [x2 + 4.25 * dx] * len(k2)
                            ly += [y1 + (k3 - y1b) * (y2 - y1) / (y2b - y1b) - 0.82 * dy for k3 in k2]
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
    for dat in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dat].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dat, str(nbr_y), "tim")))
        # plot
        fig_basic(plot_data[dat], list_names, 1, figure_axes[dat], fig_format, figure_name_and_path,
                  figure_panel_size[dat], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e36_trend_vs_enso_1945_plot()
