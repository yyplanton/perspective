# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Time series of variables values vs. detrended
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
from numpy import sign as numpy__sign

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import get_time_plot
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import correlation_pearson, student_confidence_interval
from perspective.wrapper.xarray_base import numpy__array, cf_dim_to_dim, concatenate, mean_weighted, polyval
from perspective.wrapper.xarray_tools import detrend, internanual_anomalies, select_region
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
    "data_experiment": "historical050",
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "sst": ["COBE2", "ERSSTv6", "OISSTv2HR"],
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
        "gxe1": {"X": (180, 270), "Y": (-5, 5)},
        "gxw1": {"X": (120, 180), "Y": (-5, 5)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "n43e": {"X": (160, 270), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "peqs": {"X": (180, 280), "Y": (-20, 10)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "d020": ["pequ", "peqw", "peqe"],  # ["tilt"],
        "prc": ["n30e", "n34e", "n40e"],
        "nhf": ["n34e"],
        "ssh": ["pequ", "peqw", "peqe"],  # ["tilt"],
        "sst": ["n34e"],
        "taux": ["n34e", "pequ", "peqw"],  # ["peqw"],
        "t300": ["pequ", "peqw", "peqe"],  # ["tilt"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "pequ",
        "nhf": "n34e",
        "prc": "n34e",
        "ssh": "pequ",
        "sst": "n34e",
        "taux": "n40e",  # "pequ",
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
        "panel_01": {"x_delt": 2, "x_size": 16, "y_delt": 2, "y_size": 8},
        "panel_11": {"x_delt": 2, "x_size": 8, "y_delt": 2, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "ano": "k",
        "de1": "limegreen",
        "de2": "orange",
        "de3": "violet",
        "beg": "dodgerblue",
        "end": "red",
        "re1": "orangered",
        "re2": "b",
        "re3": "y",
        "re4": "peru",
        "re5": "violet",
    },
    # line styles
    "fig_linestyles": {
        "de1": "-.",
        "de2": "-.",
        "de3": "-.",
        "beg": "--",
        "end": "--",
    },
    # markers
    "fig_markers": {
        "ano": "s",
        "de1": "*",
        "de2": "orange",
        "de3": "violet",
        "beg": "dodgerblue",
        "end": "red",
        "re1": "D",
        "re2": "^",
        "re3": "v",
        "re4": ">",
        "re5": "<",
    },
    # ticks
    "fig_ticks": {
        "sst--n34e": {
            "panel_01": {
                "lim": [-3.0, 3.0],
                "nam": "N3.4 SSTA ($^\\circ$C)",
                "nbr_minor": 2,
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "2026": {
            "panel_11": {
                "x_lab": ["October", "November"],
                "x_lim": [-1, 3],
                "x_nam": "",
                "x_nbr_minor": 0,
                "x_tic": [0, 2],
                "y_lim": [2.0, 3.2],
                "y_nam": "N3.4 SSTA ($^\\circ$C)",
                "y_tic": [round(k / 10, 1) for k in range(20, 33, 3)],
            },
        },
        "year": {
            "panel_01": {
                "lab": [str(k) for k in range(1950, 2028, 10)],
                "lim": [1950, 2027],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(1950, 2028, 10)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "nino_mod": "mod. El Nino",
        "other": "other",
        # regions
        "grx1": "East minus West EP",
        "n30e": "Nino3",
        "n34e": "Nino3.4",
        "n40e": "Nino4",
        "n43e": "Nino3&4",
        "peqe": "East EP [5S/N ; 80-155$^\\circ$W]",
        "pequ": "EP [5S/N ; 120$^\\circ$E-80$^\\circ$W]",
        "peqw": "West EP [5S/N ; 120$^\\circ$E-155$^\\circ$W]",
        "tilt": "East minus West EP",
        # tend
        "ano": "anomalies (departure from 1991-2020)",
        # "de1": "detrended anomalies (1st order)",
        "de1": "detrended anomalies",
        "de2": "detrended anomalies (2nd order)",
        "de3": "detrended anomalies (3rd order)",
        "re1": "relative anomalies (Trop [20$^\\circ$S/N])",
        # "re2": "detrended (1st order) relative anomalies (Trop [20$^\\circ$S/N])",
        "re2": "detrended relative anomalies (Trop [20$^\\circ$S/N])",
        "re3": "anomalies - (Trop - [5$^\\circ$S/N ; 120$^\\circ$E-80$^\\circ$W])",
        "re4": "anomalies - (Trop - [20$^\\circ$S-10$^\\circ$N ; 180$^\\circ$E-80$^\\circ$W])",
        "re5": "anomalies - (Trop - [5$^\\circ$S/N ; 160$^\\circ$E-90$^\\circ$W])",
        "2026": "2026 anomalies comparison",
    },
    # panel parameters (to modify default values in enso_evolution_with_cc.lib_plot.panels)
    "panel_param": {
        "title_col_h": "center",
        "title_col_x": 50,
        "title_col_y": 5,
        "title_row_x": 25,
    },
}
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Main
# ---------------------------------------------------------------------------------------------------------------------#
def e39_roni_tests_plot(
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
        data_observational_datasets=data_observational_datasets)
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
    # -- interannual anomalies
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # anomalies
            da = internanual_anomalies(da, year_b=1991, year_e=2020)
            # save
            put_in_dict(dict_anom, copy__deepcopy(da), dia, "ano", dat)
    # deal with trends
    for dia in list(dict_anom.keys()):
        for det in list(dict_anom[dia].keys()):
            for dat in list(dict_anom[dia][det].keys()):
                # array
                da = copy__deepcopy(dict_anom[dia][det][dat])
                dim_t = cf_dim_to_dim(da, "T")
                # detrend 1st
                da_o = detrend(da, deg=1, dim=dim_t)
                da_o -= da_o.mean(dim=dim_t, skipna=True)
                put_in_dict(dict_anom, copy__deepcopy(da_o), dia, "de1", dat)
                # # detrend 2nd
                # put_in_dict(dict_anom, copy__deepcopy(detrend(da, deg=2, dim=dim_t)), dia, "de2", dat)
                # # detrend 3rd
                # put_in_dict(dict_anom, copy__deepcopy(detrend(da, deg=3, dim=dim_t)), dia, "de3", dat)
                # relative?
                if dia in ["sst"]:
                    da_n = select_region(da, **proc_region_definition[proc_region_norm[dia]])
                    da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
                    # compute rSST
                    da_tr = select_region(da, **proc_region_definition["tron"])
                    da_o = copy__deepcopy(da) - mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                    da_on = select_region(da_o, **proc_region_definition[proc_region_norm[dia]])
                    da_on = mean_weighted(da_on, dim=("X", "Y"), skipna=True)
                    da_o *= da_n.std(dim=dim_t) / da_on.std(dim=dim_t)
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dia, "re1", dat)
                    # compute detrended rSST
                    da_tr = select_region(da, **proc_region_definition["tron"])
                    da_o = copy__deepcopy(da) - mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                    da_o = detrend(da_o, deg=1, dim=dim_t)
                    da_o -= da_o.mean(dim=dim_t, skipna=True)
                    da_on = select_region(da_o, **proc_region_definition[proc_region_norm[dia]])
                    da_on = mean_weighted(da_on, dim=("X", "Y"), skipna=True)
                    da_o *= da_n.std(dim=dim_t) / da_on.std(dim=dim_t)
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dia, "re2", dat)
                    # compute rSST (tropic minus equatorial Pacific)
                    da_tr2 = select_region(da_tr, mask_outside=False, **proc_region_definition["pequ"])
                    da_o = copy__deepcopy(da) - mean_weighted(da_tr2, dim=("X", "Y"), skipna=True)
                    da_on = select_region(da_o, **proc_region_definition[proc_region_norm[dia]])
                    da_on = mean_weighted(da_on, dim=("X", "Y"), skipna=True)
                    da_o *= da_n.std(dim=dim_t) / da_on.std(dim=dim_t)
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dia, "re3", dat)
                    # compute rSST (tropic minus large equatorial Pacific)
                    da_tr2 = select_region(da_tr, mask_outside=False, **proc_region_definition["peqs"])
                    da_o = copy__deepcopy(da) - mean_weighted(da_tr2, dim=("X", "Y"), skipna=True)
                    da_on = select_region(da_o, **proc_region_definition[proc_region_norm[dia]])
                    da_on = mean_weighted(da_on, dim=("X", "Y"), skipna=True)
                    da_o *= da_n.std(dim=dim_t) / da_on.std(dim=dim_t)
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dia, "re4", dat)
                    # compute rSST (tropic minus n3 & n4)
                    da_tr2 = select_region(da_tr, mask_outside=False, **proc_region_definition["n43e"])
                    da_o = copy__deepcopy(da) - mean_weighted(da_tr2, dim=("X", "Y"), skipna=True)
                    da_on = select_region(da_o, **proc_region_definition[proc_region_norm[dia]])
                    da_on = mean_weighted(da_on, dim=("X", "Y"), skipna=True)
                    da_o *= da_n.std(dim=dim_t) / da_on.std(dim=dim_t)
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dia, "re5", dat)
    # -- region average
    dict_anom_reg = {}
    for dia in list(dict_anom.keys()):
        for det in list(dict_anom[dia].keys()):
            for dat in list(dict_anom[dia][det].keys()):
                # array
                da = copy__deepcopy(dict_anom[dia][det][dat])
                # dimensions
                dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                for reg in proc_region[dia.split("--")[0]]:
                    l2 = ["peqe", "peqw"] if reg == "tilt" else (["gxe1", "gxw1"] if reg == "grx1" else [reg])
                    da_o = None
                    for re2 in l2:
                        # select region
                        da_t = select_region(da, **proc_region_definition[re2])
                        # horizontal average
                        da_t = mean_weighted(da_t, dim=("X", "Y"), skipna=True)
                        # compute region diff
                        da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                    # save
                    put_in_dict(dict_anom_reg, copy__deepcopy(da_o).compute(), "--".join([dia, reg]), det, dat)
    # -- regroup datasets
    to_plot = {}
    for dia in list(dict_anom_reg.keys()):
        for det in list(dict_anom_reg[dia].keys()):
            # array
            da = concatenate(tuple(da for da in dict_anom_reg[dia][det].values()), dim="dataset")
            # save
            put_in_dict(to_plot, da.compute(), dia, det)
    # min-max
    dict_min_max = {}
    for dia in sorted(list(to_plot.keys()), key=lambda s: s.lower()):
        for da in to_plot[dia].values():
            put_in_dict(dict_min_max, [float(da.min().values), float(da.max().values)], dia)
    for dia, tmp in dict_min_max.items():
        print(dia.ljust(10), "{0:.2f}".format(round(min(tmp), 2)).rjust(10),
                "{0:.2f}".format(round(max(tmp), 2)).rjust(10))
    # -- epochs mean
    to_plot_mean = {}
    nbr_y = 25
    for dia in list(dict_anom_reg.keys()):
        for det in list(dict_anom_reg[dia].keys()):
            for per in ["beg", "end"]:
                da_o = ()
                for dat in list(dict_anom_reg[dia][det].keys()):
                    # array
                    da = copy__deepcopy(dict_anom_reg[dia][det][dat])
                    dim_t = cf_dim_to_dim(da, "T")
                    # select
                    k1, k2 = (0, nbr_y * 12) if per == "beg" else (da[dim_t].size - nbr_y * 12, da[dim_t].size)
                    da_t = da.isel(indexers={dim_t: slice(k1, k2)})
                    # auto correlation
                    acf = concatenate(
                        [correlation_pearson(da_t, da_t.shift(shifts={dim_t: k}), dim=dim_t).assign_coords(lag=k)
                         for k in range(0, 121)],
                        dim="lag")
                    # decorrelation time
                    decorrelation_time, nbr = 0, 2
                    for k1, (r1, r2) in enumerate(zip(acf.values[0: -1], acf.values[1:])):
                        if numpy__sign(r1) != numpy__sign(r2):
                            nbr -= 1
                        if nbr == 0:
                            decorrelation_time = copy__deepcopy(k1)
                            break
                    # dimensionless factor by which the effective degrees of freedom are reduced relative to the number
                    # of data points in each interval
                    tau = 1 + sum(acf.values[:decorrelation_time] ** 2)
                    # degrees of freedom
                    n_star = float(da_t[dim_t].size / tau)
                    # uncertainty on mean taking into account autocorrelation
                    da_o += (student_confidence_interval(da_t, dim=dim_t, size=n_star),)
                da_o = concatenate(da_o, dim="dataset")
                # save
                put_in_dict(to_plot_mean, copy__deepcopy(da_o.compute()), dia, det, per)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    list_dia_reg = list(to_plot.keys())
    for dia_reg in list_dia_reg:
        dia, reg = dia_reg.split("--")
        list_det = sorted([k for k in list(to_plot[dia_reg].keys())
                           if not((k[:2] == "re" and int(k[-1]) in list(range(2, 10))) or
                                  (k[:2] == "de" and int(k[-1]) in list(range(1, 10))))], key=lambda s: s.lower())
        # list_det = sorted(list(to_plot[dia_reg].keys()), key=lambda s: s.lower())
        for ii, det in enumerate(list_det):
            pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + 0).zfill(2)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
            tuple_k = (dia_reg, grp, pan)
            print(dia.ljust(10), reg.ljust(5), det, tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["year", dia_reg]
            for vv, d1 in zip(l1, l2):
                if check_dict_levels(fig_ticks, d1, panel):
                    for k1, k2 in fig_ticks[d1][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                            continue
                        tmp = copy__deepcopy(k2)
                        if k3 == "x_nam" and det != list_det[-1]:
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
            put_in_dict(plot_data, fig_titles[det], *tuple_k + ("title_col",))
            # -- curve
            da = copy__deepcopy(to_plot[dia_reg][det])
            dim_t = cf_dim_to_dim(da, "T")
            da_s = da.rolling(dim={dim_t: 3}, center=True, min_periods=1).mean()
            # time series
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            lc += ["k"]
            ls += ["-"]
            lw += [2]
            lx += [get_time_plot(da_s[dim_t].to_index())]
            ly += [da_s.mean(dim="dataset").values]
            lz += [4]
            # trend
            for deg in range(1, 2, 1):  # range(1, 4, 1):
                tmp = "de" + str(deg)
                # compute trend
                p = da.polyfit(dim_t, deg, skipna=True)
                da_t = polyval(da[dim_t], p["polyfit_coefficients"], degree_dim="degree")
                # plot
                lc += [fig_colors[tmp] if tmp in list(fig_colors.keys()) else "cyan"]
                ls += [fig_linestyles[tmp] if tmp in list(fig_linestyles.keys()) else ":"]
                lw += [2]
                lx += [get_time_plot(da_t[dim_t].to_index())]
                ly += [da_t.mean(dim="dataset").values]
                lz += [5]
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
                # beg vs. end
                for per, da_t1 in to_plot_mean[dia_reg][det].items():
                    # select
                    k1, k2 = (0, nbr_y * 12) if per == "beg" else (da[dim_t].size - nbr_y * 12, da[dim_t].size)
                    da_t2 = da.isel(indexers={"time": slice(k1, k2)})
                    # plot
                    lc += [fig_colors[per] if per in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[per] if per in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [get_time_plot(da_t2["time"].to_index())]
                    ly += [[float(da_t1.mean(dim="dataset", skipna=True).mean(dim="interval", skipna=True).values)]
                           * da_t2["time"].size]
                    lz += [6]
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
            # time series
            la += [0.3]
            lc += ["k"]
            lx += [get_time_plot(da_s[dim_t].to_index())]
            ly1 += [da_s.min(dim="dataset", skipna=True).values]
            ly2 += [da_s.max(dim="dataset", skipna=True).values]
            lz += [2]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # beg vs. end
                for per, da_t1 in to_plot_mean[dia_reg][det].items():
                    # select
                    k1, k2 = (0, nbr_y * 12) if per == "beg" else (da[dim_t].size - nbr_y * 12, da[dim_t].size)
                    da_t2 = da.isel(indexers={dim_t: slice(k1, k2)})
                    # plot
                    la += [0.3]
                    lc += [fig_colors[per] if per in list(fig_colors.keys()) else "cyan"]
                    lx += [get_time_plot(da_t2[dim_t].to_index())]
                    ly1 += [[da_t1.mean(dim="dataset").min(dim="interval", skipna=True).values] * da_t2["time"].size]
                    ly2 += [[da_t1.mean(dim="dataset").max(dim="interval", skipna=True).values] * da_t2["time"].size]
                    lz += [3]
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
                # trend
                for kk, deg in enumerate(range(1, 0, -1)):  # enumerate(range(3, 0, -1)):
                    tmp = "de" + str(deg)
                    # compute trend
                    p = da.polyfit(dim_t, deg, skipna=True)["polyfit_coefficients"]
                    p = p.mean(dim=["dataset"]) * 1e9 * 60 * 60 * 24 * 3652.5
                    # plot
                    lc += [fig_colors[tmp] if tmp in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    # tt = ("1$^{st}$" if deg == 1 else ("2$^{nd}$" if deg == 1 else "3$^{rd}$"))+ " order:"
                    # for k3 in range(1, 4, 1):
                    #     if k3 not in p["degree"].values.tolist():
                    #         continue
                    #     coef = "{0:+.3f}".format(round(float(p.sel(indexers={"degree": k3}).values), 3))
                    #     tt += " " + str(coef) + "x" + ("" if k3 == 1 else "$^{" + str(k3) + "}$")
                    tt = "trend:"
                    for k3 in range(1, 4, 1):
                        if k3 not in p["degree"].values.tolist():
                            continue
                        coef = "{0:+.3f}".format(round(float(p.sel(indexers={"degree": k3}).values), 3))
                        tt += " " + str(coef)
                    tt += " $^\\circ$C.decade$^{-1}$"
                    lt += [tt]
                    lv += ["center"]
                    lx += [x1 + 2 + dx]
                    ly += [y1 + (kk * 7 + 5) * dy]
                # beg vs. end
                for per, da_t in to_plot_mean[dia_reg][det].items():
                    tt = "{0:+.3f}".format(round(float(da_t.mean(dim="dataset").mean(dim="interval").values), 3))
                    tt += " (" + "{0:+.3f}".format(round(float(da_t.mean(dim="dataset").min(dim="interval").values), 3))
                    tt += " ; "
                    tt += "{0:+.3f}".format(round(float(da_t.mean(dim="dataset").max(dim="interval").values), 3)) + ")"
                    # plot
                    lc += [fig_colors[per] if per in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left" if per == "beg" else "right"]
                    lt += [tt]
                    lv += ["center"]
                    lx += [1954 if per == "beg" else x2 - 2 * dx]
                    ly += [y2 - 5 * dy]
            plot_type = "text"
            if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                put_in_dict(plot_data, copy__deepcopy(lv), *tuple_k + (str(plot_type) + "_va",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
    # panel 11: 2026 comparison
    group, panel = "group_21", "panel_11"
    print("2026 comparison", panel)
    list_dia_reg = list(to_plot.keys())
    for dia_reg in list_dia_reg:
        dia, reg = dia_reg.split("--")
        pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + 0).zfill(2)
        grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + 0).zfill(2)
        tuple_k = (dia_reg, grp, pan)
        print(dia.ljust(10), reg.ljust(5), tuple_k)
        # panel size
        tk = tuple_k[:-2]
        if not check_dict_levels(figure_panel_size, *tk + (pan,)):
            put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
            for k1, k2 in fig_panel_size.items():
                if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                    put_in_dict(figure_panel_size, k2, *tk + (k1,))
        # panel axes definition
        if check_dict_levels(fig_ticks, "2026", panel):
            for k1, k2 in fig_ticks["2026"][panel].items():
                if check_dict_levels(figure_axes, *tuple_k + (k1,)):
                    continue
                tmp = copy__deepcopy(k2)
                put_in_dict(figure_axes, tmp, *tuple_k + (k1,))
        dt = {}
        if check_dict_levels(figure_axes, *tuple_k):
            dt = read_from_dict(figure_axes, *tuple_k)
        # test possibility to plot text / legend
        do_legend = False
        if "x_lim" in list(dt.keys()) and "y_lim" in list(dt.keys()) and dt["x_lim"] is not None and \
                dt["y_lim"] is not None:
            do_legend = True
        # -- title
        put_in_dict(plot_data, fig_titles["2026"], *tuple_k + ("title_col",))
        # -- marker
        lc, lm, ls, lw, lx, ly, lz = [], [], [], [], [], [], []
        for k1, k2 in zip([0, 2], [-2, -1]):
            list_det = sorted(list(to_plot[dia_reg].keys()), key=lambda s: s.lower())
            ind = list_det.index("re1") if "re1" in list_det else 0
            for k3, det in enumerate(list_det):
                da = copy__deepcopy(to_plot[dia_reg][det])
                da = da.isel(indexers={"time": da["time"].size + k2})
                lc += [fig_colors[det] if det in list(fig_colors.keys()) else "cyan"]
                lm += [fig_markers[det] if det in list(fig_markers.keys()) else "o"]
                ls += [100]
                lw += [0.5]
                lx += [k1 + (k3 - ind) * 0.2]
                ly += [float(da.mean(dim="dataset", skipna=True).values)]
                lz += [5 - ind]
        plot_type = "mar"
        if len(lx) > 0 and len(lx) == len(ly):
            put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
            put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
            put_in_dict(plot_data, copy__deepcopy(lm), *tuple_k + (str(plot_type) + "_m",))
            put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_s",))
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
            # difference with relative sst
            for k1, k2 in zip([0, 2], [-2, -1]):
                list_det = sorted(list(to_plot[dia_reg].keys()), key=lambda s: s.lower())
                ind = list_det.index("re1") if "re1" in list_det else 0
                for k3, det in enumerate(list_det):
                    if det == "re1":
                        continue
                    da = copy__deepcopy(to_plot[dia_reg][det])
                    v1 = da.isel(indexers={"time": da["time"].size + k2})
                    v2 = copy__deepcopy(v1)
                    if "re1" in list_det:
                        da = copy__deepcopy(to_plot[dia_reg]["re1"])
                        v2 -= da.isel(indexers={"time": da["time"].size + k2})
                    v1 = float(v1.mean(dim="dataset", skipna=True).values)
                    v2 = float(v2.mean(dim="dataset", skipna=True).values)
                    lc += [fig_colors[det] if det in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left" if abs(v2) > 0.3 else ("right" if (k3 - ind) % 2 == 0 or abs(v2) > 0.1 else "left")]
                    lr += [0 if abs(v2) > 0.1 else 45]
                    lt += ["{0:+.2f}".format(round(v2, 2))]
                    lv += ["center" if abs(v2) > 0.1 else ("top" if (k3 - ind) % 2 == 0 else "bottom")]
                    lx += [k1 + (k3 - ind) * 0.2 + (
                        4 if abs(v2) > 0.3 else (-4 if abs(v2) > 0.1 else (6 if (k3 - ind) % 2 == 0 else -6))) * dx]
                    ly += [v1 + (0 if abs(v2) > 0.1 else (-3 if (k3 - ind) % 2 == 0 else 2)) * dy]
            # legend
            list_det = sorted(list(to_plot[dia_reg].keys()), key=lambda s: s.lower())
            for k3, det in enumerate(list_det):
                lc += [fig_colors[det] if det in list(fig_colors.keys()) else "cyan"]
                lf += [15]
                lh += ["left"]
                lr += [0]
                lt += [fig_titles[det]]
                lv += ["center"]
                lx += [x2 + 5 * dx]
                ly += [y2 - (k3 * 7 + 5) * dy]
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
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dat)))
        # plot
        fig_basic(plot_data[dat], list_names, 1, figure_axes[dat], fig_format, figure_name_and_path,
                  figure_panel_size[dat], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e39_roni_tests_plot()
