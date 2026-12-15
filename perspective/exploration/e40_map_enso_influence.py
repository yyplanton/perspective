# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: maps of ENSO correlation whole months & NDJ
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
from perspective.plots.panels import pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import correlation_pearson
from perspective.wrapper.xarray_base import numpy__array, numpy__nan, xarray, cf_dim_to_dim, concatenate, mean_weighted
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
    "data_diagnostics": ["sst"],
    # experiment: str
    "data_experiment": "historical",
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "ERSSTv6"],
        "t300": ["GODAS", "ORAS5"],
        "taux": ["GODAS", "ORAS5"],
        "tauy": ["GODAS", "ORAS5"],
    },
    #
    # -- Data processing
    #
    # splice time series: int
    "proc_sp": 2,
    # select year
    "proc_ye": {},
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "equa": {"X": (120, 275), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "peqe": {"X": (180, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 180), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "prc": ["equa"],
        "sst": ["n34e"],
        "t300": ["equa"],
        "taux": ["equa"],
        "tauy": ["equa"],
        "taum": ["equa"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "prc": "equa",
        "sst": "n34e",
        "t300": "equa",
        "taux": "n40e",
        "tauy": "n40e",
        "taum": "n40e",
    },
    #
    # -- Figure
    #
    # figure format: eps, pdf, png, svg
    "fig_format": "pdf",
    # size of each panel
    "fig_panel_size": {
        "frac": {"x": 0.02, "y": 0.02},
        "panel_01": {"x_delt": 50, "x_size": 360, "y_delt": 40, "y_size": 60},
    },
    # colors
    "fig_colors": {},
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "correlation": {
            "panel_01": {
                "x_lim": [20, 380],
                "x_nam": "",
                "x_nbr_minor": 8,
                "x_tic": [90, 180, 270, 360],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_nbr_minor": 2,
                "y_tic": list(range(-30, 31, 30)),
                "map_c_cbar": "cmo.balance",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                "map_c_tic": [round(k / 10, 1) for k in range(-10, 11, 10)],
                "map_l1_tic": [round(k / 10, 1) for k in range(-9, 10, 2) if abs(k) >= 7],
                "map_l2_tic": [round(k / 10, 1) for k in range(-9, 10, 2) if abs(k) >= 7],
                "region": ["pteq"],
            },
        },
    },
    # titles
    "fig_titles": {
        # tend
        "ano": "anomalies",
        "det": "detrended anomalies",
        "re1": "anomalies - Trop [20$^\\circ$S/N]",
        "re2": "anomalies - EP [5$^\\circ$S/N ; 120$^\\circ$E-80$^\\circ$W]",
        "re3": "anomalies - (Trop - EP)",
        # variable
        "sst--n30e--all": "N3 SSTA\n(all months)",
        "sst--n30e--ndj": "N3 SSTA\n(NDJ mean)",
        "sst--n30e--sondjf": "N3 SSTA\n(Sep-Feb)",
        "sst--n34e--all": "N3.4 SSTA\n(all months)",
        "sst--n34e--ndj": "N3.4 SSTA\n(NDJ mean)",
        "sst--n34e--sondjf": "N3.4 SSTA\n(Sep-Feb)",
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
def e40_map_enso_influence_plot(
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
            if dia in ["sst", "t300"] and float(da.max(skipna=True).values) > 100:
                da -= 273.15
            elif dia == "ssh":
                da *= 10
            elif dia in ["taux", "tauy"]:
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
            put_in_dict(dict_anom, copy__deepcopy(da), dat, dia, "ano")
    # deal with trends
    for dat in list(dict_anom.keys()):
        for dia in list(dict_anom[dat].keys()):
            for det in list(dict_anom[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_anom[dat][dia][det])
                dim_t = cf_dim_to_dim(da, "T")
                # detrend
                da_o = detrend(da, dim=dim_t)
                # save
                put_in_dict(dict_anom, copy__deepcopy(da_o.compute()), dat, dia, "det")
                # relative?
                # if dia in ["sst"]:
                #     dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                #     reg = proc_region_norm[dia]
                #     kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                #           if k1 in list(proc_region_definition[reg].keys())}
                #     da_n = da.sel(indexers=kw)
                #     da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
                #     # compute rSST
                #     reg = "tron"
                #     kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                #           if k1 in list(proc_region_definition[reg].keys())}
                #     da_tr = da.sel(indexers=kw)
                #     da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                #     da_o = copy__deepcopy(da) - da_tr
                #     # adjust variability
                #     da_o *= da_n.std(dim=dim_t) / da_o.std(dim=dim_t)
                #     put_in_dict(dict_anom, copy__deepcopy(da_o.compute()), dat, dia, "re1")
                #     # compute rSST
                #     reg = "pequ"
                #     kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                #           if k1 in list(proc_region_definition[reg].keys())}
                #     da_tr = da.sel(indexers=kw)
                #     da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                #     da_o = copy__deepcopy(da) - da_tr
                #     # adjust variability
                #     da_o *= da_n.std(dim=dim_t) / da_o.std(dim=dim_t)
                #     put_in_dict(dict_anom, copy__deepcopy(da_o.compute()), dat, dia, "re2")
                #     # compute rSST (tropic minus equatorial Pacific)
                #     reg = "tron"
                #     la1, la2 = proc_region_definition[reg]["Y"]
                #     cond = (da[dim_y] >= la1) & (da[dim_y] <= la2)
                #     da_tr = da.where(cond)
                #     reg = "pequ"
                #     la1, la2, lo1, lo2 = proc_region_definition[reg]["Y"] + proc_region_definition[reg]["X"]
                #     cond = (da[dim_y] >= la1) & (da[dim_y] <= la2) & (da[dim_x] >= lo1) & (da[dim_x] <= lo2)
                #     da_tr = da_tr.where(~cond)
                #     da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                #     da_o = copy__deepcopy(da) - da_tr
                #     # adjust variability
                #     da_o *= da_n.std(dim=dim_t) / da_o.std(dim=dim_t)
                #     put_in_dict(dict_anom, copy__deepcopy(da_o.compute()), dat, dia, "re3")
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
                        da_t = mean_weighted(da_t, dim=("X", "Y"), skipna=True)
                        # compute region diff
                        da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                    # save
                    put_in_dict(dict_anom_reg, copy__deepcopy(da_o.compute()), dat, dia, reg, det)
    # -- correlations
    correlations = {}
    for dat in list(dict_anom_reg.keys()):
        for dia in list(dict_anom_reg[dat].keys()):
            for reg in list(dict_anom_reg[dat][dia].keys()):
                for det in list(dict_anom_reg[dat][dia][reg].keys()):
                    # arrays
                    da1 = copy__deepcopy(dict_anom_reg[dat][dia][reg][det])
                    da2 = copy__deepcopy(dict_anom[dat][dia][det])
                    # dimensions
                    dim_t = cf_dim_to_dim(da1, "T")
                    # -- whole time series
                    da_o = correlation_pearson(da1, da2, dim=dim_t, skipna=True)
                    # save
                    put_in_dict(correlations, copy__deepcopy(da_o.compute()), dia, reg, det, "all", dat)
                    # -- boreal winter average
                    sea1 = da1.resample(indexer={dim_t: "QS-NOV"}).mean()
                    sea2 = da2.resample(indexer={dim_t: "QS-NOV"}).mean()
                    sea1 = sea1.sel(indexers={dim_t: sea1[dim_t].dt.month == 11})
                    sea2 = sea2.sel(indexers={dim_t: sea2[dim_t].dt.month == 11})
                    da_o = correlation_pearson(sea1, sea2, dim=dim_t, skipna=True)
                    # save
                    put_in_dict(correlations, copy__deepcopy(da_o.compute()), dia, reg, det, "ndj", dat)
                    # -- boreal fall and winter
                    time = da1[dim_t].dt.month
                    cond = (time >= 9) | (time <= 2)
                    sea1, sea2 = da1.where(cond), da2.where(cond)
                    da_o = correlation_pearson(sea1, sea2, dim=dim_t, skipna=True)
                    # save
                    put_in_dict(correlations, copy__deepcopy(da_o.compute()), dia, reg, det, "sondjf", dat)
    # mean & agreement
    to_plot = {}
    for dia in list(correlations.keys()):
        for reg in list(correlations[dia].keys()):
            for det in list(correlations[dia][reg].keys()):
                for sea in list(correlations[dia][reg][det].keys()):
                    # concatenate across datasets
                    da = concatenate(tuple(da for da in correlations[dia][reg][det][sea].values()), dim="dataset")
                    # multi-dataset mean
                    mean = da.mean("dataset")
                    # agreement
                    # sign of the median
                    sign = xarray.where(mean > 0, 1, xarray.where(mean < 0, -1, numpy__nan))
                    # does each map have the same sign as the median?
                    same_sign = xarray.where(numpy__sign(da) == sign, 1.0, 0.0)
                    # fraction of maps agreeing with the median sign
                    agreement = same_sign.where(da.notnull()).mean(dim="dataset")
                    # save
                    put_in_dict(to_plot, copy__deepcopy(mean.compute()),
                                "--".join([dia, reg, sea]), det, "s")
                    put_in_dict(to_plot, copy__deepcopy(agreement.compute()),
                                "--".join([dia, reg, sea]), det, "h")
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: maps
    group, panel = "group_01", "panel_01"
    print("maps", panel)
    if ' ':
        list_dia = sorted(list(to_plot.keys()), key=lambda s: s.lower())
        for ii, dia in enumerate(list_dia):
            list_det = sorted(list(to_plot[dia].keys()), key=lambda s: s.lower())
            for jj, det in enumerate(list_det):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = copy__deepcopy(dia)
                tuple_k = (str(len(list_dia)).zfill(2) + "dia", grp, pan)
                print(dia.ljust(10), det, tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                if check_dict_levels(fig_ticks, "correlation", panel):
                    for k1, k2 in fig_ticks["correlation"][panel].items():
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
                if ii == 0:
                    tmp = fig_titles[det] if det in list(fig_titles.keys()) else copy__deepcopy(det)
                    put_in_dict(plot_data, tmp, *tuple_k + ("title_col",))
                if jj == 0:
                    tmp = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
                    put_in_dict(plot_data, tmp, *tuple_k + ("title_row",))
                # -- maps
                da_h, da_l1, da_s = to_plot[dia][det]["h"], to_plot[dia][det]["s"], to_plot[dia][det]["s"]
                plot_type = "map"
                leg = "right" if det == list_det[-1] else None
                ct1 = "l1"
                dd_l1 = {
                    "colors": ["limegreen"] * len(dt["map_" + str(ct1) + "_tic"]),
                    "linestyles": ["-" if k >= 0 else "--" for k in dt["map_" + str(ct1) + "_tic"]],
                    "linewidths": [1 if k != 0 else 2 for k in dt["map_" + str(ct1) + "_tic"]],
                }
                density = 3
                kwargs_h = {"hatches": [density * "/"], "levels": [0.0, 0.8]}
                put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(da_h), *tuple_k + (str(plot_type) + "_h",))
                put_in_dict(plot_data, copy__deepcopy(da_l1), *tuple_k + (str(plot_type) + "_" + str(ct1),))
                put_in_dict(plot_data, kwargs_h, *tuple_k + ("kwargs_h",))
                put_in_dict(plot_data, copy__deepcopy(dd_l1), *tuple_k + ("kwargs_" + str(ct1),))
                put_in_dict(plot_data, copy__deepcopy(leg), *tuple_k + ("legend_position",))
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
e40_map_enso_influence_plot()
