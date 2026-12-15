# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: maps of mean state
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
from perspective.plots.panels import pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.xarray_base import numpy__array, cf_dim_to_dim, concatenate
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst", "taux", "t300", "tauy", "prc", "taum"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "HadISST"],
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
        "trop": {"Y": (-20, 20)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "prc": ["equa"],
        "sst": ["equa"],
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
        "frac": {"x": 0.5, "y": 0.5},
        "panel_01": {"x_delt": 2, "x_size": 18, "y_delt": 4, "y_size": 6},
    },
    # colors
    "fig_colors": {},
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "prc": {
            "panel_01": {
                "x_lim": [115, 295],
                "x_nam": "",
                "x_tic": [130, 180, 230, 280],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_tic": list(range(-30, 31, 15)),
                "map_c_cbar": "cmo.rain",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                "map_c_tic": [round(k / 10, 1) for k in range(0, 101, 25)],
                "map_l1_tic": [4, 8],
                "map_l2_tic": [4, 8],
                "region": None,
            },
        },
        "sst": {
            "panel_01": {
                "x_lim": [115, 295],
                "x_nam": "",
                "x_tic": [130, 180, 230, 280],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_tic": list(range(-30, 31, 15)),
                "map_c_cbar": "cmo.thermal",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                # "map_c_tic": [round(k / 10, 1) for k in range(200, 301, 25)],
                "map_c_tic": list(range(21, 30, 2)),
                "map_l1_tic": list(range(26, 30, 1)),
                "map_l2_tic": list(range(26, 30, 1)),
                "region": None,
            },
        },
        "t300": {
            "panel_01": {
                "x_lim": [115, 295],
                "x_nam": "",
                "x_tic": [130, 180, 230, 280],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_tic": list(range(-30, 31, 15)),
                "map_c_cbar": "cmo.thermal",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                "map_c_tic": [round(k / 10, 1) for k in range(140, 241, 25)],
                "map_l1_tic": list(range(16, 23, 2)),
                "map_l2_tic": list(range(16, 23, 2)),
                "region": None,
            },
        },
        "taum": {
            "panel_01": {
                "x_lim": [115, 295],
                "x_nam": "",
                "x_tic": [130, 180, 230, 280],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_tic": list(range(-30, 31, 15)),
                "map_c_cbar": "cmo.dense",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                "map_c_tic": list(range(0, 13, 3)),
                "map_l1_tic": list(range(4, 7, 1)),
                "map_l2_tic": list(range(4, 7, 1)),
                "region": None,
            },
        },
        "taux": {
            "panel_01": {
                "x_lim": [115, 295],
                "x_nam": "",
                "x_tic": [130, 180, 230, 280],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_tic": list(range(-30, 31, 15)),
                "map_c_cbar": "cmo.balance",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                "map_c_tic": list(range(-10, 11, 5)),
                "map_l1_tic": list(range(-5, 1, 2)),
                "map_l2_tic": list(range(-5, 1, 2)),
                "region": None,
            },
        },
        "tauy": {
            "panel_01": {
                "x_lim": [115, 295],
                "x_nam": "",
                "x_tic": [130, 180, 230, 280],
                "y_lim": [-30, 30],
                "y_nam": "",
                "y_tic": list(range(-30, 31, 15)),
                "map_c_cbar": "cmo.balance",
                "map_c_land": "dimgrey",
                "map_c_nam": "",
                "map_c_tic": list(range(-8, 9, 4)),
                "map_l1_tic": list(range(-3, 4, 2)),
                "map_l2_tic": list(range(-3, 4, 2)),
                "region": None,
            },
        },
    },
    # titles
    "fig_titles": {
        "prc": "PR (mm.day$^{-1}$)",
        "sst": "SST ($^\\circ$C)",
        "t300": "T300 ($^\\circ$C)",
        "taum": "Tau (10$^{-2}$ Pa)",
        "taux": "Taux (10$^{-2}$ Pa)",
        "tauy": "Tauy (10$^{-2}$ Pa)",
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
def e33_mean_state_maps_plot(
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
        data_region={"X": (20, 380), "Y": (-40, 40)})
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
    dict_processed = {}
    # wind modulus
    list_dat = sorted(list(set([dat for dia in list(values_netcdf.keys()) for dat in list(values_netcdf[dia].keys())
                                if dia in ["taux", "tauy"]])), key=lambda s: s.lower())
    for dat in list_dat:
        list_dia = [dia for dia in list(values_netcdf.keys()) if dat in list(values_netcdf[dia].keys())]
        if "taux" in list_dia and "tauy" in list_dia and "taum" not in list_dia:
            # array
            da1 = copy__deepcopy(values_netcdf["taux"][dat])
            da2 = copy__deepcopy(values_netcdf["tauy"][dat])
            # wind stress modulus
            da_o = (da1**2 + da2**2)**0.5
            # save
            put_in_dict(values_netcdf, copy__deepcopy(da_o), "taum", dat)
    # -- mean state
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # mean state
            da = da.mean(dim=dim_t)
            # save
            put_in_dict(dict_processed, copy__deepcopy(da), dia, dat)
    # -- dataset average
    print("concatenate")
    to_plot = {}
    for dia in sorted(list(dict_processed.keys()), key=lambda s: s.lower()):
        # concatenate datasets
        da = tuple(da for dat, da in dict_processed[dia].items())
        da = concatenate(da, "dataset").mean(dim="dataset").compute()
        # average
        # print("concatenate", dia.ljust(10), da.shape, da.dims)
        print("concatenate", dia.ljust(10), "{0:.2f}".format(round(float(da.min(skipna=True)), 2)).rjust(10),
              "{0:.2f}".format(round(float(da.max(skipna=True)), 2)).rjust(10))
        # save
        put_in_dict(to_plot, copy__deepcopy(da), dia)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: maps
    group, panel = "group_01", "panel_01"
    print("maps", panel)
    if ' ':
        list_dia = [k for k in data_diagnostics if k in list(to_plot.keys())]
        for ii, dia in enumerate(list_dia):
            pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + (ii % 2)).zfill(2)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + (ii // 2)).zfill(2)
            tuple_k = (str(len(list_dia)).zfill(2) + "dia", grp, pan)
            print(dia.ljust(4), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            if check_dict_levels(fig_ticks, dia, panel):
                for k1, k2 in fig_ticks[dia][panel].items():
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
            tmp = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
            put_in_dict(plot_data, tmp, *tuple_k + ("title_col",))
            # -- maps
            da_s, da_l1 = to_plot[dia], to_plot[dia]
            plot_type = "map"
            leg = "bottom"
            ct1 = "l1"
            dd_l1 = {
                "colors": ["k"] * len(dt["map_" + str(ct1) + "_tic"]),
                "linestyles": ["-" if k >= 0 else "--" for k in dt["map_" + str(ct1) + "_tic"]],
                "linewidths": [1 if k != 0 else 2 for k in dt["map_" + str(ct1) + "_tic"]],
            }
            put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
            put_in_dict(plot_data, copy__deepcopy(da_l1), *tuple_k + (str(plot_type) + "_" + str(ct1),))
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
e33_mean_state_maps_plot()
