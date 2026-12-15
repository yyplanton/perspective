# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Hovmoellers sst vs. rsst (tentative definition of WPEE)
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

# pandas
import pandas

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import get_time_plot
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.xarray_base import cf_dim_to_dim, mean_weighted, concatenate
from perspective.wrapper.xarray_tools import numpy__array, internanual_anomalies
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst", "taux", "prc"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "olr": ["NOAA-OLRv03r00"],
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["GODAS", "ORAS5"],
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
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "olr": ["equa"],
        "prc": ["equa"],
        "sst": ["equa"],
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
        "panel_01": {"x_delt": 7, "x_size": 15, "y_delt": 2, "y_size": 30},
    },
    # colors
    "fig_colors": {},
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "prc--equa": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "mm.day$^{-1}$",
                "hov_c_tic": list(range(-10, 11, 5)),  # [round(k / 10, 1) for k in range(-30, 31, 15)],
                "hov_l1_tic": [0.0, 0.5],  # [round(k / 10, 1) for k in range(-25, 26, 5)],
                "hov_l2_tic": [28.0, 29.0],  # [round(k / 10, 1) for k in range(-25, 26, 5)],
            },
        },
        "sst--equa": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "$^\\circ$C",
                "hov_c_tic": list(range(-4, 5, 2)),  # [round(k / 10, 1) for k in range(-30, 31, 15)],
                "hov_l1_tic": [0.0, 0.5],  # [round(k / 10, 1) for k in range(-25, 26, 5)],
                "hov_l2_tic": [28.0, 29.0],  # [round(k / 10, 1) for k in range(-25, 26, 5)],
            },
        },
        "taux--equa": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "10$^{-3}$ Pa",
                "hov_c_tic": list(range(-50, 51, 25)),
                "hov_l1_tic": [0.0, 0.5],  # [round(k / 10, 1) for k in range(-25, 26, 5)],
                "hov_l2_tic": [28.0, 29.0],  # [round(k / 10, 1) for k in range(-25, 26, 5)],
            },
        },
        "longitude": {
            "panel_01": {
                "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                        for k in list(range(130, 291, 50))],
                "lim": [130, 285],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(130, 291, 50)),
            },
        },
        "year": {
            "panel_01": {
                "lab": [str(k) for k in range(1980, 2026, 5)],
                "lim": [1980, 2027],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(1980, 2026, 5)),
            },
        },
    },
    # titles
    "fig_titles": {
        "prc--equa--ano": "PRA",
        "prc--equa--rel": "rPR",
        "prc--equa--val": "PR",
        "sst--equa--ano": "SSTA",
        "sst--equa--rel": "rSST",
        "sst--equa--val": "SST",
        "taux--equa--ano": "TauxA",
        "taux--equa--rel": "rTaux",
        "taux--equa--val": "Taux",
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
def e27_hovmoeller_sst_vs_rsst_3m_plot(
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
    # -- mean state
    dict_val = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # compute mean over 3-month sliding window
            da = da.rolling(dim={dim_t: 3}, center=True).mean()
            time = get_time_plot(da[dim_t].to_index())
            da = da.assign_coords({dim_t: numpy__array(time)})
            dims = list(set(list(da.coords)) - set(list(da.dims)))
            if len(dims) > 0:
                da = da.drop_vars(dims)
            put_in_dict(dict_val, copy__deepcopy(da), dia, "val", dat)
    # -- compute rSST
    for dia in list(values_netcdf.keys()):
        if dia != "sst":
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
            da = copy__deepcopy(da) - da_tr
            # compute mean over 3-month sliding window
            da = da.rolling(dim={dim_t: 3}, center=True).mean()
            time = get_time_plot(da[dim_t].to_index())
            da = da.assign_coords({dim_t: numpy__array(time)})
            dims = list(set(list(da.coords)) - set(list(da.dims)))
            if len(dims) > 0:
                da = da.drop_vars(dims)
            put_in_dict(dict_val, copy__deepcopy(da), dia, "rel", dat)
    # -- interannual anomalies
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # anomalies
            da = internanual_anomalies(da)
            # compute mean over 3-month sliding window
            da = da.rolling(dim={dim_t: 3}, center=True).mean()
            time = get_time_plot(da[dim_t].to_index())
            da = da.assign_coords({dim_t: numpy__array(time)})
            dims = list(set(list(da.coords)) - set(list(da.dims)))
            if len(dims) > 0:
                da = da.drop_vars(dims)
            put_in_dict(dict_val, copy__deepcopy(da), dia, "ano", dat)
    # -- region average
    dict_val_reg = {}
    for dia in list(dict_val.keys()):
        for typ in list(dict_val[dia].keys()):
            for dat in list(dict_val[dia][typ].keys()):
                # array
                da = copy__deepcopy(dict_val[dia][typ][dat])
                # dimensions
                dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                for reg in proc_region[dia.split("--")[0]]:
                    l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                    da_o = None
                    for re2 in l2:
                        # select region
                        kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                              if k1 in list(proc_region_definition[re2].keys())}
                        da_t = da.sel(indexers=kw)
                        # horizontal average
                        da_t = mean_weighted(da_t, dim="Y", skipna=True)
                        # compute region diff
                        da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                    # save
                    put_in_dict(dict_val_reg, copy__deepcopy(da_o), "--".join([dia, reg]), typ, dat)
    # -- datasets average
    to_plot = {}
    print("datasets average")
    for dia in list(dict_val_reg.keys()):
        for typ in list(dict_val_reg[dia].keys()):
            # concatenate datasets
            da_o = concatenate(tuple(da for da in dict_val_reg[dia][typ].values()), "dataset")
            # average
            da_o = da_o.mean(dim="dataset", skipna=True).compute()
            print("concatenate", dia.rjust(5), typ, da_o.shape, da_o.dims)
            print(dia.rjust(17), typ, "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
            # save
            put_in_dict(to_plot, copy__deepcopy(da_o), dia, typ)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: hovmoellers
    group, panel = "group_01", "panel_01"
    print("hovmoellers", panel)
    list_dia = list(to_plot.keys())
    for jj, dia in enumerate(list_dia):
        pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
        grp = copy__deepcopy(group)
        tuple_k = ("anom", grp, pan)
        print(dia.ljust(5), tuple_k)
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
        val = str(fig_titles["--".join([dia, "ano"])]) + " (shading)"
        put_in_dict(plot_data, val, *tuple_k + ("title_col",))
        if jj == 0:
            val = str(fig_titles["sst--equa--rel"]) + " & " + str(fig_titles["sst--equa--val"]) + " (contour)"
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
        # -- hovmoeller
        # shading
        da_s = to_plot[dia]["ano"]
        print(dia, "ano", da_s.shape, da_s.dims)
        leg = "right"
        plot_type = "hov"
        put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
        put_in_dict(plot_data, copy__deepcopy(leg), *tuple_k + ("legend_position",))
        # contours
        da_l1 = to_plot["sst--equa"]["rel"]
        print("sst--equa", "rel", da_l1.shape, da_l1.dims)
        if da_l1 is not None:
            ctype = "l1"
            dd_l1 = {
                "colors": ["k"] * len(dt["hov_" + str(ctype) + "_tic"]),
                "linestyles": ["-" if k >= 0 else "--" for k in dt["hov_" + str(ctype) + "_tic"]],
                "linewidths": [1 if k != 0 else 2 for k in dt["hov_" + str(ctype) + "_tic"]],
            }
            put_in_dict(plot_data, copy__deepcopy(da_l1), *tuple_k + (str(plot_type) + "_" + str(ctype),))
            put_in_dict(plot_data, copy__deepcopy(dd_l1), *tuple_k + ("kwargs_" + str(ctype),))
        da_l2 = to_plot["sst--equa"]["val"]
        print("sst--equa", "val", da_l2.shape, da_l2.dims)
        if da_l2 is not None:
            ctype = "l2"
            dd_l2 = {
                "colors": ["limegreen" if k == 28 else "purple" for k in dt["hov_" + str(ctype) + "_tic"]],
                "linestyles": ["--" if k == 28 else ("-" if k >= 0 else "--")
                               for k in dt["hov_" + str(ctype) + "_tic"]],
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
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dia)))
        # plot
        fig_basic(plot_data[dia], list_names, 1, figure_axes[dia], fig_format, figure_name_and_path,
                  figure_panel_size[dia], fig_title_bool=False, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e27_hovmoeller_sst_vs_rsst_3m_plot()
