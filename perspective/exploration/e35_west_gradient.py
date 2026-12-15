# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: local Eastward gradient
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from math import atan as math__atan
from math import pi as math__pi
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
from perspective.wrapper.statistics import numpy__array
from perspective.wrapper.xarray_base import cf_dim_to_dim, concatenate, mean_weighted, polyval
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
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "sst": ["COBE2", "HadISST"],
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
        "equa": {"X": (120, 285), "Y": (-5, 5)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "n3&4": {"X": (160, 270), "Y": (-5, 5)},
        "n4&3": {"X": (160, 240), "Y": (-5, 5)},
        "peqe": {"X": (180, 280), "Y": (-5, 5)},
        # "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "pequ": {"X": (150, 250), "Y": (-5, 5)},
        "peqw": {"X": (120, 180), "Y": (-5, 5)},
        "trop": {"Y": (-20, 20)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "rsst": ["n40e", "equa"],
        "sst": ["n40e", "pequ", "equa"],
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
        "panel_01": {"x_delt": 10, "x_size": 32, "y_delt": 4, "y_size": 16},
    },
    # colors
    "fig_colors": {
        "first": "b",
        "last": "r",
        "mea": "k",
        "slo": "k",
        "sha": "k",
        "tre": "k",
        "rsst": "r",
        "sst": "r",
    },
    # line styles
    "fig_linestyles": {
        "first": "-",
        "last": "-",
        "mea": "-",
        "sha": "-",
        "slo": "--",
        "tre": "--",
        "rsst": "-",
        "sst": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        10: {
            "rsst--equa": {
                "panel_01": {
                    "lim": [-3, 3],
                    "nam": "$^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
                },
            },
            "rsst--n40e": {
                "panel_01": {
                    "lim": [-5.55, -3.95],
                    "nam": "(10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$)",
                    "tic": [round(k / 100, 2) for k in range(-555, -394, 40)],
                },
            },
            "sst--equa": {
                "panel_01": {
                    "lim": [24.5, 30.5],
                    "nam": "$^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                },
            },
            "sst--n40e": {
                "panel_01": {
                    "lim": [-5.55, -3.95],
                    "nam": "(10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$)",
                    "tic": [round(k / 100, 2) for k in range(-555, -394, 40)],
                },
            },
            "longitude": {
                "panel_01": {
                    "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                            for k in list(range(140, 276, 40))],
                    "lim": [120, 275],
                    "nam": "Longitude",
                    "nbr_minor": 3,
                    "tic": list(range(140, 276, 40)),
                },
            },
            "year": {
                "panel_01": {
                    "lab": [str(k) for k in range(1980, 2027, 10)],
                    "lim": [1984, 2021],
                    "nam": "Year",
                    "nbr_minor": 9,
                    "tic": list(range(1980, 2027, 10)),
                },
            },
        },
        15: {
            "rsst--equa": {
                "panel_01": {
                    "lim": [-2.6, 2.6],
                    "nam": "SST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-26, 27, 14)],
                },
            },
            "rsst--n40e": {
                "panel_01": {
                    "lim": [-5.45, -4.05],
                    "nam": "(10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$)",
                    "tic": [round(k / 100, 2) for k in range(-545, -404, 35)],
                },
            },
            "sst--equa": {
                "panel_01": {
                    "lim": [24.5, 30.5],
                    "nam": "SST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                },
            },
            "sst--n34e": {
                "panel_01": {
                    "lim": [-5.70, -4.90],
                    "nam": "(10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$)",
                    "tic": [round(k / 100, 2) for k in range(-570, -489, 20)],
                },
            },
            "sst--n40e": {
                "panel_01": {
                    "lim": [-5.60, -4.00],
                    "nam": "(10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$)",
                    "tic": [round(k / 100, 2) for k in range(-560, -399, 40)],
                },
            },
            "sst--pequ": {
                "panel_01": {
                    "lim": [-5.20, -4.40],
                    "nam": "(10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$)",
                    "tic": [round(k / 100, 2) for k in range(-520, -439, 20)],
                },
            },
            "longitude": {
                "panel_01": {
                    "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                            for k in list(range(140, 276, 40))],
                    "lim": [120, 275],
                    "nam": "",
                    "nbr_minor": 3,
                    "tic": list(range(140, 276, 40)),
                },
            },
            "year": {
                "panel_01": {
                    "lab": [str(k) for k in range(1980, 2027, 10)],
                    "lim": [1986, 2019],
                    "nam": "",
                    "nbr_minor": 9,
                    "tic": list(range(1980, 2027, 10)),
                },
            },
        },
    },
    # titles
    "fig_titles": {
        # epochs
        "first": "first epoch",
        "last": "last epoch",
        # line types
        "mea": "obs. mean",
        "sha": "obs. range",
        "slo": "N4 SST local slope",
        "tre": "trend",
        # variables
        "sst--equa": "Equatorial SST",
        "sst--n34e": "N3.4 SST local slope",
        "sst--n40e": "N4 SST local slope",
        "sst--pequ": "[150$^\\circ$E-110$^\\circ$W] SST local slope",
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
def e35_west_gradient_plot(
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
        data_region={"X": (20, 380), "Y": (-30, 30)})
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
    nbr_y = 15
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # -- rolling mean
            # compute anomalies relative to N-year sliding window
            dy = nbr_y // 2
            list_year = list(range(y1 + dy, y2 + 1 - dy + (dy + 1) % 2))
            for yea in list_year:
                yea_b, yea_e = yea - dy, yea + dy - (1 if dy % 2 == 0 else 0)
                da_o = da.sel(indexers={dim_t: slice(str(yea_b) + "-01-01", str(yea_e) + "-12-31")})
                # save
                put_in_dict(dict_processed, da_o.mean(dim=dim_t), dia, dat, yea)
            # if dia == "sst":
            #     # relative value
            #     kw = {k2: slice(*proc_region_definition["trop"][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
            #           if k1 in list(proc_region_definition["trop"].keys())}
            #     da = copy__deepcopy(da) - mean_weighted(da.sel(indexers=kw), dim=("X", "Y"), skipna=True)
            #     # -- rolling mean
            #     # compute anomalies relative to N-year sliding window
            #     dy = nbr_y // 2
            #     list_year = list(range(y1 + dy, y2 + 1 - dy + (dy + 1) % 2))
            #     for yea in list_year:
            #         yea_b, yea_e = yea - dy, yea + dy - (1 if dy % 2 == 0 else 0)
            #         da_o = da.sel(indexers={dim_t: slice(str(yea_b) + "-01-01", str(yea_e) + "-12-31")})
            #         # save
            #         put_in_dict(dict_processed, da_o.mean(dim=dim_t), "r" + str(dia), dat, yea)
    # -- region average
    dict_processed_reg = {}
    for dia in list(dict_processed.keys()):
        for dat in list(dict_processed[dia].keys()):
            for yea in list(dict_processed[dia][dat].keys()):
                # array
                da = copy__deepcopy(dict_processed[dia][dat][yea])
                # dimensions
                dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                for reg in proc_region[dia]:
                    l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                    da_o = None
                    for re2 in l2:
                        # select region
                        kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                              if k1 in list(proc_region_definition[re2].keys())}
                        da_t = da.sel(indexers=kw)
                        # meridional average
                        da_t = mean_weighted(da_t, dim="Y", skipna=True)
                        # compute region diff
                        da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                    # save
                    lk = ("--".join([dia, reg]), dat, yea)
                    put_in_dict(dict_processed_reg, copy__deepcopy(da_o).compute(), *lk)
    # -- compute zonal gradient in each region
    gradient = {}
    for dia in list(dict_processed_reg.keys()):
        if dia.split("--")[-1] == "equa":
            continue
        for dat in list(dict_processed_reg[dia].keys()):
            for yea in list(dict_processed_reg[dia][dat].keys()):
                # array
                da = copy__deepcopy(dict_processed_reg[dia][dat][yea])
                # dimensions
                dim_x = cf_dim_to_dim(da, "X")
                # gradient degree C per degree lon
                coeff = da.polyfit(dim_x, 1)["polyfit_coefficients"]
                # save
                put_in_dict(gradient, copy__deepcopy(coeff), dia, dat, yea)
    # concatenate
    print("mean state")
    mean_to_plot = {}
    for dia in list(dict_processed_reg.keys()):
        if dia.split("--")[-1] != "equa":
            continue
        # concatenate datasets
        da_o = ()
        for dat in list(dict_processed_reg[dia].keys()):
            # concatenate epochs
            list_years = sorted(list(dict_processed_reg[dia][dat].keys()))
            da = concatenate(tuple(dict_processed_reg[dia][dat][yea] for yea in list_years),"year", join="exact")
            # assign year coordinates
            da = da.assign_coords({"year": numpy__array(list_years)})
            da_o += (da,)
        da_o = concatenate(da_o, "dataset", join="exact").compute()
        # average
        # print("concatenate", dia.rjust(28), da_o.shape, da_o.dims)
        print(dia.rjust(44), "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
              "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
        # print("mean".rjust(44), "{0:.2f}".format(round(float(da_o.mean(skipna=True)), 2)).rjust(10))
        # save
        put_in_dict(mean_to_plot, copy__deepcopy(da_o), dia)
    print("gradient")
    grad_to_plot = {}
    for dia in list(gradient.keys()):
        # concatenate datasets
        da_o = ()
        for dat in list(gradient[dia].keys()):
            # concatenate epochs
            list_years = sorted(list(gradient[dia][dat].keys()))
            da = concatenate(tuple(gradient[dia][dat][yea] for yea in list_years),"year", join="exact")
            # assign year coordinates
            da = da.assign_coords({"year": numpy__array(list_years)})
            # mean zonal gradient
            dim_x = cf_dim_to_dim(da, "X")
            # da_o += (da.mean(dim=dim_x, skipna=True) * 100,)
            da_o += (da.sel(indexers={"degree": 1}) * 100,)
        da_o = concatenate(da_o, "dataset", join="exact").compute()
        # average
        # print("concatenate", dia.rjust(28), da_o.shape, da_o.dims)
        print(dia.rjust(44), "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
              "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
        # print("mean".rjust(44), "{0:.2f}".format(round(float(da_o.mean(skipna=True)), 2)).rjust(10))
        # save
        put_in_dict(grad_to_plot, copy__deepcopy(da_o), dia)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: mean state
    group, panel = "mean_01", "panel_01"
    print("mean state", group, panel)
    list_dia1 = sorted(list(set([k.split("--")[0] for k in list(mean_to_plot.keys())])), key=lambda s: s.lower())
    for dia1 in list_dia1:
        list_dia2 = [k for k in list(mean_to_plot.keys()) if k.split("--")[0] == dia1]
        for ii, dia2 in enumerate(list_dia2):
            pan = copy__deepcopy(panel)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
            tuple_k = (dia1, grp, pan)
            print(dia2.ljust(10), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["longitude", dia2]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, nbr_y, dd, panel):
                    for k1, k2 in fig_ticks[nbr_y][dd][panel].items():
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
            val = fig_titles[dia2] if dia2 in list(fig_titles.keys()) else copy__deepcopy(dia2)
            val += " mean state"
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            years = mean_to_plot[dia2]["year"].values
            leg_co, leg_ls = [], []
            for nn, yy in zip(["first", "last"], [years[0], years[-1]]):
                # mean state
                da = copy__deepcopy(mean_to_plot[dia2]).sel(indexers={"year": yy})
                lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                ls += [fig_linestyles["mea"] if "mea" in list(fig_linestyles.keys()) else ":"]
                lw += [2]
                lx += [da["lon"].values]
                ly += [da.mean(dim="dataset", skipna=True).values]
                lz += [4]
                leg_co += [nn]
                leg_ls += ["mea"]
                # local slope
                reg = proc_region[dia1][0]
                dim_x = cf_dim_to_dim(da, "X")
                da = da.sel(indexers={dim_x: slice(*proc_region_definition[reg]["X"])})
                coeff = da.polyfit(dim_x, 1)["polyfit_coefficients"]
                lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                ls += [fig_linestyles["slo"] if "slo" in list(fig_linestyles.keys()) else ":"]
                lw += [2]
                lx += [da[dim_x].values]
                ly += [polyval(da[dim_x], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
                lz += [4]
                leg_co += [nn]
                leg_ls += ["slo"]
            leg_co = sorted(list(set(leg_co)), key=lambda s: s.lower())
            leg_ls = sorted(list(set(leg_ls)), key=lambda s: s.lower())
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for kk, tt in enumerate(leg_ls):
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[tt] if tt in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly += [[y1 + (kk * 8 + 5) * dy] * 2]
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
            leg_sh = []
            for nn, yy in zip(["first", "last"], [years[0], years[-1]]):
                da = copy__deepcopy(mean_to_plot[dia2]).sel(indexers={"year": yy})
                la += [0.3]
                lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                lx += [da["lon"].values]
                ly1 += [da.min(dim="dataset", skipna=True).values]
                ly2 += [da.max(dim="dataset", skipna=True).values]
                lz += [2]
                leg_sh += ["sha"]
            leg_sh = sorted(list(set(leg_sh)), key=lambda s: s.lower())
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for kk, tt in enumerate(leg_sh):
                    la += [0.3]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else ":"]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly1 += [[y1 + ((len(leg_ls) + kk) * 8 + 5 + 3) * dy] * 2]
                    ly2 += [[y1 + ((len(leg_ls) + kk) * 8 + 5 - 3) * dy] * 2]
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
            lc, lf, lh, lr, lt, lv, lx, ly = [], [], [], [], [], [], [], []
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for kk, tt in enumerate(leg_ls + leg_sh + leg_co):
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lr += [0]
                    lt += [fig_titles[tt] if tt in list(fig_titles.keys()) else copy__deepcopy(tt)]
                    lv += ["center"]
                    lx += [x1 + 17 * dx]
                    ly += [y1 + (kk * 8 + 5) * dy]
                # local gradient
                for nn, yy in zip(["first", "last"], [years[0], years[-1]]):
                    # mean state
                    da = copy__deepcopy(mean_to_plot[dia2]).sel(indexers={"year": yy})
                    reg = proc_region[dia1][0]
                    lo1, lo2 = proc_region_definition[reg]["X"]
                    dim_x = cf_dim_to_dim(da, "X")
                    da = da.sel(indexers={dim_x: slice(*(lo1, lo2))})
                    coeff = da.polyfit(dim_x, 1)["polyfit_coefficients"]
                    c0 = float(coeff.sel(indexers={"degree": 0}).mean().values)
                    c1 = float(coeff.sel(indexers={"degree": 1}).mean().values)
                    lc += [fig_colors[nn] if nn in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    # lh += ["right" if nn == "first" else "left"]
                    # lr += [0]
                    # lt += ["{0:.3f}".format(round(c1, 3)) + "\n$^\\circ$C.$^\\circ$E$^{-1}$",]
                    # lv += ["top" if nn == "first" else "bottom"]
                    # lx += [(lo1 + lo2) / 2 + (-2 if nn == "first" else 2) * dx]
                    # ly += [c0 + c1 * (lo2 + lo1) / 2 + (-2 if nn == "first" else 2) * dy]
                    lh += ["center"]
                    lr += [-29 if nn == "first" else -34]
                    lt += ["{0:.1f}".format(round(c1 * 100, 1)) + " 10$^{-2}$ $^\\circ$C.$^\\circ$E$^{-1}$"]
                    lv += ["center"]
                    lx += [(lo1 + lo2) / 2 + (0 if nn == "first" else 1) * 10 * dx]
                    ly += [c0 + c1 * (lo1 + lo2) / 2 + (-9 if nn == "first" else 2) * 1 * dy]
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
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    list_dia1 = sorted(list(set([k.split("--")[0] for k in list(grad_to_plot.keys())])), key=lambda s: s.lower())
    for dia1 in list_dia1:
        list_dia2 = [k for k in list(grad_to_plot.keys()) if k.split("--")[0] == dia1]
        for ii, dia2 in enumerate(list_dia2):
            pan = copy__deepcopy(panel)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
            tuple_k = (dia1, grp, pan)
            print(dia2.ljust(10), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["year", dia2]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, nbr_y, dd, panel):
                    dict_t = fig_ticks[nbr_y][dd][panel]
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
            val = fig_titles[dia2] if dia2 in list(fig_titles.keys()) else copy__deepcopy(dia2)
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            da = copy__deepcopy(grad_to_plot[dia2])
            coeff = da.polyfit("year", 1)["polyfit_coefficients"]
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            # mean gradient
            lc += [fig_colors[dia1] if dia1 in list(fig_colors.keys()) else "cyan"]
            ls += [fig_linestyles["mea"] if "mea" in list(fig_linestyles.keys()) else ":"]
            lw += [2]
            lx += [da["year"].values]
            ly += [da.mean(dim="dataset", skipna=True).values]
            lz += [2]
            # trend
            lc += [fig_colors[dia1]]
            ls += [fig_linestyles["tre"]]
            lw += [2]
            lx += [da["year"].values]
            ly += [polyval(da["year"], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
            lz += [4]
            legend = ["mea", "tre"]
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
                for kk, tt in enumerate(legend):
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[tt] if tt in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly += [[y1 + (kk * 8 + 5) * dy] * 2]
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
            legend += ["sha"]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for kk, tt in enumerate(legend):
                    if "sha" in tt:
                        la += [0.3]
                        lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                        lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                        ly1 += [[y1 + (kk * 8 + 5 + 3) * dy] * 2]
                        ly2 += [[y1 + (kk * 8 + 5 - 3) * dy] * 2]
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
                for kk, tt in enumerate(legend):
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lt += [fig_titles[tt] if tt in list(fig_titles.keys()) else copy__deepcopy(tt)]
                    lv += ["center"]
                    lx += [x1 + 17 * dx]
                    ly += [y1 + (kk * 8 + 5) * dy]
                # trend
                coeff = coeff.sel(indexers={"degree": 1}).values * 100
                lc += [fig_colors["tre"]] * 10
                lf += [15] * 10
                lh += ["left", "right", "right", "right", "right"] * 2
                t1, t2, t3 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
                mm = abs(float(da.mean(skipna=True)))
                lt += ["trend = ",
                       "{0:.1f}".format(round(t1, 1)) + " (",
                       "{0:.1f}".format(round(t2, 1)) + " to",
                       "{0:.1f}".format(round(t3, 1)) + ")",
                       "century$^{-1}$",
                       "trend = ", str(int(round(t1 * 100 / mm, 0))) + " (", str(int(round(t2 * 100 / mm, 0))) + " to",
                       str(int(round(t3 * 100 / mm, 0))) + ")", "%.century$^{-1}$"]
                lv += ["center"] * 10
                lx += [x2 - 132 * dx, x2 - 86 * dx, x2 - 63 * dx, x2 - 45 * dx, x2 - 2 * dx] * 2
                ly += [y2 - 6 * dy] * 5 + [y2 - 14 * dy] * 5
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
            figure_directory, figure_name + "_".join(("", kk, str(nbr_y).zfill(2))))
        # plot
        fig_basic(plot_data[kk], list_names, 1, figure_axes[kk], fig_format, figure_name_and_path,
                  figure_panel_size[kk], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e35_west_gradient_plot()
