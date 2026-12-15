# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#     - SST mean state along the equator 1980-01 - 2002-12 and 2003-11 - 2026-10 (with uncertainties)
#     - Time series western Pacific and Eastern Pacific
#     - Pr and wind feedbacks
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from os.path import dirname as os__path__dirname
from os.path import join as os__path__join
from string import ascii_lowercase as string__ascii_lowercase
import sys
from typing import Literal

import pymannkendall as mk

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, print_fail, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import get_time_plot
from perspective.wrapper.processors import inspect__stack, reader_netcdf
from perspective.wrapper.statistics import numpy__array, linear_regression_slope, student_confidence_interval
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
    "data_diagnostics": ["sst", "prc", "taux"],
    # "data_diagnostics": ["sst"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "ERSSTv6", "GODAS", "ORAS5"],
        # "sst": ["COBE2"],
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
        "equa": {"X": (120, 285), "Y": (-5, 5)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "peqe": {"X": (180, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 180), "Y": (-5, 5)},
        "trop": {"Y": (-20, 20)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "prc": ["n40e"],
        "sst": ["equa", "peqe", "peqw", "n30e"],
        "taux": ["n40e"],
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
        "panel_01": {"x_delt": 10, "x_size": 32, "y_delt": 3, "y_size": 16},
    },
    # colors
    "fig_colors": {
        "a": "mediumblue",
        "b": "r",
        "e": "mediumblue",
        "w": "r",
        "sst--n30e___prc--n40e": "mediumblue",
        "sst--n30e___taux--n40e": "r",
        "sst--n34e___prc--n40e": "",
        "sst--n34e___taux--n40e": "r",
    },
    # line styles
    "fig_linestyles": {
        "a": "-",
        "b": "-",
        "e": "-",
        "w": "-",
        "sst--n30e___prc--n40e": "-",
        "sst--n30e___taux--n40e": "-",
        "sst--n34e___prc--n40e": "-",
        "sst--n34e___taux--n40e": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        15: {
            "sst--equaa--ave": {
                "panel_01": {
                    # "lim": [24.5, 30.5],
                    # "nam": "SST $^\\circ$C",
                    # "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                    "lim": [-2.8, 2.8],
                    "nam": "rSST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-28, 29, 14)],
                },
            },
            "sst--equab--ave": {
                "panel_01": {
                    # "lim": [24.5, 30.5],
                    # "nam": "SST $^\\circ$C",
                    # "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                    "lim": [-2.8, 2.8],
                    "nam": "rSST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-28, 29, 14)],
                },
            },
            "sst--peqe--tse": {
                "panel_01": {
                    # "lim": [24.5, 30.5],
                    # "nam": "SST $^\\circ$C",
                    # "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                    "lim": [-2.6, 2.6],
                    "nam": "rSST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-26, 27, 13)],
                },
            },
            "sst--peqw--tse": {
                "panel_01": {
                    # "lim": [24.5, 30.5],
                    # "nam": "SST $^\\circ$C",
                    # "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                    "lim": [-2.6, 2.6],
                    "nam": "rSST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-26, 27, 13)],
                },
            },
            "sst--n30e___prc--n40e--ano": {
                "panel_01": {
                    "lim": [1.6, 2.8],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(16, 29, 3)],
                },
            },
            "sst--n30e___prc--n40e--det": {
                "panel_01": {
                    "lim": [1.6, 2.8],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(16, 29, 3)],
                },
            },
            "sst--n30e___taux--n40e--ano": {
                "panel_01": {
                    "lim": [8.2, 15.0],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(82, 151, 17)],
                },
            },
            "sst--n30e___taux--n40e--det": {
                "panel_01": {
                    "lim": [8.2, 15.0],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(82, 151, 17)],
                },
            },
            "sst--n34e___prc--n40e--ano": {
                "panel_01": {
                    "lim": [1.8, 3.0],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(18, 31, 3)],
                },
            },
            "sst--n34e___prc--n40e--det": {
                "panel_01": {
                    "lim": [1.8, 3.0],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(18, 31, 3)],
                },
            },
            "sst--n34e___taux--n40e--ano": {
                "panel_01": {
                    "lim": [9.5, 15.5],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(95, 156, 15)],
                },
            },
            "sst--n34e___taux--n40e--det": {
                "panel_01": {
                    "lim": [9.5, 15.5],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(95, 156, 15)],
                },
            },
            "longitude": {
                "panel_01": {
                    "lab": [str(k) + "$^\\circ$E" if k < 180 else
                            (str(360 - k) + "$^\\circ$W" if k > 180 else str(k) + "$^\\circ$")
                            for k in list(range(140, 276, 40))],
                    "lim": [120, 275],
                    "nam": "",
                    "nbr_minor": 3,
                    "tic": list(range(140, 276, 40)),
                },
            },
            "year": {
                "panel_01": {
                    "lab": [str(k) for k in range(1980, 2028, 10)],
                    "lim": [1980, 2027],
                    "nam": "",
                    "nbr_minor": 4,
                    "tic": list(range(1980, 2028, 10)),
                },
            },
        },
        20: {
            "sst--equaa--ave": {
                "panel_01": {
                    # "lim": [24.5, 30.5],
                    # "nam": "SST $^\\circ$C",
                    # "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                    "lim": [-2.8, 2.8],
                    "nam": "rSST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-28, 29, 14)],
                },
            },
            "sst--peqe--tse": {
                "panel_01": {
                    # "lim": [24.5, 30.5],
                    # "nam": "SST $^\\circ$C",
                    # "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
                    "lim": [-2.8, 2.8],
                    "nam": "rSST $^\\circ$C",
                    "tic": [round(k / 10, 1) for k in range(-28, 29, 14)],
                },
            },
            "sst--n30e___prc--n40e--ano": {
                "panel_01": {
                    "lim": [1.6, 2.8],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(16, 29, 3)],
                },
            },
            "sst--n30e___prc--n40e--det": {
                "panel_01": {
                    "lim": [1.6, 2.8],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(16, 29, 3)],
                },
            },
            "sst--n30e___taux--n40e--ano": {
                "panel_01": {
                    "lim": [9.0, 13.8],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(90, 139, 12)],
                },
            },
            "sst--n30e___taux--n40e--det": {
                "panel_01": {
                    "lim": [9.0, 13.8],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(90, 139, 12)],
                },
            },
            "sst--n34e___prc--n40e--ano": {
                "panel_01": {
                    "lim": [1.8, 3.0],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(18, 31, 3)],
                },
            },
            "sst--n34e___prc--n40e--det": {
                "panel_01": {
                    "lim": [1.8, 3.0],
                    "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(18, 31, 3)],
                },
            },
            "sst--n34e___taux--n40e--ano": {
                "panel_01": {
                    "lim": [10.6, 15.0],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(106, 151, 11)],
                },
            },
            "sst--n34e___taux--n40e--det": {
                "panel_01": {
                    "lim": [10.6, 15.0],
                    "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                    "tic": [round(k / 10, 1) for k in range(106, 151, 11)],
                },
            },
            "longitude": {
                "panel_01": {
                    "lab": [str(k) + "$^\\circ$E" if k < 180 else
                            (str(360 - k) + "$^\\circ$W" if k > 180 else str(k) + "$^\\circ$")
                            for k in list(range(140, 276, 40))],
                    "lim": [120, 275],
                    "nam": "",
                    "nbr_minor": 3,
                    "tic": list(range(140, 276, 40)),
                },
            },
            "year": {
                "panel_01": {
                    "lab": [str(k) for k in range(1980, 2028, 10)],
                    "lim": [1980, 2027],
                    "nam": "",
                    "nbr_minor": 4,
                    "tic": list(range(1980, 2028, 10)),
                },
            },
        },
    },
    # titles
    "fig_titles": {
        # plot
        "ave": "Eq. Pacific mean state",
        "fbk": "atmospheric feedback",
        "tse": "Eq. Pacific time series",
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
def e37_mean_state_and_trends_plot(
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
    # -- mean
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # relative SST
            # if dia == "sst":
            #     reg = "trop"
            #     kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
            #           if k1 in list(proc_region_definition[reg].keys())}
            #     da = copy__deepcopy(da) - mean_weighted(da.sel(indexers=kw), dim=("X", "Y"), skipna=True)
            # mean state
            put_in_dict(dict_processed, copy__deepcopy(da.compute()), "val", dia, dat, y1)
    # -- interannual anomalies
    nbr_y = 20
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # compute anomalies relative to N-year sliding window
            dy = nbr_y // 2
            list_year = list(range(y1 + dy, y2 + 1 - dy + (dy + 1) % 2))
            da = internanual_anomalies(da, year_b=1991, year_e=2020)
            for yea in list_year:
                yea_b, yea_e = yea - dy, yea + dy - (1 if dy % 2 == 0 else 0)
                da_o = da.sel(indexers={dim_t: slice(str(yea_b) + "-01-01", str(yea_e) + "-12-31")})
                # anomalies
                # da_o = internanual_anomalies(da_o)
                put_in_dict(dict_processed, copy__deepcopy(da_o.compute()), "ano", dia, dat, yea)
                # detrend
                da_o = detrend(da_o, dim=dim_t)
                put_in_dict(dict_processed, copy__deepcopy(da_o.compute()), "det", dia, dat, yea)
    # -- region average
    dict_processed_reg = {}
    for typ in list(dict_processed.keys()):
        for dia in list(dict_processed[typ].keys()):
            for dat in list(dict_processed[typ][dia].keys()):
                for yea in list(dict_processed[typ][dia][dat].keys()):
                    # array
                    da = copy__deepcopy(dict_processed[typ][dia][dat][yea])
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
                            # meridional average
                            dims = "Y" if re2 == "equa" else ("X", "Y")
                            da_t = mean_weighted(da_t, dim=dims, skipna=True)
                            # compute region diff
                            da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                        # save
                        lk = (typ, "--".join([dia, reg]), dat, yea)
                        put_in_dict(dict_processed_reg, copy__deepcopy(da_o.compute()), *lk)
    # -- mean state change
    to_plot = {}
    print("mean state change")
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia != "sst--equa":
                continue
            # concatenate across datasets
            da = ()
            for dat in list(dict_processed_reg[typ1][dia].keys()):
                list_year = sorted(list(dict_processed_reg[typ1][dia][dat].keys()))
                if len(list_year) > 1:
                    error = "ERROR: mean state change"
                    error += "\n" + str().ljust(5), "should have only one epoch, " + str(len(list_year)) + " found"
                    print_fail(inspect__stack(), error)
                yea = list_year[0]
                # array
                da += (dict_processed_reg[typ1][dia][dat][yea],)
            da = concatenate(da, dim="dataset").mean(dim="dataset")
            # first half vs. second half
            dim_t = cf_dim_to_dim(da, "T")
            time = da[dim_t]
            n_years = (time.size // 2) // 12
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            yb, ye = str(y1) + "-" + str(y1 + n_years - 1), str(y2 - n_years + 1) + "-" + str(y2)
            da_b = da.isel(indexers={dim_t: slice(0, n_years * 12)})
            da_e = da.isel(indexers={dim_t: slice(time.size - n_years * 12, time.size)})
            # mean
            da_bm, da_em = da_b.mean(dim=dim_t), da_e.mean(dim=dim_t)
            # confidence interval
            da_br = student_confidence_interval(da_b, dim=dim_t, size=n_years)
            da_er = student_confidence_interval(da_e, dim=dim_t, size=n_years)
            # save
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val" and len(list(dict_processed_reg.keys())) > 1:
                    continue
                dia_o1, dia_o2 = str(dia) + "a", str(dia) + "b"
                put_in_dict(to_plot, copy__deepcopy(da_bm.compute()), typ2, "ave", dia_o1, "c", yb)
                put_in_dict(to_plot, copy__deepcopy(da_em.compute()), typ2, "ave", dia_o2, "c", ye)
                put_in_dict(to_plot, copy__deepcopy(da_br.compute()), typ2, "ave", dia_o1, "r", yb)
                put_in_dict(to_plot, copy__deepcopy(da_er.compute()), typ2, "ave", dia_o2, "r", ye)
    # min-max
    tmp = []
    for typ in list(to_plot.keys()):
        for plt in list(to_plot[typ].keys()):
            if plt != "ave":
                continue
            for dia in list(to_plot[typ][plt].keys()):
                for sty in list(to_plot[typ][plt][dia].keys()):
                    for nam, da in to_plot[typ][plt][dia][sty].items():
                        tmp += [float(da.min().values), float(da.max().values)]
    if len(tmp):
        print("{0:.2f}".format(round(min(tmp), 2)).rjust(10), "{0:.2f}".format(round(max(tmp), 2)).rjust(10))
    # -- time series
    print("time series")
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia not in ["sst--peqe", "sst--peqw"]:
                continue
            # concatenate across datasets
            da = ()
            for dat in list(dict_processed_reg[typ1][dia].keys()):
                list_year = sorted(list(dict_processed_reg[typ1][dia][dat].keys()))
                if len(list_year) > 1:
                    error = "ERROR: time series"
                    error += "\n" + str().ljust(5), "should have only one epoch, " + str(len(list_year)) + " found"
                    print_fail(inspect__stack(), error)
                yea = list_year[0]
                # array
                da += (dict_processed_reg[typ1][dia][dat][yea],)
            da = concatenate(da, dim="dataset")
            print(typ1, dia, da.shape, da.dims)
            dim_t = cf_dim_to_dim(da, "T")
            coeff = da.polyfit(dim_t, 1)["polyfit_coefficients"]
            coeff = coeff.sel(indexers={"degree": 1}).values * 1e9 * 60 * 60 * 24 * 3652.5
            c1, c2, c3 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            coeff *= 100 / da.isel(indexers={dim_t: range(12)}).mean(dim=dim_t)
            c4, c5, c6 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            print(typ1, "tse", str(dia).ljust(22), "trend",
                  "{0:.2f}".format(round(c1, 2)) + " (" + "{0:.2f}".format(round(c2, 2)) + " to " +
                  "{0:.2f}".format(round(c3, 2)) + ") decade$^{-1}$",
                  "{0:.2f}".format(round(c4, 2)) + " (" + "{0:.2f}".format(round(c5, 2)) + " to " +
                  "{0:.2f}".format(round(c6, 2)) + ") %.decade$^{-1}$")
            # Mann-Kendall test
            # tmp = {}
            # for kk, da_t in enumerate(da):
            #     data = internanual_anomalies(da_t)
            #     if kk == 0:
            #         import numpy as np
            #         print(data.shape)
            #         data = np.asarray(data, dtype=float)
            #         data = data[np.isfinite(data)]
            #         print(len(np.unique(data)), float(data.std()))
            #     result = mk.original_test(data)
            #     put_in_dict(tmp, [float(result.slope) * 12 * 10], "og", "s")
            #     put_in_dict(tmp, [result.trend], "og", "t")
            #     put_in_dict(tmp, [result.h], "og", "h")
            #     put_in_dict(tmp, [float(result.p)], "og", "p")
            #     put_in_dict(tmp, [float(result.z)], "og", "z")
            #     result = mk.hamed_rao_modification_test(data)
            #     put_in_dict(tmp, [float(result.slope) * 12 * 10], "mo", "s")
            #     put_in_dict(tmp, [result.trend], "mo", "t")
            #     put_in_dict(tmp, [result.h], "mo", "h")
            #     put_in_dict(tmp, [float(result.p)], "mo", "p")
            #     put_in_dict(tmp, [float(result.z)], "mo", "z")
            # for k1, d1 in tmp.items():
            #     print(k1)
            #     for k2, d2 in d1.items():
            #         if k2 in ["s", "p", "z"]:
            #             vv = "{0:.2f}".format(round(float(numpy__array(d2).mean()), 2)).rjust(5) + " (" + \
            #                  "{0:.2f}".format(round(min(d2), 2)).rjust(5) + " to " + \
            #                  "{0:.2f}".format(round(max(d2), 2)).rjust(5) + ")"
            #         else:
            #             vv = d2[0] if all([k3 == d2[0] for k3 in d2]) else copy__deepcopy(d2)
            #         print(str(k2).rjust(10), vv)
            # rolling mean
            da = da.rolling(dim={dim_t: 12}, center=True).mean()
            # mean
            da_m = da.mean(dim="dataset")
            # range
            da_r = concatenate((da.min(dim="dataset"), da.max(dim="dataset")), dim="interval")
            print("tse", dia, "r", da_r.shape, da_r.dims)
            # save
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val" and len(list(dict_processed_reg.keys())) > 1:
                    continue
                nn = "East of 180$^{\\circ}$" if dia == "sst--peqe" else "West of 180$^{\\circ}$"
                put_in_dict(to_plot, copy__deepcopy(da_m.compute()), typ2, "tse", dia, "c", nn)
                put_in_dict(to_plot, copy__deepcopy(da_r.compute()), typ2, "tse", dia, "r", nn)
    tmp = []
    for typ in list(to_plot.keys()):
        for plt in list(to_plot[typ].keys()):
            if plt != "tse":
                continue
            for dia in list(to_plot[typ][plt].keys()):
                for sty in list(to_plot[typ][plt][dia].keys()):
                    for nam, da in to_plot[typ][plt][dia][sty].items():
                        tmp += [float(da.min().values), float(da.max().values)]
    print("{0:.2f}".format(round(min(tmp), 2)).rjust(10), "{0:.2f}".format(round(max(tmp), 2)).rjust(10))
    # -- atm. feedback
    print("atm. feedback")
    for typ in list(dict_processed_reg.keys()):
        if typ not in ["ano", "det"]:
            continue
        dt = {}
        for dia_x in list(dict_processed_reg[typ].keys()):
            if dia_x not in ["sst--n30e", "sst--n34e"]:
                continue
            for dat_x in list(dict_processed_reg[typ][dia_x].keys()):
                for dia_y in list(dict_processed_reg[typ].keys()):
                    if dia_y.split("--")[0] not in ["olr", "prc", "taux"] or (
                            dia_y.split("--")[0] in ["olr", "prc"] and dat_x in ["GODAS", "ORAS5"]):
                        continue
                    for dat_y in list(dict_processed_reg[typ][dia_y].keys()):
                        if not (dia_y.split("--")[0] != "taux" or (dia_y.split("--")[0] == "taux" and dat_x == dat_y) or
                                (dia_y.split("--")[0] == "taux" and dat_x not in ["GODAS", "ORAS5"] and
                                 dat_y not in ["GODAS", "ORAS5"])):
                            continue
                        print(typ, dia_x.ljust(10), dat_x.ljust(14), dia_y.ljust(10), dat_y)
                        list_year = sorted(list(set(list(dict_processed_reg[typ][dia_x][dat_x].keys())) &
                                                set(list(dict_processed_reg[typ][dia_y][dat_y].keys()))))
                        for yea in list_year:
                            # arrays
                            da_x = copy__deepcopy(dict_processed_reg[typ][dia_x][dat_x][yea])
                            da_y = copy__deepcopy(dict_processed_reg[typ][dia_y][dat_y][yea])
                            # dimensions
                            dim_t = cf_dim_to_dim(da_y, "T")
                            # slope of the linear regression
                            da_o = linear_regression_slope(da_x, da_y, dim=dim_t)
                            # save
                            lk = ("___".join([dia_x, dia_y]), "___".join([dat_x, dat_y]), yea)
                            put_in_dict(dt, copy__deepcopy(da_o.compute()), *lk)
        for dia in sorted(list(dt.keys()), key=lambda s: s.lower()):
            # concatenate datasets
            da = ()
            for dat in list(dt[dia].keys()):
                # concatenate epochs
                list_years = sorted(list(dt[dia][dat].keys()))
                da_t = concatenate(tuple(dt[dia][dat][yea] for yea in list_years), "year")
                da += (da_t.assign_coords({"year": numpy__array(list_years)}),)
            da = concatenate(da, "dataset").compute()
            coeff = da.polyfit("year", 1)["polyfit_coefficients"]
            coeff = coeff.sel(indexers={"degree": 1}).values * 10
            c1, c2, c3 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            coeff *= 100 / da.isel(indexers={"year": 0})
            c4, c5, c6 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            print(typ, "fbk", str(dia).ljust(22), "trend",
                  "{0:.2f}".format(round(c1, 2)) + " (" + "{0:.2f}".format(round(c2, 2)) + " to " +
                  "{0:.2f}".format(round(c3, 2)) + ") decade$^{-1}$",
                  str(int(round(c4, 0))) + " (" + str(int(round(c5, 0))) + " to " +
                  str(int(round(c6, 0))) + ") %.decade$^{-1}$")
            # mean
            da_m = da.mean(dim="dataset")
            # range
            da_r = concatenate((da.min(dim="dataset"), da.max(dim="dataset")), dim="interval")
            print("fbk", str(dia).ljust(22), "r", da_r.shape, da_r.dims)
            # save
            nn = ("Wind stress" if "taux" in dia else ("Precipitation" if "prc" in dia else "OLR")) + " feedback"
            put_in_dict(to_plot, copy__deepcopy(da_m.compute()), typ, "fbk", dia, "c", nn)
            put_in_dict(to_plot, copy__deepcopy(da_r.compute()), typ, "fbk", dia, "r", nn)
    tmp = {}
    for typ in list(to_plot.keys()):
        for plt in list(to_plot[typ].keys()):
            if plt != "fbk":
                continue
            for dia in list(to_plot[typ][plt].keys()):
                for sty in list(to_plot[typ][plt][dia].keys()):
                    for nam, da in to_plot[typ][plt][dia][sty].items():
                        put_in_dict(tmp, [float(da.min().values), float(da.max().values)], dia)
    for dia, tt in tmp.items():
        print(str(dia).ljust(22), "{0:.2f}".format(round(min(tt), 2)).rjust(10),
              "{0:.2f}".format(round(max(tt), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: panels
    group, panel = "mean_01", "panel_01"
    print("panels", group, panel)
    for typ in list(to_plot.keys()):
        aa = -1
        for ii, plt in enumerate(list(to_plot[typ].keys())):
            aa += 1
            pan = copy__deepcopy(panel)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
            tuple_k = (typ, grp, pan)
            list_dia = sorted(list(to_plot[typ][plt].keys()), key=lambda s: s.lower())
            print(typ, plt, list_dia, tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["longitude" if plt == "ave" else "year",
                                    str(list_dia[0]) + "--" + (plt if plt in ["ave", "tse"] else typ)]
            if plt == "fbk":
                l1, l2 = l1 + ["y2_"], l2 + [str(list_dia[1]) + "--" + str(typ)]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, nbr_y, dd, panel):
                    for k1, k2 in fig_ticks[nbr_y][dd][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)) or \
                                (k3 in ["y_lab", "y2_lab", "y_nam", "y2_nam"] and plt == "fbk"):
                            continue
                        tmp = copy__deepcopy(k2)
                        put_in_dict(figure_axes, tmp, *tuple_k + (k3,))
                        if k3 in ["y_tic", "y2_tic"] and plt == "fbk":
                            tmp = [""] * len(tmp)
                            put_in_dict(figure_axes, tmp, *tuple_k +  (k3.replace("_tic", "_lab"),))
                            tmp = "left" if k3 == "y_tic" else "right"
                            put_in_dict(figure_axes, tmp, *tuple_k + (k3.replace("_tic", "_axe"),))
            dt = {}
            if check_dict_levels(figure_axes, *tuple_k):
                dt = read_from_dict(figure_axes, *tuple_k)
            # test possibility to plot text / legend
            do_legend = False
            if "x_lim" in list(dt.keys()) and "y_lim" in list(dt.keys()) and dt["x_lim"] is not None and \
                    dt["y_lim"] is not None:
                do_legend = True
            # -- title
            put_in_dict(plot_data, fig_titles[plt], *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            leg_co, leg_ls = [], []
            leg_cc, leg_nn, leg_ss = [], [], []
            sty = "c"
            for dia in list_dia:
                if dia in ["sst--n30e___taux--n40e", "sst--n34e___taux--n40e"]:
                    continue
                if check_dict_levels(to_plot, typ, plt, dia, sty):
                    for nn, da in to_plot[typ][plt][dia][sty].items():
                        cc = dia[-1] if plt in ["ave", "tse"] else copy__deepcopy(dia)
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[cc] if cc in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [da["lon"].values if plt == "ave" else (
                            get_time_plot(da["time"].to_index()) if plt == "tse" else da["year"].values)]
                        ly += [da.values]
                        lz += [4]
                        leg_cc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        leg_nn += [nn]
                        leg_ss += [fig_linestyles[cc] if cc in list(fig_linestyles.keys()) else ":"]
                        # trend
                        if plt == "ave":
                            continue
                        dim = "time" if plt == "tse" else "year"
                        coeff = da.polyfit(dim, 1)["polyfit_coefficients"]
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        ls += ["--"]
                        lw += [2]
                        lx += [get_time_plot(da[dim].to_index()) if plt == "tse" else da[dim].values]
                        ly += [polyval(da[dim], coeff, degree_dim="degree").values]
                        lz += [5]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                # for kk, (cc, ss) in enumerate(zip(leg_cc, leg_ss)):
                #     lc += [cc]
                #     ls += [ss]
                #     lw += [2]
                #     lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                #     ly += [[y1 + (kk * 8 + 5) * dy] * 2]
                #     lz += [1]
            plot_type = "cur"
            if len(lx) > 0 and len(lx) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for dia in list_dia:
                if dia not in ["sst--n30e___taux--n40e", "sst--n34e___taux--n40e"]:
                    continue
                if check_dict_levels(to_plot, typ, plt, dia, sty):
                    for nn, da in to_plot[typ][plt][dia][sty].items():
                        cc = dia[-1] if plt in ["ave", "tse"] else copy__deepcopy(dia)
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[cc] if cc in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [da["lon"].values if plt == "ave" else (
                            get_time_plot(da["time"].to_index()) if plt == "tse" else da["year"].values)]
                        ly += [da.values]
                        lz += [4]
                        leg_cc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        leg_nn += [nn]
                        leg_ss += [fig_linestyles[cc] if cc in list(fig_linestyles.keys()) else ":"]
                        # trend
                        if plt == "ave":
                            continue
                        dim = "time" if plt == "tse" else "year"
                        coeff = da.polyfit(dim, 1)["polyfit_coefficients"]
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        ls += ["--"]
                        lw += [2]
                        lx += [get_time_plot(da[dim].to_index()) if plt == "tse" else da[dim].values]
                        ly += [polyval(da[dim], coeff, degree_dim="degree").values]
                        lz += [5]
            plot_type = "cur2"
            if len(lx) > 0 and len(lx) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- shading
            la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
            sty = "r"
            for dia in list_dia:
                if dia in ["sst--n30e___taux--n40e", "sst--n34e___taux--n40e"]:
                    continue
                if check_dict_levels(to_plot, typ, plt, dia, sty):
                    for nn, da in to_plot[typ][plt][dia][sty].items():
                        cc = dia[-1] if plt in ["ave", "tse"] else copy__deepcopy(dia)
                        la += [0.3]
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        lx += [da["lon"].values if plt == "ave" else (
                            get_time_plot(da["time"].to_index()) if plt == "tse" else da["year"].values)]
                        ly1 += [da.min(dim="interval", skipna=True).values]
                        ly2 += [da.max(dim="interval", skipna=True).values]
                        lz += [2]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                kk = 0
                la += [0.3]
                lc += ["k"]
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
            la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
            for dia in list_dia:
                if dia not in ["sst--n30e___taux--n40e", "sst--n34e___taux--n40e"]:
                    continue
                if check_dict_levels(to_plot, typ, plt, dia, sty):
                    for nn, da in to_plot[typ][plt][dia][sty].items():
                        cc = dia[-1] if plt in ["ave", "tse"] else copy__deepcopy(dia)
                        la += [0.3]
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        lx += [da["lon"].values if plt == "ave" else (
                            get_time_plot(da["time"].to_index()) if plt == "tse" else da["year"].values)]
                        ly1 += [da.min(dim="interval", skipna=True).values]
                        ly2 += [da.max(dim="interval", skipna=True).values]
                        lz += [2]
            plot_type = "sha2"
            if len(lx) > 0 and len(lx) == len(ly1) and len(lx) == len(ly2):
                put_in_dict(plot_data, copy__deepcopy(la), *tuple_k + (str(plot_type) + "_a",))
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly1), *tuple_k + (str(plot_type) + "_y1",))
                put_in_dict(plot_data, copy__deepcopy(ly2), *tuple_k + (str(plot_type) + "_y2",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- text
            lc, lf, lh, lr, lt, lv, lw, lx, ly = [], [], [], [], [], [], [], [], []
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                y1b, y2b = dt["y2_lim"] if "y2_lim" in list(dt.keys()) else (y1, y2)
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                lc += ["k"]
                lf += [15]
                lh += ["left"]
                lr += [0]
                lt += ["95% CI" if plt == "ave" else "obs. range"]
                lv += ["center"]
                lw += ["regular"]
                lx += [x1 + 17 * dx]
                ly += [y1 + 5 * dy]
                # legend
                for kk, (cc, nn) in enumerate(zip(leg_cc, leg_nn)):
                    lc += [cc]
                    lf += [15]
                    lh += ["right" if plt == "fbk" and kk == 1 else "left"]
                    lr += [0]
                    lt += [nn]
                    lv += ["center"]
                    lw += ["regular"]
                    if plt == "ave":
                        # lx += [140 if kk == 0 else 140]
                        # ly += [y2 - 30 * dy if kk == 0 else y2 - 5 * dy]
                        lx += [140 if kk == 0 else 170]
                        ly += [y2 - 22 * dy if kk == 0 else y2 - 5 * dy]
                    elif plt == "fbk" and proc_region["sst"][-1] == "n30e" and nbr_y == 20:
                        lx += [2006 if kk == 0 else 2007]
                        ly += [y1 + 13 * dy if kk == 0 else y2 - 20 * dy]
                    elif plt == "fbk" and proc_region["sst"][-1] == "n34e" and nbr_y == 20:
                        lx += [2006 if kk == 0 else 2012]
                        ly += [y1 + 15 * dy if kk == 0 else y2 - 7 * dy]
                    elif plt == "fbk":
                        lx += [2006 if kk == 0 else 2005]
                        ly += [y1 + 20 * dy if kk == 0 else y2 - 10 * dy]
                    elif plt == "tse":
                        lx += [1984 if kk == 0 else 1984]
                        # ly += [y2 - 40 * dy if kk == 0 else y2 - 12 * dy]
                        ly += [y2 - 40 * dy if kk == 0 else y2 - 5 * dy]
                # left/right axis
                for kk, di3 in enumerate(list_dia):
                    dd = "--".join([di3, typ])
                    if check_dict_levels(fig_ticks, nbr_y, dd, panel):
                        for k1, k2 in fig_ticks[nbr_y][dd][panel].items():
                            if k1 not in ["nam", "tic"]:
                                continue
                            tmp = copy__deepcopy(k2) if isinstance(k2, list) else [k2]
                            lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"] * len(tmp)
                            lf += [15] * len(tmp)
                            lh += ["right" if kk == 0 else "left"] * len(tmp)
                            lr += [90 if isinstance(k2, str) else 0] * len(tmp)
                            lt += [str(k3) for k3 in tmp]
                            lv += ["center"] * len(tmp)
                            lw += ["regular"] * len(tmp)
                            if kk == 0:
                                lx += [x1 - (21 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                            else:
                                lx += [x2 + (22.15 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                            if isinstance(k2, str):
                                ly += [(y1 + y2) / 2] * len(tmp)
                            elif kk == 0:
                                ly += [k3 - 0.82 * dy for k3 in tmp]
                            else:
                                ly += [y1 + (k3 - y1b) * (y2 - y1) / (y2b - y1b) - 0.82 * dy for k3 in tmp]
                # numbering
                lc += ["k"]
                lf += [17]
                lh += ["right"]
                lr += [0]
                lt += [string__ascii_lowercase[aa]]
                lv += ["bottom"]
                lw += ["bold"]
                lx += [x1 - 20 * dx]
                ly += [y2 - 1 * dy]
            plot_type = "text"
            if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                put_in_dict(plot_data, copy__deepcopy(lr), *tuple_k + (str(plot_type) + "_r",))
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
    for kk in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[kk].keys())
        # path to output figure
        # figure_name_and_path = os__path__join(
        #     figure_directory, figure_name + "_".join(("", kk, str(nbr_y).zfill(2), proc_region["sst"][-1])))
        figure_name_and_path = os__path__join(
            figure_directory, figure_name + "_".join(("", kk, str(nbr_y).zfill(2), proc_region["sst"][-1], "rel")))
        # plot
        fig_basic(plot_data[kk], list_names, 1, figure_axes[kk], fig_format, figure_name_and_path,
                  figure_panel_size[kk], fig_title_bool=False, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e37_mean_state_and_trends_plot()
