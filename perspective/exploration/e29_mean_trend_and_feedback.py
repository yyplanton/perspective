# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Mean SST and trend along the equator
#      - Time series? of average SST for above/below 28.5 (test threshold)
#      - Time series of atmospheric feedbacks (SSTA-PRA, SSTA-TauxA)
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
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import get_time_plot
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import linear_regression_slope
from perspective.wrapper.xarray_base import cf_dim_to_dim, concatenate, mean_weighted, polyval
from perspective.wrapper.xarray_tools import numpy__array, detrend, internanual_anomalies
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
    # "data_diagnostics": ["sst", "olr"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "olr": ["NOAA-OLRv03r00"],
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "HadISST", "GODAS", "ORAS5"],
        # "taux": ["CMEMS-Wind", "GODAS", "ORAS5"],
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
        "equa": {"X": (120, 275), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "peqe": {"X": (180, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 180), "Y": (-5, 5)},
        "trop": {"Y": (-20, 20)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "olr": ["n40e"],
        "prc": ["n40e"],
        "sst": ["equa", "n34e", "peqe", "peqw", "trop"],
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
        "panel_01": {"x_delt": 2, "x_size": 32, "y_delt": 3, "y_size": 16},
    },
    # colors
    "fig_colors": {
        "a": "r",
        "b": "b",
        "e": "b",
        "w": "r",
        "ave": "b",
        "range": "k",
        "tre": "r",
        "sst--n34e___prc--n40e": "b",
        "sst--n34e___taux--n40e": "r",
    },
    # line styles
    "fig_linestyles": {
        "a": "-",
        "b": "-",
        "e": "-",
        "w": "-",
        "ave": "-",
        "tre": "--",
        "sst--n34e___prc--n40e": "-",
        "sst--n34e___taux--n40e": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "sst--equa--ave": {
            "panel_01": {
                "lim": [24.5, 30.5],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(245, 306, 15)],
            },
        },
        "sst--equa--tre": {
            "panel_01": {
                "lim": [-2.2, 2.2],
                "nam": "$^\\circ$C.century$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(-22, 23, 11)],
            },
        },
        "sst--peqw--tse": {
            "panel_01": {
                "lim": [24.9, 30.1],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(249, 302, 13)],
            },
        },
        "sst270a--equa--ave": {
            "panel_01": {
                "lim": [24.2, 29.4],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(242, 295, 13)],
            },
        },
        "sst275a--equa--ave": {
            "panel_01": {
                "lim": [24.6, 29.4],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(246, 295, 12)],
            },
        },
        "sst280a--equa--ave": {
            "panel_01": {
                "lim": [24.8, 29.6],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(248, 297, 12)],
            },
        },
        "sst285a--equa--ave": {
            "panel_01": {
                "lim": [25.0, 29.8],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(250, 299, 12)],
            },
        },
        "sst290a--equa--ave": {
            "panel_01": {
                "lim": [25.2, 30.0],
                "nam": "$^\\circ$C",
                "tic": [round(k / 10, 1) for k in range(252, 301, 12)],
            },
        },
        "sst--n34e___olr--n40e": {
            "panel_01": {
                "lim": [-15.2, -12.8],
                "nam": "W.m$^{-2}$.$^\\circ$C$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(-152, -127, 6)],
            },
        },
        "sst--n34e___prc--n40e--ano": {
            "panel_01": {
                # "lim": [1.7, 2.9],
                # "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                # "tic": [round(k / 10, 1) for k in range(17, 30, 3)],
                "lim": [1.4, 3.0],
                "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(14, 31, 4)],
            },
        },
        "sst--n34e___prc--n40e--det": {
            "panel_01": {
                # "lim": [1.7, 2.9],
                # "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                # "tic": [round(k / 10, 1) for k in range(17, 30, 3)],
                "lim": [1.5, 3.1],
                "nam": "mm.day$^{-1}$.$^\\circ$C$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(15, 32, 4)],
            },
        },
        "sst--n34e___taux--n40e--ano": {
            "panel_01": {
                # "lim": [10.5, 14.9],
                # "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                # "tic": [round(k / 10, 1) for k in range(105, 150, 11)],
                "lim": [8.7, 15.5],
                "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(87, 156, 17)],
            },
        },
        "sst--n34e___taux--n40e--det": {
            "panel_01": {
                # "lim": [10.6, 14.6],
                # "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                # "tic": [round(k / 10, 1) for k in range(106, 147, 10)],
                "lim": [8.5, 15.3],
                "nam": "10$^{-3}$ Pa.$^\\circ$C$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(85, 154, 17)],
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
                "lab": [str(k) for k in range(1980, 2026, 10)],
                "lim": [1979, 2026],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(1980, 2026, 10)),
            },
        },
    },
    # titles
    "fig_titles": {
        "sst--n34e___olr--n40e": "N4 OLRA onto N3.4 SSTA",
        "sst--n34e___prc--n40e": "N4 PRA onto N3.4 SSTA",
        "sst--n34e___taux--n40e": "N4 TauxA onto N3.4 SSTA",
        "sst270a--equa--ave": "SST above/below treshold",
        "sst270a--equa": "SST$\geq$27$^\\circ$C",
        "sst270b--equa": "SST$<$27$^\\circ$C",
        "sst275a--equa--ave": "SST above/below treshold",
        "sst275a--equa": "SST$\geq$27.5$^\\circ$C",
        "sst275b--equa": "SST$<$27.5$^\\circ$C",
        "sst280a--equa--ave": "SST above/below treshold",
        "sst280a--equa": "SST$\geq$28$^\\circ$C",
        "sst280b--equa": "SST$<$28$^\\circ$C",
        "sst285a--equa--ave": "SST above/below treshold",
        "sst285a--equa": "SST$\geq$28.5$^\\circ$C",
        "sst285b--equa": "SST$<$28.5$^\\circ$C",
        "sst290a--equa--ave": "SST above/below treshold",
        "sst290a--equa": "SST$\geq$29$^\\circ$C",
        "sst290b--equa": "SST$<$29$^\\circ$C",
        "sst--peqe--tse": "SST West vs. East",
        "sst--peqw--tse": "SST West vs. East",
        "sst--peqe": "SST East of 180$^\\circ$",
        "sst--peqw": "SST West of 180$^\\circ$",
        "olr": "OLRA",
        "prc": "PRA",
        "sst--equa": "SST",
        "sst--n34e": "SSTA",
        "taux": "TauxA",
        # legend
        "ave": "mean",
        "tre": "trend",
        "range": "obs. range",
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
def e29_mean_trend_and_feedback_plot(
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
    # -- mean state
    for dia in list(values_netcdf.keys()):
        if dia not in ["sst"]:
            continue
        for dat in list(values_netcdf[dia].keys()):
            if dia in ["sst"] and dat in ["GODAS", "ORAS5"]:
                continue
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # select time
            da = da.sel(indexers={dim_t: slice("1980-01-01", "2025-12-31")})
            # compute mean
            da_o1 = da.mean(dim=dim_t)
            # compute trend (degC per century)
            da_o2 = da.polyfit(dim_t, 1)["polyfit_coefficients"].sel(indexers={"degree": 1})
            da_o2 *= 1e9 * 60 * 60 * 24 * 36525
            # save
            put_in_dict(dict_processed, copy__deepcopy(da_o1), "ave", dia, dat, y1)
            put_in_dict(dict_processed, copy__deepcopy(da_o2), "tre", dia, dat, y1)
            put_in_dict(dict_processed, copy__deepcopy(da), "tse", dia, dat, y1)
            # isotherm masks
            for iso in range(280, 291, 5):
                for k in ["above", "below"]:
                    # mask above / below
                    da_o3 = da.where(da >= iso / 10) if k == "above" else da.where(da < iso / 10)
                    # save
                    dia_o = str(dia) + str(iso) + str(k[0])
                    put_in_dict(dict_processed, copy__deepcopy(da_o3), "ave", dia_o, dat, y1)
    # -- interannual anomalies
    nbr_y = 10
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            years = da[dim_t].dt.year.values
            # compute anomalies relative to 20-year sliding window
            y1, y2 = years[0], years[-1]
            dy = nbr_y // 2
            list_year = list(range(y1 + dy, y2 + 1 - dy + (dy + 1) % 2))
            for yea in list_year:
                yea_b, yea_e = yea - dy, yea + dy - (1 if dy % 2 == 0 else 0)
                da_o = da.sel(indexers={dim_t: slice(str(yea_b) + "-01-01", str(yea_e) + "-12-31")})
                # anomalies
                da_o = internanual_anomalies(da_o)
                put_in_dict(dict_processed, copy__deepcopy(da_o), "ano", dia, dat, yea)
                # detrend
                da_o = detrend(da_o, dim=dim_t)
                put_in_dict(dict_processed, copy__deepcopy(da_o), "det", dia, dat, yea)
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
                    dia_t = "sst" if dia[:3] == "sst" else dia.split("--")[0]
                    for reg in proc_region[dia_t]:
                        if (dia in ["sst"] and ((typ in ["ano"] and reg not in ["n34e"]) or
                                                (typ in ["ave"] and reg not in ["equa", "peqe", "peqw"]) or
                                                (typ in ["tre"] and reg not in ["equa", "trop"]) or
                                                (typ in ["tse"] and reg not in ["peqe", "peqw"]))) or \
                                ("sst" in dia and dia[-1] in ["a", "b"] and typ in ["ave"] and reg not in ["equa"]):
                            continue
                        l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                        da_o = None
                        for re2 in l2:
                            # select region
                            kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in
                                  zip(["X", "Y"], [dim_x, dim_y])
                                  if k1 in list(proc_region_definition[re2].keys())}
                            da_t = da.sel(indexers=kw)
                            # horizontal average
                            dims = "Y" if typ in ["ave", "tre"] and dia in ["sst"] and reg in ["equa"] else ("X", "Y")
                            da_t = mean_weighted(da_t, dim=dims, skipna=True)
                            # compute region diff
                            da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                        # save
                        lk = (typ, "--".join([dia, reg]), dat, yea)
                        put_in_dict(dict_processed_reg, copy__deepcopy(da_o), *lk)
    # compute atm feedback
    regression = {}
    print("regression")
    for typ in list(dict_processed_reg.keys()):
        if typ not in ["ano", "det"]:
            continue
        for dia_x in list(dict_processed_reg[typ].keys()):
            if dia_x not in ["sst--n34e"]:
                continue
            for dat_x in list(dict_processed_reg[typ][dia_x].keys()):
                if typ not in list(dict_processed_reg.keys()):
                    continue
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
                            lk = (typ, "___".join([dia_x, dia_y]), "___".join([dat_x, dat_y]), yea)
                            put_in_dict(regression, copy__deepcopy(da_o), *lk)
    # concatenate
    to_plot = {}
    for typ in list(dict_processed_reg.keys()):
        if typ not in ["ave", "tre", "tse"]:
            continue
        for dia in list(dict_processed_reg[typ].keys()):
            # concatenate datasets
            da_o = ()
            for dat in list(dict_processed_reg[typ][dia].keys()):
                # concatenate epochs
                list_years = sorted(list(dict_processed_reg[typ][dia][dat].keys()))
                da = concatenate(tuple(dict_processed_reg[typ][dia][dat][yea] for yea in list_years),
                                 "year", join="exact")
                da_o += (da.assign_coords({"year": numpy__array(list_years)}),)
            da_o = concatenate(da_o, "dataset", join="exact").mean(dim="year").compute()
            # average
            print("concatenate", typ, dia.rjust(28), da_o.shape, da_o.dims)
            print(typ.rjust(15), dia.rjust(28), "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
            print("mean".rjust(44), "{0:.2f}".format(round(float(da_o.mean(skipna=True)), 2)).rjust(10))
            # save
            put_in_dict(to_plot, copy__deepcopy(da_o), typ, dia)
    for typ in list(regression.keys()):
        for dia in list(regression[typ].keys()):
            # concatenate datasets
            da_o = ()
            for dat in list(regression[typ][dia].keys()):
                # concatenate epochs
                list_years = sorted(list(regression[typ][dia][dat].keys()))
                da = concatenate(tuple(regression[typ][dia][dat][yea] for yea in list_years), "year")
                da_o += (da.assign_coords({"year": numpy__array(list_years)}),)
            da_o = concatenate(da_o, "dataset").compute()
            # average
            print("concatenate", typ, dia.rjust(28), da_o.shape, da_o.dims)
            print(typ.rjust(15), dia.rjust(28), "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
            # save
            put_in_dict(to_plot, copy__deepcopy(da_o), typ, dia)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: mean state and trend
    panel = "panel_01"
    print("mean state and trend", panel)
    for typ in ["ano", "det"]:
        list_dia = sorted(list(set(list(to_plot["ave"].keys())) & set(list(to_plot["tre"].keys()))),
                          key=lambda s: s.lower())
        list_dia = [k for k in list_dia if "trop" not in k]
        for ii, dia in enumerate(list_dia):
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia)
            tuple_k = (typ, grp, pan)
            print(dia.ljust(20), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_", "y2_"], ["longitude", "--".join([dia, "ave"]), "--".join([dia, "tre"])]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)) or \
                                k3 in ["y_lab", "y2_lab", "y_nam", "y2_nam"] and isinstance(k2, (list, str)):
                            continue
                        tmp = copy__deepcopy(k2)
                        put_in_dict(figure_axes, tmp, *tuple_k + (k3,))
                        if k3 in ["y_tic", "y2_tic"]:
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
            val = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
            val += " mean and trend"
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            leg_cur = []
            for k, ty2 in enumerate(["ave", "tre"]):
                plot_type = "cur" if ty2 == "ave" else "cur2"
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                if check_dict_levels(to_plot, ty2, dia):
                    da = copy__deepcopy(to_plot[ty2][dia])
                    lc += [fig_colors[ty2] if ty2 in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[ty2] if ty2 in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["lon"].values]
                    ly += [da.mean(dim="dataset", skipna=True).values]
                    lz += [4]
                    leg_cur += [ty2]
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + (dt["y_lim"] if ty2 == "ave" else dt["y2_lim"])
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
                    lc += [fig_colors[ty2] if ty2 in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[ty2] if ty2 in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly += [[y1 + (k * 8 + 5) * dy] * 2]
                    lz += [1]
                    # tropical trend
                    for re2 in ["equa", "trop"]:
                        if ty2 == "tre" and check_dict_levels(to_plot, ty2, dia.replace("equa", re2)):
                            da = copy__deepcopy(to_plot[ty2][dia.replace("equa", re2)]).mean(dim="dataset", skipna=True)
                            if len(da.shape) > 0:
                                da = da.mean(skipna=True)
                            lc += [fig_colors[ty2] if ty2 in list(fig_colors.keys()) else "cyan"]
                            ls += [fig_linestyles[ty2] if ty2 in list(fig_linestyles.keys()) else ":"]
                            lw += [2]
                            lx += [[x1, x2]]
                            ly += [[da.values] * 2]
                            lz += [5]
                            lc += ["k"] * 2
                            ls += ["-"] * 2
                            lw += [1] * 2
                            lx += [[177.5 if re2 == "equa" else 169] * 2, [x1, 177.5 if re2 == "equa" else 169]]
                            ly += [[da.values, y2], [da.values + (12.3 if re2 == "equa" else 6.3) * dy] * 2]
                            lz += [6] * 2
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- shading
            leg_sha = []
            for k, ty2 in enumerate(["ave", "tre"]):
                plot_type = "sha" if ty2 == "ave" else "sha2"
                la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
                if check_dict_levels(to_plot, ty2, dia):
                    da = copy__deepcopy(to_plot[ty2][dia])
                    la += [0.3]
                    lc += [fig_colors[ty2] if ty2 in list(fig_colors.keys()) else "cyan"]
                    lx += [da["lon"].values]
                    ly1 += [da.min(dim="dataset", skipna=True).values]
                    ly2 += [da.max(dim="dataset", skipna=True).values]
                    lz += [2]
                    if len(leg_sha) == 0:
                        leg_sha += ["range"]
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + (dt["y_lim"] if ty2 == "ave" else dt["y2_lim"])
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    if k == 0:
                        la += [0.3]
                        lc += ["k"]
                        lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                        ly1 += [[y1 + ((len(leg_cur) + k) * 8 + 5 + 3) * dy] * 2]
                        ly2 += [[y1 + ((len(leg_cur) + k) * 8 + 5 - 3) * dy] * 2]
                        lz += [1]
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
                y1b, y2b = dt["y2_lim"] if "y2_lim" in list(dt.keys()) else (y1, y2)
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for k, v in enumerate(leg_cur + leg_sha):
                    lc += [fig_colors[v] if v in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lr += [0]
                    lt += [fig_titles[v] if v in list(fig_titles.keys()) else copy__deepcopy(v)]
                    lv += ["center"]
                    lx += [x1 + 17 * dx]
                    ly += [y1 + (k * 8 + 5) * dy]
                # tropical trend
                for k, re2 in enumerate(["equa", "trop"]):
                    ty2 = "tre"
                    if check_dict_levels(to_plot, ty2, dia.replace("equa", re2)):
                        da = copy__deepcopy(to_plot[ty2][dia.replace("equa", re2)]).mean(dim="dataset", skipna=True)
                        if len(da.shape) > 0:
                            da = da.mean(skipna=True)
                        lc += [fig_colors[ty2] if ty2 in list(fig_colors.keys()) else "cyan"]
                        lf += [15]
                        lh += ["right"]
                        lr += [0]
                        lt += ["EP mean" if re2 == "equa" else "tropic mean"]
                        lv += ["bottom"]
                        lx += [x2 - 5 * dx]
                        ly += [y1 + (da.values - y1b) * (y2 - y1) / (y2b - y1b) + 1 * dy]
                # left/right axis
                for ty2 in ["ave", "tre"]:
                    dia2 = "--".join([dia, ty2])
                    if check_dict_levels(fig_ticks, dia2, panel):
                        for k1, k2 in fig_ticks[dia2][panel].items():
                            if k1 not in ["nam", "tic"]:
                                continue
                            tmp = copy__deepcopy(k2) if isinstance(k2, list) else [k2]
                            lc += [fig_colors[ty2] if ty2 in list(fig_colors.keys()) else "cyan"] * len(tmp)
                            lf += [15] * len(tmp)
                            lh += ["right" if ty2 == "ave" else "left"] * len(tmp)
                            lr += [90 if isinstance(k2, str) else 0] * len(tmp)
                            lt += [str(k3) for k3 in tmp]
                            lv += ["center"] * len(tmp)
                            if ty2 == "ave":
                                lx += [x1 - (21 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                            else:
                                lx += [x2 + (19.15 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                            if isinstance(k2, str):
                                ly += [(y1 + y2) / 2] * len(tmp)
                            elif ty2 == "ave":
                                ly += [k3 - 0.82 * dy for k3 in tmp]
                            else:
                                ly += [y1 + (k3 - y1b) * (y2 - y1) / (y2b - y1b) - 0.82 * dy for k3 in tmp]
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
    # panel 01: west vs. east
    panel = "panel_01"
    print("west vs. east", panel)
    for typ in ["ano", "det"]:
        list_dia1 = sorted([k for k in list(to_plot["tse"].keys())
                            if k.split("--")[0] == "sst" and k.split("--")[-1][-1] == "w"], key=lambda s: s.lower())
        list_dia2 = [str(k[:-1]) + "e" for k in list_dia1 if str(k[:-1]) + "e" in list(to_plot["tse"].keys())]
        for ii, (dia1, dia2) in enumerate(zip(list_dia1, list_dia2)):
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia1) + str(ii).zfill(3)
            tuple_k = (typ, grp, pan)
            print(dia1.ljust(20), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["year", "--".join([dia1, "tse"])]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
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
            val = fig_titles["--".join([dia1, "tse"])] if "--".join([dia1, "tse"]) in list(fig_titles.keys()) else \
                "--".join([dia1, "tse"])
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            leg_cur = []
            plot_type = "cur"
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for k, d in enumerate([dia1, dia2]):
                if check_dict_levels(to_plot, "tse", d):
                    tt = d[-1]
                    da = copy__deepcopy(to_plot["tse"][d])
                    # compute mean over 12-month sliding window
                    da = da.rolling(dim={"time": 12}, center=True).mean()
                    time = get_time_plot(da["time"].to_index())
                    da = da.assign_coords({"time": numpy__array(time)})
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[tt] if tt in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["time"].values]
                    ly += [da.mean(dim="dataset", skipna=True).values]
                    lz += [4]
                    # trend
                    coeff = da.polyfit("time", 1)["polyfit_coefficients"]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles["tre"] if "tre" in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["time"].values]
                    ly += [polyval(da["time"], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
                    lz += [5]
                    leg_cur += [d]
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
                for k, v in enumerate(leg_cur):
                    tt = v[-1]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[tt] if tt in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly += [[y1 + (k * 8 + 40) * dy] * 2]
                    lz += [1]
            if len(lx) > 0 and len(lx) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- shading
            leg_sha = []
            plot_type = "sha"
            la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
            for k, d in enumerate([dia1, dia2]):
                if check_dict_levels(to_plot, "tse", d):
                    tt = d[-1]
                    da = copy__deepcopy(to_plot["tse"][d])
                    # compute mean over 12-month sliding window
                    da = da.rolling(dim={"time": 12}, center=True).mean()
                    time = get_time_plot(da["time"].to_index())
                    da = da.assign_coords({"time": numpy__array(time)})
                    la += [0.3]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    lx += [da["time"].values]
                    ly1 += [da.min(dim="dataset", skipna=True).values]
                    ly2 += [da.max(dim="dataset", skipna=True).values]
                    lz += [2]
                    if k == 0:
                        leg_sha += ["range"]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for k, v in enumerate(leg_sha):
                    la += [0.3]
                    lc += ["k"]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly1 += [[y1 + ((len(leg_cur) + k) * 8 + 40 + 3) * dy] * 2]
                    ly2 += [[y1 + ((len(leg_cur) + k) * 8 + 40 - 3) * dy] * 2]
                    lz += [1]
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
                for k, v in enumerate(leg_cur + leg_sha):
                    tt = v[-1] if v in leg_cur else copy__deepcopy(v)
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lt += [fig_titles[v] if v in list(fig_titles.keys()) else copy__deepcopy(v)]
                    lv += ["center"]
                    lx += [x1 + 17 * dx]
                    ly += [y1 + (k * 8 + 40) * dy]
                # trend
                for k, d in enumerate([dia1, dia2]):
                    if check_dict_levels(to_plot, "tse", d):
                        tt = d[-1]
                        da = copy__deepcopy(to_plot["tse"][d])
                        coeff = da.polyfit("time", 1)["polyfit_coefficients"]
                        coeff = coeff.sel(indexers={"degree": 1}).values * 1e9 * 60 * 60 * 24 * 36525
                        lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                        lf += [15]
                        lh += ["right"]
                        lt += ["trend = " + "{0:.1f}".format(round(float(coeff.mean()), 1)) + " (" +
                               "{0:.1f}".format(round(float(coeff.min()), 1)) + " to " +
                               "{0:.1f}".format(round(float(coeff.max()), 1)) + ") century$^{-1}$"]
                        lv += ["center"]
                        lx += [x2 - 2 * dx]
                        ly += [y2 - 28 * dy if k == 0 else y1 + 5 * dy]
            plot_type = "text"
            if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                put_in_dict(plot_data, copy__deepcopy(lv), *tuple_k + (str(plot_type) + "_va",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
    # panel 01: warm vs. cold
    panel = "panel_01"
    print("warm vs. cold", panel)
    for typ in ["ano", "det"]:
        list_dia1 = sorted([k for k in list(to_plot["ave"].keys())
                            if "sst" in k.split("--")[0] and k.split("--")[0][-1] == "a" and "trop" not in k],
                           key=lambda s: s.lower())
        list_dia2 = [k.replace("a--", "b--") for k in list_dia1
                     if k.replace("a--", "b--") in list(to_plot["ave"].keys())]
        for ii, (dia1, dia2) in enumerate(zip(list_dia1, list_dia2)):
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia1) + str(ii).zfill(3)
            tuple_k = (typ, grp, pan)
            print(dia1.ljust(20), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["year", "--".join([dia1, "ave"])]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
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
            val = fig_titles["--".join([dia1, "ave"])] if "--".join([dia1, "ave"]) in list(fig_titles.keys()) else \
                "--".join([dia1, "ave"])
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            leg_cur = []
            plot_type = "cur"
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for k, d in enumerate([dia1, dia2]):
                if check_dict_levels(to_plot, "ave", d):
                    tt = d.split("--")[0][-1]
                    da = copy__deepcopy(to_plot["ave"][d])
                    # compute mean over 12-month sliding window
                    da = da.rolling(dim={"time": 12}, center=True).mean()
                    time = get_time_plot(da["time"].to_index())
                    da = da.assign_coords({"time": numpy__array(time)})
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[tt] if tt in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["time"].values]
                    ly += [da.mean(dim="dataset", skipna=True).values]
                    lz += [4]
                    # trend
                    coeff = da.polyfit("time", 1)["polyfit_coefficients"]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles["tre"] if "tre" in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["time"].values]
                    ly += [polyval(da["time"], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
                    lz += [5]
                    leg_cur += [d]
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
                for k, v in enumerate(leg_cur):
                    tt = v.split("--")[0][-1]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[tt] if tt in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly += [[y1 + (k * 8 + 40) * dy] * 2]
                    lz += [1]
            if len(lx) > 0 and len(lx) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- shading
            leg_sha = []
            plot_type = "sha"
            la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
            for k, d in enumerate([dia1, dia2]):
                if check_dict_levels(to_plot, "ave", d):
                    tt = d.split("--")[0][-1]
                    da = copy__deepcopy(to_plot["ave"][d])
                    # compute mean over 12-month sliding window
                    da = da.rolling(dim={"time": 12}, center=True).mean()
                    time = get_time_plot(da["time"].to_index())
                    da = da.assign_coords({"time": numpy__array(time)})
                    la += [0.3]
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    lx += [da["time"].values]
                    ly1 += [da.min(dim="dataset", skipna=True).values]
                    ly2 += [da.max(dim="dataset", skipna=True).values]
                    lz += [2]
                    if k == 0:
                        leg_sha += ["range"]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for k, v in enumerate(leg_sha):
                    la += [0.3]
                    lc += ["k"]
                    lx += [[x1 + 2 * dx, x1 + 15 * dx]]
                    ly1 += [[y1 + ((len(leg_cur) + k) * 8 + 40 + 3) * dy] * 2]
                    ly2 += [[y1 + ((len(leg_cur) + k) * 8 + 40 - 3) * dy] * 2]
                    lz += [1]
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
                for k, v in enumerate(leg_cur + leg_sha):
                    tt = v.split("--")[0][-1] if v in leg_cur else copy__deepcopy(v)
                    lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lt += [fig_titles[v] if v in list(fig_titles.keys()) else copy__deepcopy(v)]
                    lv += ["center"]
                    lx += [x1 + 17 * dx]
                    ly += [y1 + (k * 8 + 40) * dy]
                # trend
                for k, d in enumerate([dia1, dia2]):
                    if check_dict_levels(to_plot, "ave", d):
                        tt = d.split("--")[0][-1]
                        da = copy__deepcopy(to_plot["ave"][d])
                        coeff = da.polyfit("time", 1)["polyfit_coefficients"]
                        coeff = coeff.sel(indexers={"degree": 1}).values * 1e9 * 60 * 60 * 24 * 36525
                        lc += [fig_colors[tt] if tt in list(fig_colors.keys()) else "cyan"]
                        lf += [15]
                        lh += ["right"]
                        lt += ["trend = " + "{0:.1f}".format(round(float(coeff.mean()), 1)) + " (" +
                               "{0:.1f}".format(round(float(coeff.min()), 1)) + " to " +
                               "{0:.1f}".format(round(float(coeff.max()), 1)) + ") century$^{-1}$"]
                        lv += ["center"]
                        lx += [x2 - 2 * dx]
                        ly += [y2 - 20 * dy if k == 0 else y1 + 5 * dy]
            plot_type = "text"
            if len(lt) > 0 and len(lt) == len(lx) and len(lt) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lt), *tuple_k + (plot_type,))
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(lf), *tuple_k + (str(plot_type) + "_fs",))
                put_in_dict(plot_data, copy__deepcopy(lh), *tuple_k + (str(plot_type) + "_ha",))
                put_in_dict(plot_data, copy__deepcopy(lv), *tuple_k + (str(plot_type) + "_va",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
    # panel 01: feedback
    panel = "panel_01"
    print("feedback", panel)
    for typ in ["ano", "det"]:
        list_dia1 = sorted(list(to_plot[typ].keys()), key=lambda s: s.lower())
        list_dia2 = [k2 for k1, k2 in enumerate(list_dia1) if k1 % 2 == 1]
        list_dia1 = [k2 for k1, k2 in enumerate(list_dia1) if k1 % 2 == 0]
        for ii, (dia1, dia2) in enumerate(zip(list_dia1, list_dia2)):
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia1) + str(ii).zfill(3)
            tuple_k = (typ, grp, pan)
            print(dia1.ljust(20), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_", "y2_"], ["year", "--".join([dia1, typ]), "--".join([dia2, typ])]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)) or \
                                k3 in ["y_lab", "y2_lab", "y_nam", "y2_nam"] and isinstance(k2, (list, str)):
                            continue
                        tmp = copy__deepcopy(k2)
                        put_in_dict(figure_axes, tmp, *tuple_k + (k3,))
                        if k3 in ["y_tic", "y2_tic"]:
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
            val = "det. " if typ == "det" else ""
            v1 = fig_titles[dia1] if dia1 in list(fig_titles.keys()) else copy__deepcopy(dia1)
            v2 = fig_titles[dia2] if dia2 in list(fig_titles.keys()) else copy__deepcopy(dia2)
            if v1.split(" onto ")[-1] == v2.split(" onto ")[-1]:
                val += str(v1.split(" onto ")[0]) + " & " + str(v2.split(" onto ")[0]) + "\nonto " + \
                       str(v2.split(" onto ")[-1])
            else:
                val += str(v1) + "\n& " + str(v2)
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            leg_cur = []
            for k, di3 in enumerate([dia1, dia2]):
                plot_type = "cur" if di3 == dia1 else "cur2"
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                if check_dict_levels(to_plot, typ, di3):
                    da = copy__deepcopy(to_plot[typ][di3])
                    # curve
                    lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[di3] if di3 in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["year"].values]
                    ly += [da.mean(dim="dataset", skipna=True).values]
                    lz += [4]
                    # trend
                    coeff = da.polyfit("year", 1)["polyfit_coefficients"]
                    lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles["tre"] if "tre" in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["year"].values]
                    ly += [polyval(da["year"], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
                    lz += [5]
                    leg_cur += [di3]
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + (dt["y_lim"] if di3 == dia1 else dt["y2_lim"])
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[di3] if di3 in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [[x2 - 15 * dx, x2 - 2 * dx]]
                    ly += [[y1 + (k * 8 + 5) * dy] * 2]
                    lz += [1]
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- shading
            leg_sha = []
            for k1, di3 in enumerate([dia1, dia2]):
                plot_type = "sha" if di3 == dia1 else "sha2"
                la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
                if check_dict_levels(to_plot, typ, di3):
                    da = copy__deepcopy(to_plot[typ][di3])
                    la += [0.3]
                    lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"]
                    lx += [da["year"].values]
                    ly1 += [da.min(dim="dataset", skipna=True).values]
                    ly2 += [da.max(dim="dataset", skipna=True).values]
                    lz += [2]
                    if len(leg_sha) == 0:
                        leg_sha += ["range"]
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + (dt["y_lim"] if di3 == dia1 else dt["y2_lim"])
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    if k1 == 0:
                        for k2, vv in enumerate(leg_sha):
                            la += [0.3]
                            lc += ["k"]
                            lx += [[x2 - 15 * dx, x2 - 2 * dx]]
                            ly1 += [[y1 + ((len(leg_cur) + k2) * 8 + 5 + 3) * dy] * 2]
                            ly2 += [[y1 + ((len(leg_cur) + k2) * 8 + 5 - 3) * dy] * 2]
                            lz += [1]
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
                y1b, y2b = dt["y2_lim"] if "y2_lim" in list(dt.keys()) else (y1, y2)
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for k, v in enumerate(leg_cur + leg_sha):
                    lc += [fig_colors[v] if v in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["right"]
                    lr += [0]
                    lt += [fig_titles[v] if v in list(fig_titles.keys()) else copy__deepcopy(v)]
                    lv += ["center"]
                    lx += [x2 - 17 * dx]
                    ly += [y1 + (k * 8 + 5) * dy]
                # trend
                for k, di3 in enumerate([dia1, dia2]):
                    if check_dict_levels(to_plot, typ, di3):
                        da = copy__deepcopy(to_plot[typ][di3])
                        coeff = da.polyfit("year", 1)["polyfit_coefficients"]
                        coeff = coeff.sel(indexers={"degree": 1}).values * 100
                        lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"]
                        lf += [14]
                        lh += ["left"]
                        lr += [0]
                        lt += ["trend = " + "{0:.1f}".format(round(float(coeff.mean()), 1)) + " (" +
                               "{0:.1f}".format(round(float(coeff.min()), 1)) + " to " +
                               "{0:.1f}".format(round(float(coeff.max()), 1)) + ") century$^{-1}$"]
                        lv += ["center"]
                        lx += [x1 + 15 * dx]
                        ly += [y2 - (k * 8 + 6) * dy]
                # left/right axis
                for di3 in [dia1, dia2]:
                    dd = "--".join([di3, typ])
                    if check_dict_levels(fig_ticks, dd, panel):
                        for k1, k2 in fig_ticks[dd][panel].items():
                            if k1 not in ["nam", "tic"]:
                                continue
                            tmp = copy__deepcopy(k2) if isinstance(k2, list) else [k2]
                            lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"] * len(tmp)
                            lf += [15] * len(tmp)
                            lh += ["right" if di3 == dia1 else "left"] * len(tmp)
                            lr += [90 if isinstance(k2, str) else 0] * len(tmp)
                            lt += [str(k3) for k3 in tmp]
                            lv += ["center"] * len(tmp)
                            if di3 == dia1:
                                lx += [x1 - (21 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                            else:
                                lx += [x2 + (22.15 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                            if isinstance(k2, str):
                                ly += [(y1 + y2) / 2] * len(tmp)
                            elif di3 == dia1:
                                ly += [k3 - 0.82 * dy for k3 in tmp]
                            else:
                                ly += [y1 + (k3 - y1b) * (y2 - y1) / (y2b - y1b) - 0.82 * dy for k3 in tmp]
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
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dia, str(nbr_y))))
        # plot
        fig_basic(plot_data[dia], list_names, 1, figure_axes[dia], fig_format, figure_name_and_path,
                  figure_panel_size[dia], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e29_mean_trend_and_feedback_plot()
