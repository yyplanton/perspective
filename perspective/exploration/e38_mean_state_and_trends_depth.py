# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#     - Ocean temperature trend along the equator
#     - D20?
#     - Surface minus depth trend in the eastern Pacific?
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

# matplotlib
from matplotlib.path import Path as matplotlib__path__Path
# numpy
from numpy import column_stack as numpy__column_stack
from numpy import meshgrid as numpy__meshgrid
from numpy import sign as numpy__sign

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.script_figures.default_arguments import default_arguments
from perspective.tools import check_dict_levels, none_to_default, print_fail, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import get_time_plot, numpy__nan
from perspective.wrapper.processors import inspect__stack, reader_netcdf
from perspective.wrapper.statistics import numpy__array, linear_regression_slope, student_confidence_interval
from perspective.wrapper.xarray_base import xarray, array_wrapper, cf_dim_to_dim, concatenate, mean_weighted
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
    # "data_diagnostics": ["d020", "sst", "top"],
    "data_diagnostics": ["sst", "top"],
    # "data_diagnostics": ["sst"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "d020": ["GODAS", "ORAS5"],
        "sst": ["GODAS", "ORAS5"],
        "top": ["GODAS", "ORAS5"],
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
        "deltat": ["equa"],
        "dzt": ["n30e"],
        "dztmax": ["equa", "n30e"],
        "sst": ["equa"],
        "top": ["equa"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "equa",
        "dzt": "n34e",
        "dztmax": "n34e",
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
        "a": "b",
        "b": "r",
        "e": "b",
        "w": "r",
        "d": "r",
        "f": "b",
        "t": "r",
        "sst--n30e___prc--n40e": "b",
        "sst--n30e___taux--n40e": "r",
        "sst--n34e___prc--n40e": "b",
        "sst--n34e___taux--n40e": "r",
    },
    # line styles
    "fig_linestyles": {
        "a": "--",
        "b": "-",
        "e": "--",
        "w": "-",
        "d": "-",
        "f": "--",
        "t": "-",
        "sst--n30e___prc--n40e": "--",
        "sst--n30e___taux--n40e": "-",
        "sst--n34e___prc--n40e": "--",
        "sst--n34e___taux--n40e": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "deltat--equad--tse2": {
            "panel_01": {
                # "lab": [str(round(k / 10, 1)) for k in range(-32, 33, 16)],
                # "lim": [-3.2, 3.2],
                # "nam": "$\\Delta$(SST - T$_{thermo}$) anomalies ($^\\circ$C)",
                # "nbr_minor": 1,
                # "tic": [round(k / 10, 1) for k in range(-32, 33, 16)],
                # "lab": [str(k) for k in range(-6, 7, 3)],
                # "lim": [-6, 6],
                # "nam": "$\\Delta$(SST - T$_{thermo}$) anomalies ($^\\circ$C)",
                # "nbr_minor": 2,
                # "tic": list(range(-6, 7, 3)),
                "lab": [str(round(k / 10, 1)) for k in range(30, 91, 15)],
                "lim": [3, 9],
                "nam": "$\\Delta$(SST - T$_{thermo}$) ($^\\circ$C)",
                "nbr_minor": 2,
                "tic": [round(k / 10, 1) for k in range(30, 91, 15)],
            },
        },
        "deltat--equaf--tse2": {
            "panel_01": {
                "lab": [str(round(k / 10, 1)) for k in range(-32, 33, 16)],
                "lim": [-3.2, 3.2],
                "nam": "$\\Delta$(SST - T$_{thermo}$) anomalies ($^\\circ$C)",
                "nbr_minor": 1,
                "tic": [round(k / 10, 1) for k in range(-32, 33, 16)],
            },
        },
        "dzt--n30ea--ave2": {
            "panel_01": {
                "lab": [str(round(k / 100, 2)) for k in list(range(0, 13, 3))],
                "lim": [0, 0.12],
                "nam": "",
                "nbr_minor": 4,
                "tic": [round(k / 100, 2) for k in range(0, 13, 3)],
            },
        },
        "dzt--n30eb--ave2": {
            "panel_01": {
                "lab": [str(round(k / 100, 2)) for k in list(range(0, 13, 3))],
                "lim": [0, 0.12],
                "nam": "",
                "nbr_minor": 4,
                "tic": [round(k / 100, 2) for k in range(0, 13, 3)],
            },
        },
        "dztmax--equaa--ave1": {
            "panel_01": {
                "lab": [str(k) for k in list(range(200, -1, -50))],
                "lim": [200, 0],
                "nam": "mean depth of max($\\partial_{z}$T) (m)",
                "nbr_minor": 4,
                "tic": list(range(200, -1, -50)),
            },
        },
        "dztmax--equab--ave1": {
            "panel_01": {
                "lab": [str(k) for k in list(range(200, -1, -50))],
                "lim": [200, 0],
                "nam": "mean depth of max($\\partial_{z}$T) (m)",
                "nbr_minor": 4,
                "tic": list(range(200, -1, -50)),
            },
        },
        "dztmax--n30e--tse1": {
            "panel_01": {
                # "lab": [str(k) for k in list(range(-30, 31, 15))],
                # "lim": [-30, 30],
                # "nam": "anomalies of depth of max($\\partial_{z}$T) (m)",
                # "nbr_minor": 2,
                # "tic": list(range(-30, 31, 15)),
                # "lab": [str(k) for k in list(range(-50, 51, 25))],
                # "lim": [-50, 50],
                # "nam": "anomalies of depth of max($\\partial_{z}$T) (m)",
                # "nbr_minor": 4,
                # "tic": list(range(-50, 51, 25)),
                "lab": [str(k) for k in list(range(115, 54, -15))],
                "lim": [115, 55],
                "nam": "depth of max($\\partial_{z}$T) (m)",
                "nbr_minor": 2,
                "tic": list(range(115, 54, -15)),
            },
        },
        "top--equa--tre": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "trend ($^\\circ$C.decade$^{-1}$)",
                "hov_c_tic": [round(k / 10, 1) for k in range(-6, 7, 3)],
            },
        },
        "depth": {
            "panel_01": {
                "lab": [str(k) for k in list(range(300, -1, -50))],
                "lim": [300, 0],
                "nam": "depth (m)",
                "nbr_minor": 4,
                "tic": list(range(300, -1, -50)),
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
    # titles
    "fig_titles": {
        # plot
        "ave": "Eq. Pacific",
        "ave1": "Thermocline depth",
        "ave2": "N3 $\\partial_{z}$T ($^\\circ$C)",
        "fbk": "atmospheric feedback",
        "tse": "Eq. Pacific time series",
        "tse1": "Thermocline depth time series",
        "tse2": "$\\Delta$T time series",
        "tre": "Eq. Pacific trend",
        **default_arguments["fig_names_reg"]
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
def e38_mean_state_and_trends_depth_plot(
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
        data_diagnostics=data_diagnostics, data_observational_datasets=data_observational_datasets)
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
    # -- vertical gradient
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            if dia != "top":
                continue
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_z = cf_dim_to_dim(da, "Z")
            # Vertical temperature gradient
            da = da.differentiate(dim_z) * -1
            # save
            put_in_dict(values_netcdf, copy__deepcopy(da.compute()), "dzt", dat)
    # -- thermocline depth (maximum gradient)
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            if dia != "dzt":
                continue
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_z = cf_dim_to_dim(da, "Z")
            # Depth of maximum vertical temperature gradient
            da = da.where(da[dim_z] > 20)
            da = da.idxmax(dim=dim_z)
            # save
            put_in_dict(values_netcdf, copy__deepcopy(da.compute()), "dztmax", dat)
    dict_processed = {}
    # -- mean
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # save
            put_in_dict(dict_processed, copy__deepcopy(da.compute()), "val", dia, dat, y1)
    # -- interannual anomalies
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            years = da[dim_t].dt.year.values
            y1, y2 = years[0], years[-1]
            # compute anomalies relative to fixed time period
            da = internanual_anomalies(da, year_b=1991, year_e=2020)
            put_in_dict(dict_processed, copy__deepcopy(da.compute()), "ano", dia, dat, y1)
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
                        if dia in ["dztmax", "top"] and reg == "equa":
                            lk = (typ, "--".join([dia, reg]), dat, yea)
                            # select region
                            da_t = da.sel(indexers={dim_x: slice(*proc_region_definition[reg]["X"])})
                            put_in_dict(dict_processed_reg, copy__deepcopy(da_t), *lk)
                            continue
                        l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                        da_o = None
                        for re2 in l2:
                            # select region
                            kw = {k2: slice(*proc_region_definition[re2][k1])
                                  for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                                  if k1 in list(proc_region_definition[re2].keys()) and k2 is not None}
                            da_t = da.sel(indexers=kw)
                            # meridional average
                            dims = "X" if dia in ["dzt", "dztmax", "top"] else ("Y" if re2 == "equa" else ("X", "Y"))
                            da_t = mean_weighted(da_t, dim=dims, skipna=True)
                            # compute region diff
                            da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                        # save
                        lk = (typ, "--".join([dia, reg]), dat, yea)
                        put_in_dict(dict_processed_reg, copy__deepcopy(da_o.compute()), *lk)
    for typ in list(dict_processed_reg.keys()):
        for dia in list(dict_processed_reg[typ].keys()):
            for dat in list(dict_processed_reg[typ][dia].keys()):
                for yea in list(dict_processed_reg[typ][dia][dat].keys()):
                    if dia != "top--equa" or \
                            not check_dict_levels(dict_processed_reg, typ, "sst--equa", dat, yea):
                        continue
                    # array
                    da_s = copy__deepcopy(dict_processed_reg[typ]["sst--equa"][dat][yea])
                    da_d = copy__deepcopy(dict_processed_reg[typ][dia][dat][yea])
                    # difference with surface temperature
                    da_s = da_s - da_d
                    # save
                    lk = ("deltat--equa", dat, yea)
                    put_in_dict(dict_processed_reg, copy__deepcopy(da_s.compute()), typ, *lk)
    # -- mean state trend
    to_plot = {}
    print("mean state trend")
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia != "top--equa":
                continue
            # concatenate across datasets
            da = ()
            for dat in list(dict_processed_reg[typ1][dia].keys()):
                list_year = sorted(list(dict_processed_reg[typ1][dia][dat].keys()))
                if len(list_year) > 1:
                    error = "ERROR: mean state trend"
                    error += "\n" + str().ljust(5), "should have only one epoch, " + str(len(list_year)) + " found"
                    print_fail(inspect__stack(), error)
                yea = list_year[0]
                # array
                da += (dict_processed_reg[typ1][dia][dat][yea],)
            da = concatenate(da, dim="dataset")
            # trend
            dim_t = cf_dim_to_dim(da, "T")
            coeff = da.polyfit(dim_t, 1)["polyfit_coefficients"]
            coeff = coeff.sel(indexers={"degree": 1}) * 1e9 * 60 * 60 * 24 * 3652.5
            # multi-dataset mean
            mean = coeff.mean("dataset")
            # agreement
            # sign of the median
            sign = xarray.where(mean > 0, 1, xarray.where(mean < 0, -1, numpy__nan))
            # does each map have the same sign as the median?
            same_sign = xarray.where(numpy__sign(coeff) == sign, 1.0, 0.0)
            # fraction of maps agreeing with the median sign
            agreement = same_sign.where(coeff.notnull()).mean(dim="dataset")
            # save
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val":
                    continue
                put_in_dict(to_plot, copy__deepcopy(mean.compute()), typ2, "tre", dia, "s", "trend")
                put_in_dict(to_plot, copy__deepcopy(agreement.compute()), typ2, "tre", dia, "h", "agreement")
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia not in ["dztmax--equa"]:
                continue
            # concatenate across datasets
            da = ()
            for dat in list(dict_processed_reg[typ1][dia].keys()):
                list_year = sorted(list(dict_processed_reg[typ1][dia][dat].keys()))
                if len(list_year) > 1:
                    error = "ERROR: mean state trend"
                    error += "\n" + str().ljust(5), "should have only one epoch, " + str(len(list_year)) + " found"
                    print_fail(inspect__stack(), error)
                yea = list_year[0]
                # array
                da += (dict_processed_reg[typ1][dia][dat][yea],)
            da = concatenate(da, dim="dataset").mean(dim="dataset")
            # first half vs. second half
            dim_t = cf_dim_to_dim(da, "T")
            # mean
            da = da.mean(dim=dim_t)
            # save
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val":
                    continue
                put_in_dict(to_plot, copy__deepcopy(da.compute()), typ2, "tre", dia, "c", "thermocline")
    # min-max
    tmp = []
    for typ in list(to_plot.keys()):
        for plt in list(to_plot[typ].keys()):
            if plt != "tre":
                continue
            for dia in list(to_plot[typ][plt].keys()):
                for sty in list(to_plot[typ][plt][dia].keys()):
                    if sty != "s":
                        continue
                    for nam, da in to_plot[typ][plt][dia][sty].items():
                        tmp += [float(da.min().values), float(da.max().values)]
    print("{0:.2f}".format(round(min(tmp), 2)).rjust(10), "{0:.2f}".format(round(max(tmp), 2)).rjust(10))
    # -- mean state change
    print("mean state thermocline")
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia not in ["dzt--n30e", "dztmax--equa"]:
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
            dia_o1, dia_o2 = str(dia) + "a", str(dia) + "b"
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val":
                    continue
                nn = "ave1" if dia == "dztmax--equa" else "ave2"
                put_in_dict(to_plot, copy__deepcopy(da_bm.compute()), typ2, nn, dia_o1, "c", yb)
                put_in_dict(to_plot, copy__deepcopy(da_em.compute()), typ2, nn, dia_o2, "c", ye)
                put_in_dict(to_plot, copy__deepcopy(da_br.compute()), typ2, nn, dia_o1, "r", yb)
                put_in_dict(to_plot, copy__deepcopy(da_er.compute()), typ2, nn, dia_o2, "r", ye)
    # min-max
    tmp = {}
    for typ in list(to_plot.keys()):
        for plt in list(to_plot[typ].keys()):
            if plt[:3] != "ave":
                continue
            for dia in list(to_plot[typ][plt].keys()):
                for sty in list(to_plot[typ][plt][dia].keys()):
                    for nam, da in to_plot[typ][plt][dia][sty].items():
                        put_in_dict(tmp, [float(da.min().values), float(da.max().values)], dia[:-1])
    for dia, tt in tmp.items():
        print(str(dia).ljust(22), "{0:.2f}".format(round(min(tt), 2)).rjust(10),
              "{0:.2f}".format(round(max(tt), 2)).rjust(10))
    # -- time series
    print("time series")
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia not in ["dztmax--n30e"]:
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
            dim_t = cf_dim_to_dim(da, "T")
            coeff = da.polyfit(dim_t, 1)["polyfit_coefficients"]
            coeff = coeff.sel(indexers={"degree": 1}).values * 1e9 * 60 * 60 * 24 * 3652.5
            c1, c2, c3 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            coeff *= 100 / da.isel(indexers={dim_t: range(12)}).mean(dim=dim_t)
            c4, c5, c6 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            print(typ1, "tse1", str(dia).ljust(15), "trend",
                  "{0:.2f}".format(round(c1, 2)) + " (" + "{0:.2f}".format(round(c2, 2)) + " to " +
                  "{0:.2f}".format(round(c3, 2)) + ") decade$^{-1}$",
                  str(int(round(c4, 0))) + " (" + str(int(round(c5, 0))) + " to " +
                  str(int(round(c6, 0))) + ") %.decade$^{-1}$")
            # rolling mean
            da = da.rolling(dim={dim_t: 12}, center=True).mean()
            # mean
            da_m = da.mean(dim="dataset", skipna=True)
            # range
            da_r = concatenate((da.min(dim="dataset"), da.max(dim="dataset")), dim="interval")
            # save
            nn = fig_titles[dia.split("--")[-1]]
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val":
                    continue
                put_in_dict(to_plot, copy__deepcopy(da_m.compute()), typ2, "tse1", dia, "c", nn)
                put_in_dict(to_plot, copy__deepcopy(da_r.compute()), typ2, "tse1", dia, "r", nn)
    # -- temperature difference at thermocline depth
    for typ1 in list(dict_processed_reg.keys()):
        if typ1 != "val":
            continue
        dt = {}
        for dia in list(dict_processed_reg[typ1].keys()):
            if dia not in ["deltat--equa", "dztmax--equa"]:
                continue
            # concatenate across datasets
            da = ()
            for dat in list(dict_processed_reg[typ1][dia].keys()):
                typ2 = "val" if dia == "dztmax--equa" else copy__deepcopy(typ1)
                if not check_dict_levels(dict_processed_reg, typ2, dia, dat):
                    continue
                list_year = sorted(list(dict_processed_reg[typ2][dia][dat].keys()))
                if len(list_year) > 1:
                    error = "ERROR: time series"
                    error += "\n" + str().ljust(5), "should have only one epoch, " + str(len(list_year)) + " found"
                    print_fail(inspect__stack(), error)
                yea = list_year[0]
                # array
                da += (dict_processed_reg[typ2][dia][dat][yea],)
            dt[dia] = concatenate(da, dim="dataset")
        # -- temperature difference at thermocline depth
        da_t = copy__deepcopy(dt["deltat--equa"])
        da_z = copy__deepcopy(dt["dztmax--equa"])
        dim_t = cf_dim_to_dim(da_t, "T")
        dim_x, dim_z = cf_dim_to_dim(da_t, "X"), cf_dim_to_dim(da_t, "Z")
        # Calculate depth layer thicknesses
        thickness = da_t[dim_z].diff(dim_z)
        # Add thickness for the first level (assuming surface boundary at 0)
        thickness = concatenate((da_t[dim_z].isel(depth=0), thickness), dim=dim_z)
        # -- delta T at thermocline depth
        nino3 = proc_region_definition["n30e"]
        lo1, lo2 = nino3["X"]
        # select nino3 region
        da_tn = da_t.sel(indexers={dim_x: slice(*nino3["X"])})
        da_zn = da_z.sel(indexers={dim_x: slice(*nino3["X"])})
        for nn in ["fixed depth (box in panel a)", "depth(t)"]:
            # create mask for depth
            if nn == "fixed depth (box in panel a)":
                # -- fixed depth (time independent)
                mask = ()
                for da in da_zn:
                    de1, de2 = da.mean(dim=dim_t).max().values, da.mean(dim=dim_t).min().values
                    # Define polygon
                    depth, lon = [de1 + 15, de1 - 15, de2 - 15, de2 + 15, de1 + 15], [lo1, lo1, lo2, lo2, lo1]
                    # Create grid of (lon, depth) coordinates
                    lon2d, depth2d = numpy__meshgrid(da_tn.lon.values, da_tn.depth.values)
                    # Create polygon
                    polygon = matplotlib__path__Path(numpy__column_stack((lon, depth)))
                    # Test which grid points are inside polygon
                    points = numpy__column_stack((lon2d.ravel(), depth2d.ravel()))
                    mask_t = polygon.contains_points(points)
                    # Reshape into (depth, lon)
                    mask_t = mask_t.reshape(depth2d.shape)
                    # Convert to xarray DataArray
                    mask += (
                        array_wrapper(mask_t, dims=(dim_z, dim_x), coords={dim_z: da_tn[dim_z], dim_x: da_tn[dim_x]}),)
                mask = concatenate(mask, dim="dataset")
            else:
                # -- thermocline depth (time dependent)
                mask = (da_tn[dim_z] >= da_zn - 15) & (da_tn[dim_z] <= da_zn + 15)
            # Apply mask
            da_region = da_tn.where(mask)
            weights = thickness.where(mask)
            # Weighted vertical average
            da_region = (da_region * weights).sum(dim=dim_z, skipna=True) / weights.sum(dim=dim_z, skipna=True)
            # Average over longitude
            da_region = da_region.mean(dim=dim_x, skipna=True)
            coeff = da_region.polyfit(dim_t, 1)["polyfit_coefficients"]
            coeff = coeff.sel(indexers={"degree": 1}).values * 1e9 * 60 * 60 * 24 * 3652.5
            c1, c2, c3 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            coeff *= 100 / da_region.isel(indexers={dim_t: range(12)}).mean(dim=dim_t)
            c4, c5, c6 = float(coeff.mean()), float(coeff.min()), float(coeff.max())
            print(typ1, "tse1", str("deltat--equa" + str(nn[0])).ljust(15), "trend",
                  "{0:.2f}".format(round(c1, 2)) + " (" + "{0:.2f}".format(round(c2, 2)) + " to " +
                  "{0:.2f}".format(round(c3, 2)) + ") decade$^{-1}$",
                  str(int(round(c4, 0))) + " (" + str(int(round(c5, 0))) + " to " +
                  str(int(round(c6, 0))) + ") %.decade$^{-1}$")
            # rolling mean
            da_region = da_region.rolling(dim={dim_t: 12}, center=True).mean()
            # mean
            da_m = da_region.mean(dim="dataset", skipna=True)
            # range
            da_r = concatenate((da_region.min(dim="dataset"), da_region.max(dim="dataset")), dim="interval")
            # save
            dia_o = "deltat--equa" + str(nn[0])
            for typ2 in list(dict_processed_reg.keys()):
                if typ2 == "val":
                    continue
                put_in_dict(to_plot, copy__deepcopy(da_m.compute()), typ2, "tse2", dia_o, "c", nn)
                put_in_dict(to_plot, copy__deepcopy(da_r.compute()), typ2, "tse2", dia_o, "r", nn)
    tmp = {}
    for typ in list(to_plot.keys()):
        for plt in list(to_plot[typ].keys()):
            if plt[:3] != "tse":
                continue
            for dia in list(to_plot[typ][plt].keys()):
                for sty in list(to_plot[typ][plt][dia].keys()):
                    for nam, da in to_plot[typ][plt][dia][sty].items():
                        put_in_dict(tmp, [float(da.min().values), float(da.max().values)], dia[:-1])
    for dia, tt in tmp.items():
        print(dia.ljust(15), "{0:.2f}".format(round(min(tt), 2)).rjust(10),
              "{0:.2f}".format(round(max(tt), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: xz plot
    group, panel = "mean_01", "panel_01"
    print("xz plot", group, panel)
    for typ in list(to_plot.keys()):
        for ii, plt in enumerate(list(to_plot[typ].keys())):
            if plt != "tre":
                continue
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(plt)
            tuple_k = (typ, grp, pan)
            list_dia = list(to_plot[typ][plt].keys())
            print(typ, plt, list_dia, tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_", "z_"], ["longitude", "depth", str(list_dia[0]) + "--" + str(plt)]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
                        k3 = str(vv) + str(k1) if vv != "z_" else copy__deepcopy(k1)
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
            put_in_dict(plot_data, fig_titles[plt], *tuple_k + ("title_row",))
            # -- hovmoeller
            da_s = to_plot[typ][plt][list_dia[0]]["s"]["trend"]
            leg = "right"
            plot_type = "hov"
            put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
            put_in_dict(plot_data, copy__deepcopy(leg), *tuple_k + ("legend_position",))
            # hatching
            da_h = to_plot[typ][plt][list_dia[0]]["h"]["agreement"]
            put_in_dict(plot_data, copy__deepcopy(da_h), *tuple_k + (str(plot_type) + "_h",))
            density = 3
            kwargs_h = {"hatches": [density * "/"], "levels": [0.0, 0.8]}
            put_in_dict(plot_data, kwargs_h, *tuple_k + ("kwargs_h",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            if isinstance(do_legend, bool) and do_legend and \
                    check_dict_levels(to_plot, typ, plt, list_dia[1], "c", "thermocline"):
                da = copy__deepcopy(to_plot[typ][plt][list_dia[1]]["c"]["thermocline"])
                # thermocline depth
                lc += ["k"]
                ls += ["-"]
                lw += [2]
                lx += [da["lon"].values]
                ly += [da.values]
                lz += [10]
                # box
                nino3 = proc_region_definition["n30e"]
                dim_x = cf_dim_to_dim(da, "X")
                dz = da.sel(indexers={dim_x: slice(*nino3["X"])})
                lc += ["k"] * 4
                ls += ["--"] * 4
                lw += [2] * 4
                lx += [[nino3["X"][0], nino3["X"][0]], [nino3["X"][0], nino3["X"][1]], [nino3["X"][0], nino3["X"][1]],
                       [nino3["X"][1], nino3["X"][1]]]
                ly += [[dz.max().values - 15, dz.max().values + 15], [dz.max().values + 15, dz.min().values + 15],
                       [dz.max().values - 15, dz.min().values - 15], [dz.min().values - 15, dz.min().values + 15]]
                lz += [10] * 4
            plot_type = "cur"
            if len(lx) > 0 and len(lx) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
    # panel 01: curves
    group, panel = "mean_01", "panel_01"
    print("panels", group, panel)
    for typ in list(to_plot.keys()):
        for ii, plt in enumerate(list(to_plot[typ].keys())):
            if plt == "tre":
                continue
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(plt)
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
            l1, l2 = ["x_", "y_"], ["year" if plt[:3] == "tse" else "longitude", str(list_dia[0]) + "--" + str(plt)]
            if plt == "ave2":
                l2 = [str(list_dia[0]) + "--" + str(plt), "depth"]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)) or \
                                (k3 in ["y_lab", "y2_lab", "y_nam", "y2_nam"] and plt == "fbk"):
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
            put_in_dict(plot_data, fig_titles[plt], *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            leg_co, leg_ls = [], []
            leg_cc, leg_nn, leg_ss = [], [], []
            sty = "c"
            for dia in list_dia:
                if check_dict_levels(to_plot, typ, plt, dia, sty):
                    for nn, da in to_plot[typ][plt][dia][sty].items():
                        cc = dia[-1] if plt[:3] in ["ave", "tse"] else copy__deepcopy(dia)
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[cc] if cc in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        if plt == "ave2":
                            lx += [da.values]
                            ly += [da["depth"].values]
                        else:
                            print(dia, nn, da.shape, da.dims)
                            lx += [get_time_plot(da["time"].to_index()) if plt[:3] == "tse" else da["lon"].values]
                            ly += [da.values]
                        lz += [4]
                        leg_cc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        leg_nn += [nn]
                        leg_ss += [fig_linestyles[cc] if cc in list(fig_linestyles.keys()) else ":"]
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
            # -- shading
            la, lc, lx1, lx2, ly1, ly2, lz = [], [], [], [], [], [], []
            sty = "r"
            for dia in list_dia:
                if check_dict_levels(to_plot, typ, plt, dia, sty):
                    for nn, da in to_plot[typ][plt][dia][sty].items():
                        cc = dia[-1] if plt[:3] in ["ave", "tse"] else copy__deepcopy(dia)
                        la += [0.3]
                        lc += [fig_colors[cc] if cc in list(fig_colors.keys()) else "cyan"]
                        if plt == "ave2":
                            lx1 += [da.min(dim="interval", skipna=True).values]
                            lx2 += [da.max(dim="interval", skipna=True).values]
                            ly1 += [da["depth"].values]
                        else:
                            lx1 += [get_time_plot(da["time"].to_index()) if plt[:3] == "tse" else da["lon"].values]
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
                if plt == "ave2":
                    lx1 += [[x2 - 15 * dx] * 2]
                    lx2 += [[x2 - 2 * dx] * 2]
                    ly1 += [[y1 + ((len(leg_ls) + kk) * 8 + 5 + 3) * dy, y1 + ((len(leg_ls) + kk) * 8 + 5 - 3) * dy]]
                else:
                    lx1 += [[x2 - 15 * dx, x2 - 2 * dx]]
                    ly1 += [[y1 + ((len(leg_ls) + kk) * 8 + 5 + 3) * dy] * 2]
                    ly2 += [[y1 + ((len(leg_ls) + kk) * 8 + 5 - 3) * dy] * 2]
                lz += [1]
            plot_type = "sha"
            if len(lx1) > 0 and len(lx1) == len(ly1) and (len(lx1) == len(lx2) or len(lx1) == len(ly2)):
                put_in_dict(plot_data, copy__deepcopy(la), *tuple_k + (str(plot_type) + "_a",))
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(lx1), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(lx2), *tuple_k + (str(plot_type) + "_x2",))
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
                lc += ["k"]
                lf += [15]
                lh += ["right"]
                lr += [0]
                lt += ["95% CI" if plt[:3] == "ave" else "obs. range"]
                lv += ["center"]
                lx += [x2 - 17 * dx]
                ly += [y1 + 5 * dy]
                # legend
                for kk, (cc, nn) in enumerate(zip(leg_cc, leg_nn)):
                    lc += [cc]
                    lf += [15]
                    lh += ["right" if plt == "ave2" else "left"]
                    lr += [0]
                    lt += [nn]
                    lv += ["center"]
                    if plt == "ave1":
                        lx += [160 if kk == 0 else 160]
                        ly += [y1 + 30 * dy if kk == 0 else y1 + 5 * dy]
                    elif plt == "ave2":
                        lx += [x2 - 50 * dx if kk == 0 else x2 - 2 * dx]
                        ly += [90 if kk == 0 else 140]
                    elif plt == "tse1":
                        lx += [1983 if kk == 0 else 1983]
                        ly += [y2 - 5 * dy if kk == 0 else y2 - 5 * dy]
                    elif plt == "tse2":
                        # lx += [1983 if kk == 0 else 1983]
                        # ly += [y2 - 5 * dy if kk == 0 else y2 - 15 * dy]
                        lx += [2000 if kk == 0 else 2000]
                        ly += [y1 + 30 * dy if kk == 0 else y2 - 5 * dy]
                # # left/right axis
                # for kk, di3 in enumerate(list_dia):
                #     dd = "--".join([di3, typ])
                #     if check_dict_levels(fig_ticks, nbr_y, dd, panel):
                #         for k1, k2 in fig_ticks[nbr_y][dd][panel].items():
                #             if k1 not in ["nam", "tic"]:
                #                 continue
                #             tmp = copy__deepcopy(k2) if isinstance(k2, list) else [k2]
                #             lc += [fig_colors[di3] if di3 in list(fig_colors.keys()) else "cyan"] * len(tmp)
                #             lf += [15] * len(tmp)
                #             lh += ["right" if kk == 0 else "left"] * len(tmp)
                #             lr += [90 if isinstance(k2, str) else 0] * len(tmp)
                #             lt += [str(k3) for k3 in tmp]
                #             lv += ["center"] * len(tmp)
                #             if kk == 0:
                #                 lx += [x1 - (21 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                #             else:
                #                 lx += [x2 + (22.15 if isinstance(k2, str) else 4.25) * dx] * len(tmp)
                #             if isinstance(k2, str):
                #                 ly += [(y1 + y2) / 2] * len(tmp)
                #             elif kk == 0:
                #                 ly += [k3 - 0.82 * dy for k3 in tmp]
                #             else:
                #                 ly += [y1 + (k3 - y1b) * (y2 - y1) / (y2b - y1b) - 0.82 * dy for k3 in tmp]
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
    for kk in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[kk].keys())
        # path to output figure
        figure_name_and_path = os__path__join(
            figure_directory, figure_name + "_".join(("", kk, proc_region["sst"][-1])))
        # plot
        fig_basic(plot_data[kk], list_names, 1, figure_axes[kk], fig_format, figure_name_and_path,
                  figure_panel_size[kk], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e38_mean_state_and_trends_depth_plot()
