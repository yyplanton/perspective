# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Time series of monthly correlations (cum wind-tilt, cum wind-eep hc, hc-sst, sst-nhf)
#      - Time series of monthly feedback (cum wind-tilt, cum wind-eep hc, hc-sst)
# Taux anomalies are cumulated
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
from numpy import arange as numpy__arange

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import correlation_pearson, linear_regression_slope
from perspective.wrapper.xarray_base import cf_dim_to_dim, mean_weighted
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
    "data_diagnostics": ["sozotaux", "t300", "sosstsst", "sohefldo"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "d020": ["ORAS5"],
        "sohefldo": ["ORAS5"],
        "sossheig": ["ORAS5"],
        "sosstsst": ["ORAS5"],
        "sozotaux": ["ORAS5"],
        "t300": ["ORAS5"],
    },
    #
    # -- Data processing
    #
    # splice time series: int (must be multiple of 12)
    "proc_sp": 24,
    # select year
    "proc_ye": {
        "nino_mod": [1976, 1977, 1979, 1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1972, 1982, 1997, 2015, 2026],
    },
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "gxe1": {"X": (180, 270), "Y": (-5, 5)},
        "gxw1": {"X": (120, 180), "Y": (-5, 5)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "d020": ["peqe", "grx1"],  # ["n30e", "n34e", "peqe", "tilt"],
        "sohefldo": ["n30e", "n34e", "n40e"],
        "sossheig": ["peqe", "grx1"],  # ["n30e", "n34e", "peqe", "tilt"],
        "sosstsst": ["n34e"],
        "sozotaux": ["n40e"],  # ["peqw"],
        "t300": ["peqe", "grx1"],  # ["n30e", "n34e", "peqe", "tilt"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "pequ",
        "sohefldo": "n34e",
        "sossheig": "pequ",
        "sosstsst": "n34e",
        "sozotaux": "pequ",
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
        "panel_01": {"x_delt": 4, "x_size": 13, "y_delt": 1, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "sohefldo--det--n30e--1": "b",
        "sohefldo--det--n34e--1": "r",
        "sohefldo--det--n40e--1": "g",
        "sozotaux--det--n40e--1": "b",
        "sozotaux--det--n40e--2": "g",
        "sozotaux--det--n40e--3": "r",
        "sozotaux--det--n40e--4": "orchid",
        "sozotaux--det--n40e--5": "goldenrod",
        "sozotaux--det--pequ--1": "orchid",
        "sozotaux--det--pequ--2": "goldenrod",
        "sozotaux--det--pequ--3": "b",
        "sozotaux--det--pequ--4": "r",
        "sozotaux--det--pequ--5": "g",
        "sozotaux--det--peqw--1": "orchid",
        "sozotaux--det--peqw--2": "goldenrod",
        "sozotaux--det--peqw--3": "b",
        "sozotaux--det--peqw--4": "r",
        "sozotaux--det--peqw--5": "g",
        "sozotaux--det--ptau--1": "b",
        "sozotaux--det--ptau--2": "g",
        "sozotaux--det--ptau--3": "r",
        "sozotaux--det--ptau--4": "orchid",
        "sozotaux--det--ptau--5": "goldenrod",
        "t300--det--grx1--1": "r",
        "t300--det--n30e--1": "goldenrod",
        "t300--det--n34e--1": "b",
        "t300--det--peqe--1": "g",
        "t300--det--tilt--1": "r",
    },
    # line styles
    "fig_linestyles": {
        "sohefldo--det--n30e--1": "--",
        "sohefldo--det--n34e--1": "-",
        "sohefldo--det--n40e--1": "-.",
        # "sozotaux--det--n40e--1": "--",
        # "sozotaux--det--n40e--2": "--",
        # "sozotaux--det--n40e--3": "--",
        # "sozotaux--det--n40e--4": "--",
        # "sozotaux--det--n40e--5": "--",
        "sozotaux--det--n40e--1": "-",
        "sozotaux--det--n40e--2": "-",
        "sozotaux--det--n40e--3": "-",
        "sozotaux--det--n40e--4": "-",
        "sozotaux--det--n40e--5": "-",
        "sozotaux--det--pequ--1": "--",
        "sozotaux--det--pequ--2": "--",
        "sozotaux--det--pequ--3": "--",
        "sozotaux--det--pequ--4": "--",
        "sozotaux--det--pequ--5": "--",
        "sozotaux--det--peqw--1": "-",
        "sozotaux--det--peqw--2": "-",
        "sozotaux--det--peqw--3": "-",
        "sozotaux--det--peqw--4": "-",
        "sozotaux--det--peqw--5": "-",
        # "sozotaux--det--peqw--3": "--",
        # "sozotaux--det--peqw--4": "-",
        # "sozotaux--det--peqw--5": "-.",
        "sozotaux--det--ptau--1": "-",
        "sozotaux--det--ptau--2": "-",
        "sozotaux--det--ptau--3": "-",
        "sozotaux--det--ptau--4": "-",
        "sozotaux--det--ptau--5": "-",
        "t300--det--grx1--1": "-",
        "t300--det--n30e--1": ":",
        "t300--det--n34e--1": "-.",
        "t300--det--peqe--1": "--",
        "t300--det--tilt--1": "-",
    },
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "hc-sst": {
            "panel_01": {
                "lim": [0.2, 0.6],
                "nam": "slope of regression",
                "tic": [round(k / 100, 2) for k in range(20, 61, 10)],
            },
        },
        "sst-nhf": {
            "panel_01": {
                "lim": [0.2, 1.2],
                "nam": "slope of regression",
                "tic": [round(k / 100, 2) for k in range(20, 121, 25)],
            },
        },
        "tx-hc": {
            "panel_01": {
                "lim": [0.9, 1.9],
                "nam": "slope of regression",
                "tic": [round(k / 100, 2) for k in range(90, 191, 25)],
            },
        },
        "tx-hc--grx1": {
            "panel_01": {
                "lim": [0.6, 1.4],
                "nam": "slope of regression",
                "tic": [round(k / 100, 2) for k in range(60, 141, 20)],
            },
        },
        "tx-hc--peqe": {
            "panel_01": {
                "lim": [0.2, 1.0],
                "nam": "slope of regression",
                "tic": [round(k / 100, 2) for k in range(20, 101, 20)],
            },
        },
        "tx-hc--tilt": {
            "panel_01": {
                "lim": [0.4, 2.0],
                "nam": "slope of regression",
                "tic": [round(k / 100, 2) for k in range(40, 201, 40)],
            },
        },
        "correlation": {
            "panel_01": {
                # "lim": [-1, 1],
                # "nam": "correlation",
                # "tic": [round(k / 10, 1) for k in range(-10, 11, 5)],
                "lim": [0.4, 1.0],
                "nam": "correlation",
                "tic": [round(k / 100, 2) for k in range(40, 101, 15)],  # [round(k / 10, 1) for k in range(2, 11, 2)],
            },
        },
        "month": {
            "panel_01": {
                "lab": [str(k2) + "$_{ " + str(((k1 + 1) // 12) - 1) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 2)
                        if k1 % 2 == 0],
                "lim": [6, 18],  # 18-jun 19-jul 20-aug 21-sep 22-oct 23-nov 24-dec
                "nam": "",
                "nbr_minor": 1,
                "tic": list(range(1, 25, 2)),
            },
        },
    },
    # titles
    "fig_titles": {
        # feedback
        "r": "correlation",
        "s": "feedback",
        "hc-sst": "HC-SST feedback",
        "sst-nhf": "SST-NHF feedback (x-1)",
        "tx-hc": "Taux-HC feedback",
        "tx-hc--grx1": "Taux-HC(East-West) feedback",
        "tx-hc--n30e": "Taux-HC(N3) feedback",
        "tx-hc--n34e": "Taux-HC(N3.4) feedback",
        "tx-hc--peqe": "Taux-HC(East) feedback",
        "tx-hc--tilt": "Taux-HC(East-West) feedback",
        # regions
        "grx1": "East minus West EP",
        "n30e": "Nino3",
        "n34e": "Nino3.4",
        "n40e": "Nino4",
        "peqe": "East EP [5S/N - 80-155$^\circ$W]",
        "pequ": "EP [5S/N - 120$^\circ$E-80$^\circ$W]",
        "peqw": "West EP [5S/N - 120$^\circ$E-155$^\circ$W]",
        "ptau": "West EP [5S/N - 135$^\circ$E-135$^\circ$W]",
        "tilt": "East minus West EP",
        # variables
        "sohefldo--det--n30e--1": "N3 NHFA",
        "sohefldo--det--n34e--1": "N3.4 NHFA",
        "sohefldo--det--n40e--1": "N4 NHFA",
        "sohefldo--det--peqe--1": "East NHFA",
        "sosstsst--det--n30e--1": "N3 SSTA",
        "sosstsst--det--n34e--1": "N3.4 SSTA",
        "sosstsst--det--peqe--1": "East SSTA",
        "sosstsst--rel--n30e--1": "N3 rSSTA",
        "sosstsst--rel--n34e--1": "N3.4 rSSTA",
        "sosstsst--rel--peqe--1": "East rSSTA",
        "sozotaux--det--n40e--1": "N4 1-month",
        "sozotaux--det--n40e--2": "N4 2-month",
        "sozotaux--det--n40e--3": "N4 3-month",
        "sozotaux--det--n40e--4": "N4 4-month",
        "sozotaux--det--n40e--5": "N4 5-month",
        "sozotaux--det--pequ--1": "EP 1-month",
        "sozotaux--det--pequ--2": "EP 2-month",
        "sozotaux--det--pequ--3": "EP 3-month",
        "sozotaux--det--pequ--4": "EP 4-month",
        "sozotaux--det--pequ--5": "EP 5-month",
        "sozotaux--det--peqw--1": "West 1-month",
        "sozotaux--det--peqw--2": "West 2-month",
        "sozotaux--det--peqw--3": "West 3-month",
        "sozotaux--det--peqw--4": "West 4-month",
        "sozotaux--det--peqw--5": "West 5-month",
        "sozotaux--det--ptau--1": "West 1-month",
        "sozotaux--det--ptau--2": "West 2-month",
        "sozotaux--det--ptau--3": "West 3-month",
        "sozotaux--det--ptau--4": "West 4-month",
        "sozotaux--det--ptau--5": "West 5-month",
        "t300--det--grx1--1": "East-West T300A",
        "t300--det--n30e--1": "N3 T300A",
        "t300--det--n34e--1": "N3.4 T300A",
        "t300--det--peqe--1": "East T300A",
        "t300--det--tilt--1": "East-West T300A",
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
def e14_monthly_feedback_plot(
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
    #
    # -- Processing
    #
    # -- interannual anomalies
    dict_anom_norm = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # anomalies
            da = internanual_anomalies(da)
            # select region
            reg = proc_region_norm[dia]
            kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition[reg].keys())}
            da_n = da.sel(indexers=kw)
            # horizontal average
            da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
            # detrend
            da, da_n = detrend(da, dim=dim_t), detrend(da_n, dim=dim_t)
            # normalize
            da /= da_n.std(dim=dim_t)
            # save
            put_in_dict(dict_anom_norm, copy__deepcopy(da), dat, "--".join([dia, "det"]))
    # for dia in list(values_netcdf.keys()):
    #     if dia != "sosstsst":
    #         continue
    #     for dat in list(values_netcdf[dia].keys()):
    #         # array
    #         da1 = copy__deepcopy(values_netcdf[dia][dat])
    #         # dimensions
    #         dim_t = cf_dim_to_dim(da1, "T")
    #         dim_x, dim_y = cf_dim_to_dim(da1, "X"), cf_dim_to_dim(da1, "Y")
    #         # anomalies
    #         da1 = internanual_anomalies(da1)
    #         # compute rSST
    #         reg = "tron"
    #         kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
    #               if k1 in list(proc_region_definition[reg].keys())}
    #         da_tr = da1.sel(indexers=kw)
    #         da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
    #         da2 = copy__deepcopy(da1) - da_tr
    #         # select region
    #         reg = proc_region_norm[dia]
    #         kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
    #               if k1 in list(proc_region_definition[reg].keys())}
    #         da_n2 = da2.sel(indexers=kw)
    #         # horizontal average
    #         da_n2 = mean_weighted(da_n2, dim=("X", "Y"), skipna=True)
    #         # normalize
    #         da2 /= da_n2.std(dim=dim_t)
    #         put_in_dict(dict_anom_norm, copy__deepcopy(da2), dat, "--".join([dia, "rel"]))
    dict_anom_norm_reg = {}
    for dat in list(dict_anom_norm.keys()):
        for dia in list(dict_anom_norm[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom_norm[dat][dia])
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
                put_in_dict(dict_anom_norm_reg, copy__deepcopy(da_o), dat, dia, reg)
    # -- cumulative
    dict_anom_norm_reg_cum = {}
    for dat in list(dict_anom_norm_reg.keys()):
        for dia in list(dict_anom_norm_reg[dat].keys()):
            for reg in list(dict_anom_norm_reg[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_anom_norm_reg[dat][dia][reg])
                # dimensions
                dim_t = cf_dim_to_dim(da, "T")
                # cumulative
                list_nbr = list(range(1, 4, 1)) if "sozotaux" in dia else [1]
                # list_nbr = list(range(3, 6, 1)) if "sozotaux" in dia else [1]
                for nbr in list_nbr:
                    da_o = da.rolling(**{dim_t: nbr}).mean() if nbr > 0 else copy__deepcopy(da)
                    # save
                    put_in_dict(dict_anom_norm_reg_cum, copy__deepcopy(da_o),
                                dat, "--".join([dia, reg, str(nbr)]))
    # -- splice time series
    dict_spliced = {}
    for dat in list(dict_anom_norm_reg_cum.keys()):
        for dia in list(dict_anom_norm_reg_cum[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom_norm_reg_cum[dat][dia])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # -- 1. extend time axis to December of the final year
            # time array
            time = da[dim_t]
            # extract year/month from the original time coordinate
            years, months = time.dt.year.values, time.dt.month.values
            # get start values
            start_year, start_month, start_day = years[0], months[0], time.dt.day.values[0]
            # end year
            end_year = years[-1]
            # explicitly construct every year-month combination
            full_periods = pandas.period_range(
                start=f"{start_year}-{start_month:02d}", end=f"{end_year}-12", freq="M")
            # convert PeriodIndex to timestamps: use the same day-of-month as the original data
            full_time = pandas.DatetimeIndex(
                [pandas.Timestamp(year=p.year, month=p.month, day=start_day) for p in full_periods])
            # set normalized axis to original data
            original_time = pandas.DatetimeIndex(
                [pandas.Timestamp(year=y, month=m, day=start_day) for y, m in zip(years, months)])
            da_full = da.assign_coords({dim_t: original_time})
            # add missing months as NaN
            da_full = da_full.reindex({dim_t: full_time})
            # -- 2. construct n-month rolling windows
            da_o = da_full.rolling(**{dim_t: proc_sp}, min_periods=proc_sp).construct("month")
            # -- 3. keep December endpoints
            da_o = da_o.sel({dim_t: da_o[dim_t].dt.month == 12})
            # -- 4. replace time with the corresponding year
            da_o = da_o.assign_coords(year=da_o[dim_t].dt.year, month=numpy__arange(1, proc_sp + 1))
            da_o = da_o.swap_dims({dim_t: "year"}).drop_vars(dim_t).transpose("year", "month", ...)
            # -- 5. select el nino
            # da_o = da_o.sel(indexers={"year": sorted(proc_ye["nino_ext"] + proc_ye["nino_mod"])})
            # save
            put_in_dict(dict_spliced, copy__deepcopy(da_o), dat, dia)
    # -- regression
    feedback = {}
    for dat in list(dict_spliced.keys()):
        for dia_x in list(dict_spliced[dat].keys()):
            if not("sosstsst" in dia_x or "sozotaux" in dia_x or "t300" in dia_x):
                continue
            for dia_y in list(dict_spliced[dat].keys()):
                if not (("sosstsst" in dia_x and "sohefldo" in dia_y) or
                        ("sozotaux" in dia_x and "t300" in dia_y) or
                        ("t300" in dia_x and "sosstsst" in dia_y)):
                    continue
                # arrays
                da_x, da_y = copy__deepcopy(dict_spliced[dat][dia_x]), copy__deepcopy(dict_spliced[dat][dia_y])
                valid = da_x.notnull() & da_y.notnull()
                da_x, da_y = da_x.where(valid), da_y.where(valid)
                # correlation
                corr = correlation_pearson(da_x, da_y, dim="year")
                # slope (feedback)
                slop = linear_regression_slope(da_x, da_y, dim="year")
                # save
                dia_o = "unknown"
                if "sosstsst" in dia_x and "sohefldo" in dia_y:
                    dia_o = "sst-nhf"
                elif "sozotaux" in dia_x and "t300" in dia_y:
                    dia_o = "tx-hc--" + str(dia_y.split("--")[2])
                elif "t300" in dia_x and "sosstsst" in dia_y:
                    dia_o = "hc-sst"
                put_in_dict(feedback, copy__deepcopy(corr), dat, dia_o, "r", "___".join([dia_x, dia_y]))
                put_in_dict(feedback, copy__deepcopy(slop), dat, dia_o, "s", "___".join([dia_x, dia_y]))
    # min-max
    for dat in list(feedback.keys()):
        list_dia = sorted(list(feedback[dat].keys()), key=lambda s: s.lower())
        for dia in list_dia:
            if "s" in list(feedback[dat][dia].keys()):
                tt = []
                for da in feedback[dat][dia]["s"].values():
                    tt += da.values.tolist()
                if len(tt) > 0:
                    print(dat.ljust(10), dia.ljust(22), "{0:.2f}".format(round(min(tt), 2)).rjust(10),
                          "{0:.2f}".format(round(max(tt), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    panel = "panel_01"
    print("time series", panel)
    for dat in list(feedback.keys()):
        list_dia = list(feedback[dat].keys())
        for ii, dia in enumerate(list_dia):
            list_fbk = sorted(list(feedback[dat][dia].keys()), key=lambda s: s.lower())
            for jj, fbk in enumerate(list_fbk):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = copy__deepcopy(dia)
                tuple_k = (dat, grp, pan)
                print(dat.ljust(10), dia.ljust(22), fbk, tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], ["month", "correlation" if fbk == "r" else dia]
                for vv, d1 in zip(l1, l2):
                    if check_dict_levels(fig_ticks, d1, panel):
                        for k1, k2 in fig_ticks[d1][panel].items():
                            k3 = str(vv) + str(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
                            if k3 == "x_nam" and dia != list_dia[-1]:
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
                    val = fig_titles[fbk] if fbk in list(fig_titles.keys()) else copy__deepcopy(fbk)
                    put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                if jj == 0:
                    val = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                # -- curve
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                list_leg = []
                for var, da in feedback[dat][dia][fbk].items():
                    leg = "unknown"
                    if dia.split("--")[0] in ["hc-sst", "tx-hc"]:
                        leg = var.split("___")[0]
                    elif dia in ["sst-nhf"]:
                        leg = var.split("___")[-1]
                    list_leg.append(leg)
                    lc += [fig_colors[leg] if leg in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[leg] if leg in list(fig_linestyles.keys()) else ":"]
                    lw += [2]
                    lx += [da["month"].values]
                    ly += [da.values * (-1 if dia == "sst-nhf" else 1)]
                    lz += [2]
                list_leg = list(reversed(sorted(list(set(list_leg)), key=lambda s: s.lower())))
                add = 50 if dia == "tx-hc" and fbk == "s" else (
                    90 if dia in ["sst-nhf", "tx-hc--grx1", "tx-hc--peqe"] else 0)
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
                    for kk, leg in enumerate(list_leg):
                        lc += [fig_colors[leg] if leg in list(fig_colors.keys()) else "cyan"]
                        ls += [fig_linestyles[leg] if leg in list(fig_linestyles.keys()) else ":"]
                        lw += [2]
                        lx += [[x1 + (2 + add) * dx, x1 + (10 + add) * dx]]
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
                # -- text
                lc, lf, lh, lt, lv, lx, ly = [], [], [], [], [], [], []
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # legend
                    for kk, leg in enumerate(list_leg):
                        lc += [fig_colors[leg] if leg in list(fig_colors.keys()) else "cyan"]
                        lf += [15]
                        lh += ["left"]
                        lt += [fig_titles[leg] if leg in list(fig_titles.keys()) else leg]
                        lv += ["center"]
                        lx += [x1 + (12 + add) * dx]
                        ly += [y1 + (kk * 8 + 5) * dy]
                        lz += [1]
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
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dat)))
        # plot
        fig_basic(plot_data[dat], list_names, 1, figure_axes[dat], fig_format, figure_name_and_path,
                  figure_panel_size[dat], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e14_monthly_feedback_plot()
