# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Scatterplot of 2026 vs. 1972, 1982, 1997, 2015
# Anomalies are normalized using a given box for all regions
# Can TauxA explain HCA?
# Tendencies of anomalies (time derivative) are plotted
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
from numpy import isnan as numpy__isnan

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import correlation_pearson, linear_regression, numpy__array
from perspective.wrapper.xarray_base import align, cf_dim_to_dim, mean_weighted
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
    "data_diagnostics": ["sozotaux", "t300", "d020", "sossheig"],
    # "data_diagnostics": ["sozotaux", "t300"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "d020": ["ORAS5"],
        "sossheig": ["ORAS5"],
        "sosstsst": ["ORAS5"],
        "sozotaux": ["ORAS5"],
        "t300": ["ORAS5"],
    },
    #
    # -- Data processing
    #
    # splice time series: int (must be multiple of 12)
    "proc_sp": 12,
    # select year
    "proc_ye": {
        "nino_mod": [1976, 1977, 1979, 1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1972, 1982, 1997, 2015, 2026],
    },
    #
    # -- Figure
    #
    # figure format: eps, pdf, png, svg
    "fig_format": "pdf",
    # size of each panel
    "fig_panel_size": {
        "frac": {"x": 0.5, "y": 0.5},
        "panel_01": {"x_delt": 3, "x_size": 8, "y_delt": 4, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "1972": "green",
        "1982": "b",
        "1997": "peru",
        "2015": "darkorchid",
        "2026": "r",
        "other": "pink",
    },
    # line styles
    "fig_linestyles": {
        "1972": "-.",
        "1982": ":",
        "1997": "--",
        "2015": "-.",
        "2026": "-",
        "other": "-",
    },
    # markers
    "fig_markers": {
        "1972": "D",
        "1982": "D",
        "1997": "D",
        "2015": "D",
        "2026": "D",
        "other": "P",
    },
    # ticks
    "fig_ticks": {
        "d020--det--peqe": {
            "panel_01": {
                "lim": [-7, 7],
                "nam": "East EP D20A",
                "tic": [round(k / 10, 1) for k in range(-70, 71, 35)],
            },
        },
        "d020--det--tilt": {
            "panel_01": {
                "lim": [-12, 12],
                "nam": "East-West D20A",
                "tic": list(range(-12, 13, 6)),
            },
        },
        "sossheig--det--peqe": {
            "panel_01": {
                "lim": [-8, 8],
                "nam": "East EP SSHA",
                "tic": list(range(-8, 9, 4)),
            },
        },
        "sossheig--det--tilt": {
            "panel_01": {
                "lim": [-12, 12],
                "nam": "East-West SSHA",
                "tic": list(range(-12, 13, 6)),
            },
        },
        "sozotaux--det--pequ": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "EP TauxA",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--peqw": {
            "panel_01": {
                "lim": [-6, 6],
                "nam": "West EP TauxA",
                "tic": list(range(-6, 7, 3)),
            },
        },
        "t300--det--peqe": {
            "panel_01": {
                "lim": [-9, 9],
                "nam": "East EP T300A",
                "tic": [round(k / 10, 1) for k in range(-90, 91, 45)],
            },
        },
        "t300--det--tilt": {
            "panel_01": {
                "lim": [-14, 14],
                "nam": "East-West T300A",
                "tic": list(range(-14, 15, 7)),
            },
        },
        "month": {
            "panel_01": {
                "lab": [str(k2) + "$_{ "+ str(((k1 + 1) // 12) - 1) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 2)
                        if k1 % 3 == 0],
                "lim": [7, 25],
                "nam": "",
                "nbr_minor": 2,
                "tic": list(range(1, 25, 3)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "other": "mod. El Nino",
        # variables
        "d020--det--peqe": "det. East EP D20A\nref. EP",
        "d020--det--tilt": "det. East-West EP D20A\nref. EP",
        "sossheig--det--peqe": "det. East EP SSHA\nref. EP",
        "sossheig--det--tilt": "det. East-West EP SSHA\nref. EP",
        "sozotaux--det--pequ": "det. EP TauxA\nref. EP",
        "sozotaux--det--peqw": "det. West EP TauxA\nref. EP",
        "t300--det--peqe": "det. East EP T300A\nref. EP",
        "t300--det--tilt": "det. East-West EP T300A\nref. EP",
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
def e09_scatter_anomalies_norm_tendency_plot(
        data_diagnostics: list = None,
        data_observational_datasets: dict = None,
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
    region_definition = {
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}}
    region = {
        "d020": ["pequ", "peqe", "tilt"],
        "sossheig": ["pequ", "peqe", "tilt"],
        "sosstsst": ["pequ", "n34e"],
        "sozotaux": ["pequ", "peqw"],
        "t300": ["pequ", "peqe", "tilt"],
    }
    region_reference = {"d020": "pequ", "sossheig": "pequ", "sosstsst": "n34e", "sozotaux": "pequ", "t300": "pequ"}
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
            reg = region_reference[dia]
            kw = {k2: slice(*region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(region_definition[reg].keys())}
            da_n = da.sel(indexers=kw)
            # horizontal average
            da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
            # detrend
            da, da_n = detrend(da, dim=dim_t), detrend(da_n, dim=dim_t)
            # normalize
            da /= da_n.std(dim=dim_t)
            # save
            put_in_dict(dict_anom_norm, copy__deepcopy(da), dat, "--".join([dia, "det"]))
    for dia in list(values_netcdf.keys()):
        if dia != "sosstsst":
            continue
        for dat in list(values_netcdf[dia].keys()):
            # array
            da1 = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da1, "T")
            dim_x, dim_y = cf_dim_to_dim(da1, "X"), cf_dim_to_dim(da1, "Y")
            # anomalies
            da1 = internanual_anomalies(da1)
            # compute rSST
            reg = "tron"
            kw = {k2: slice(*region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(region_definition[reg].keys())}
            da_tr = da1.sel(indexers=kw)
            da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
            da2 = copy__deepcopy(da1) - da_tr
            # select region
            reg = region_reference[dia]
            kw = {k2: slice(*region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(region_definition[reg].keys())}
            da_n1, da_n2 = da1.sel(indexers=kw), da2.sel(indexers=kw)
            # horizontal average
            da_n1 = mean_weighted(da_n1, dim=("X", "Y"), skipna=True)
            da_n2 = mean_weighted(da_n2, dim=("X", "Y"), skipna=True)
            # normalize
            da2 /= da_n2.std(dim=dim_t)
            put_in_dict(dict_anom_norm, copy__deepcopy(da2), dat, "--".join([dia, "rel"]))
    dict_anom_norm_reg = {}
    for dat in list(dict_anom_norm.keys()):
        for dia in list(dict_anom_norm[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom_norm[dat][dia])
            # dimensions
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            for reg in region[dia.split("--")[0]]:
                l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                da_o = None
                for re2 in l2:
                    # select region
                    kw = {k2: slice(*region_definition[re2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(region_definition[re2].keys())}
                    da_t = da.sel(indexers=kw)
                    # horizontal average
                    da_t = mean_weighted(da_t, dim=("X", "Y"), skipna=True)
                    # compute region diff
                    da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                # save
                put_in_dict(dict_anom_norm_reg, copy__deepcopy(da_o), dat, "--".join([dia, reg]))
    # -- tendency
    dict_anom_norm_reg_tendency = {}
    for dat in list(dict_anom_norm_reg.keys()):
        for dia in list(dict_anom_norm_reg[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom_norm_reg[dat][dia])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            # tendency (differentiate computes per time units, i.e., ns, I change it per 30 days)
            da = da.chunk({dim_t: -1})
            da_o = da.differentiate(dim_t) * (30 * 24 * 60 * 60 * 1e9)
            # save
            put_in_dict(dict_anom_norm_reg_tendency, copy__deepcopy(da_o), dat, dia)
    # -- correlations (w/ & w/o lag)
    # for dat in list(dict_anom_norm_reg_tendency.keys()):
    #     for dia_x in list(dict_anom_norm_reg_tendency[dat].keys()):
    #         if "sozotaux" not in dia_x:
    #             continue
    #         for dia_y in list(dict_anom_norm_reg_tendency[dat].keys()):
    #             if not ("sozotaux" in dia_x and ("d020" in dia_y or "sossheig" in dia_y or "t300" in dia_y)):
    #                 continue
    #             # arrays
    #             da_x = copy__deepcopy(dict_anom_norm_reg[dat][dia_x])
    #             da_y = copy__deepcopy(dict_anom_norm_reg_tendency[dat][dia_y])
    #             dim_t = cf_dim_to_dim(da_x, "T")
    #             da_x = da_x.rolling(**{dim_t: 4}).sum()
    #             list_corr = []
    #             list_lag = list(range(-4, 5, 1))
    #             c_max, l_max = 0, 0
    #             for lag in list_lag:
    #                 x_lag, y_lag = copy__deepcopy(da_x), copy__deepcopy(da_y)
    #                 # lag
    #                 if lag > 0:
    #                     # x[t] vs y[t-lag] => y precedes x
    #                     x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
    #                     y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
    #                 elif lag < 0:
    #                     # x[t] vs y[t+|lag|] => x precedes y
    #                     x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
    #                     y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
    #                 # align and remove NaNs
    #                 x_lag, y_lag = align(x_lag, y_lag, join="inner")
    #                 valid = x_lag.notnull() & y_lag.notnull()
    #                 # correlation
    #                 corr = float(correlation_pearson(x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
    #                 list_corr.append(corr)
    #                 if abs(corr) > abs(c_max):
    #                     c_max, l_max = copy__deepcopy(corr), copy__deepcopy(lag)
    #             print(dat, dia_x.ljust(20), dia_y.ljust(20), "lag", str(l_max).rjust(2), "cor",
    #                   "{0:.2f}".format(round(c_max, 2)).rjust(5))
    # for dat in list(dict_anom_norm_reg_tendency.keys()):
    #     for dia_x in list(dict_anom_norm_reg_tendency[dat].keys()):
    #         if "sozotaux" not in dia_x:
    #             continue
    #         for dia_y in list(dict_anom_norm_reg_tendency[dat].keys()):
    #             if not ("sozotaux" in dia_x and ("d020" in dia_y or "sossheig" in dia_y or "t300" in dia_y)):
    #                 continue
    #             best_cx, best_cy, best_l, best_r, best_tx, best_ty = 0, 0, 0, 0, 0, 0
    #             for tx, dic_x in zip(["anom", "tend"], [dict_anom_norm_reg, dict_anom_norm_reg_tendency]):
    #                 for ty, dic_y in zip(["anom", "tend"], [dict_anom_norm_reg, dict_anom_norm_reg_tendency]):
    #                     # arrays
    #                     da_x = copy__deepcopy(dic_x[dat][dia_x])
    #                     da_y = copy__deepcopy(dic_y[dat][dia_y])
    #                     dim_t = cf_dim_to_dim(da_x, "T")
    #                     for cx in range(6):
    #                         for cy in range(6):
    #                             da_xt = da_x.rolling(**{dim_t: cx}).sum() if cx > 0 else copy__deepcopy(da_x)
    #                             da_yt = da_y.rolling(**{dim_t: cy}).sum() if cy > 0 else copy__deepcopy(da_y)
    #                             for lag in range(-7, 8, 1):
    #                                 x_lag, y_lag = copy__deepcopy(da_xt), copy__deepcopy(da_yt)
    #                                 # lag
    #                                 if lag > 0:
    #                                     # x[t] vs y[t-lag] => y precedes x
    #                                     x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
    #                                     y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
    #                                 elif lag < 0:
    #                                     # x[t] vs y[t+|lag|] => x precedes y
    #                                     x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
    #                                     y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
    #                                 # align and remove NaNs
    #                                 x_lag, y_lag = align(x_lag, y_lag, join="inner")
    #                                 valid = x_lag.notnull() & y_lag.notnull()
    #                                 # correlation
    #                                 corr = float(correlation_pearson(
    #                                     x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
    #                                 if abs(corr) > abs(best_r):
    #                                     best_cx, best_cy = copy__deepcopy(cx), copy__deepcopy(cy)
    #                                     best_l, best_r = copy__deepcopy(lag), copy__deepcopy(corr)
    #                                     best_tx, best_ty = copy__deepcopy(tx), copy__deepcopy(ty)
    #             print(dat, "x", dia_x.ljust(20), best_tx, best_cx, "y", dia_y.ljust(20), best_ty, best_cy, "lag",
    #                   str(best_l).rjust(2), "r =", "{0:.2f}".format(round(best_r, 2)).rjust(5))
    for dat in list(dict_anom_norm_reg_tendency.keys()):
        for dia_x in list(dict_anom_norm_reg_tendency[dat].keys()):
            if "sozotaux" not in dia_x:
                continue
            for dia_y in list(dict_anom_norm_reg_tendency[dat].keys()):
                if not ("sozotaux" in dia_x and ("d020" in dia_y or "sossheig" in dia_y or "t300" in dia_y)):
                    continue
                best_cx, best_cy, best_l, best_r, best_tx, best_ty = 0, 0, 0, 0, 0, 0
                # arrays
                da_x = copy__deepcopy(dict_anom_norm_reg[dat][dia_x])
                da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y])
                dim_t = cf_dim_to_dim(da_x, "T")
                for cx in range(11):
                    da_xt = da_x.rolling(**{dim_t: cx}).sum() if cx > 0 else copy__deepcopy(da_x)
                    da_yt = copy__deepcopy(da_y)
                    for lag in range(-3, 4, 1):
                        x_lag, y_lag = copy__deepcopy(da_xt), copy__deepcopy(da_yt)
                        # lag
                        if lag > 0:
                            # x[t] vs y[t-lag] => y precedes x
                            x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
                            y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
                        elif lag < 0:
                            # x[t] vs y[t+|lag|] => x precedes y
                            x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
                            y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
                        # align and remove NaNs
                        x_lag, y_lag = align(x_lag, y_lag, join="inner")
                        valid = x_lag.notnull() & y_lag.notnull()
                        # correlation
                        corr = float(correlation_pearson(
                            x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
                        if abs(corr) > abs(best_r):
                            best_cx = copy__deepcopy(cx)
                            best_l, best_r = copy__deepcopy(lag), copy__deepcopy(corr)
                print(dat, "x", dia_x.ljust(20), str(best_cx).rjust(2), "y", dia_y.ljust(20), "lag",
                      str(best_l).rjust(3), "r =", "{0:.2f}".format(round(best_r, 2)).rjust(5))
    stop
    # min-max
    for dat in list(dict_anom_norm_reg.keys()):
        list_dia = sorted(list(dict_anom_norm_reg[dat].keys()), key=lambda s: s.lower())
        for dia in list_dia:
            da = dict_anom_norm_reg[dat][dia]
            print(dat.ljust(15), dia.ljust(20), "{0:.2f}".format(round(float(da.min().values), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da.max().values), 2)).rjust(10))
    # -- splice time series
    dict_spliced = {}
    for dat in list(dict_anom_norm_reg.keys()):
        for dia in list(dict_anom_norm_reg[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom_norm_reg[dat][dia])
            print(dat.ljust(10), dia.ljust(20), da.shape, da.dims)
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
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: scatter
    group, panel = "group_01", "panel_01"
    print("scatter", panel)
    for dat in list(dict_spliced.keys()):
        list_dia_x = sorted([k for k in list(dict_spliced[dat].keys()) if "sosstsst" in k or "sozotaux" in k],
                             key=lambda s: s.lower())
        list_dia_x = [k2 for k1 in data_diagnostics for k2 in list_dia_x if k1 in k2]
        for ii, dia_x in enumerate(list_dia_x):
            list_dia_y = sorted([k for k in list(dict_spliced[dat].keys())
                                 if ("sosstsst" in dia_x and "sozotaux" in k) or
                                 ("sozotaux" in dia_x and ("d020" in k or "sossheig" in k or "t300" in k))],
                                key=lambda s: s.lower())
            list_dia_y = [k2 for k1 in data_diagnostics for k2 in list_dia_y if k1 in k2]
            for jj, dia_y in enumerate(list_dia_y):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                tuple_k = (dat, grp, pan)
                print(dat.ljust(15), dia_x.ljust(20), dia_y.ljust(20), tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], [dia_x, dia_y]
                for vv, d1 in zip(l1, l2):
                    if check_dict_levels(fig_ticks, d1, panel):
                        for k1, k2 in fig_ticks[d1][panel].items():
                            k3 = str(vv) + str(k1)
                            if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                continue
                            tmp = copy__deepcopy(k2)
                            if isinstance(tmp, str) and k3 in ["x_nam", "y_nam"]:
                                d2 = d1.split("--")[0]
                                tmp = tmp.replace("UNITS", metadata_netcdf[d2]["units"])
                                tmp = tmp.replace(" ()", "")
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
                val = fig_titles[dia_y] if dia_y in list(fig_titles.keys()) else copy__deepcopy(dia_y)
                put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                if jj == 0:
                    val = fig_titles[dia_x] if dia_x in list(fig_titles.keys()) else copy__deepcopy(dia_x)
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                # -- marker
                lc, lm, ls, lw, lx, ly, lz = [], [], [], [], [], [], []
                arr_x, arr_y = [], []
                for yy in dict_spliced[dat][dia_x]["year"].values:
                    yy_as_s = str(yy)
                    da_x = dict_spliced[dat][dia_x].sel(indexers={"year": yy}).values
                    da_y = dict_spliced[dat][dia_y].sel(indexers={"year": yy}).values
                    da_x = [float(k) for k in da_x if not numpy__isnan(k)]
                    da_y = [float(k) for k in da_y if not numpy__isnan(k)]
                    lc += [fig_colors[yy_as_s] if yy_as_s in list(fig_colors.keys()) else
                           (fig_colors["other"] if yy in proc_ye["nino_mod"] else "grey")] * len(da_x)
                    lm += [fig_markers[yy_as_s] if yy_as_s in list(fig_markers.keys()) else
                           (fig_markers["other"] if yy in proc_ye["nino_mod"] else "o")] * len(da_x)
                    ls += [50] * len(da_x)
                    lw += [0.5] * len(da_x)
                    arr_x += copy__deepcopy(da_x)
                    arr_y += copy__deepcopy(da_y)
                    lz += [5 if yy in proc_ye["nino_ext"] else (4 if yy in proc_ye["nino_mod"] else 3)] * len(da_x)
                lx, ly = copy__deepcopy(arr_x), copy__deepcopy(arr_y)
                plot_type = "mar"
                if len(lx) > 0 and len(lx) == len(ly):
                    put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                    put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                    put_in_dict(plot_data, copy__deepcopy(lm), *tuple_k + (str(plot_type) + "_m",))
                    put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_s",))
                    put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                    put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                    put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
                # -- curve
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                ln = {}
                if isinstance(do_legend, bool) and do_legend:
                    df = read_from_dict(figure_panel_size, *tk)
                    x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                    dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                    dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                    # x = 0 and y = 0
                    for n1, k1 in zip(["x", "y"], [dt["x_lim"], dt["y_lim"]]):
                        if k1[0] < 0 < k1[1]:
                            lc += ["k"]
                            ls += [":"]
                            lw += [1]
                            lx += [[0] * 2 if n1 == "x" else dt["x_lim"]]
                            ly += [dt["y_lim"] if n1 == "x" else [0] * 2]
                            lz += [13]
                    # regression
                    ln = linear_regression(numpy__array(arr_x), numpy__array(arr_y))
                    xx = [x1 + 5 * dx, x2 - 5 * dx]
                    lc += ["k"]
                    ls += ["-"]
                    lw += [2]
                    lx += [xx]
                    ly += [[ln["s"] * k + ln["i"] for k in xx]]
                    lz += [11]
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
                    # for kk, yy in enumerate(list_leg):
                    #     lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                    #     lf += [15]
                    #     lh += ["left"]
                    #     lt += [fig_titles[yy] if yy in list(fig_titles.keys()) else yy]
                    #     lv += ["center"]
                    #     lx += [x1 + 22 * dx if yy == "other" else x1 + (kk * 35 + 12) * dx]
                    #     ly += [y2 - 5 * dy if yy == "other" else y1 + 5 * dy]
                    #     lz += [1]
                    # regression
                    if "p" in list(ln.keys()) and "r" in list(ln.keys()):
                        lc += ["k"] * 3
                        lf += [15] * 3
                        lh += ["left", "right", "left"]
                        val = "***" if ln["p"] < 1e-3 else ("**" if ln["p"] < 1e-2 else (
                            "*" if ln["p"] < 0.05 else ""))
                        lt += ["r=", "{0:.2f}".format(round(ln["r"], 2)), str(val)]
                        lv += ["center"] * 3
                        lx += [x2 - 36 * dx, x2 - 6 * dx, x2 - 5 * dx]
                        ly += [y1 + 5 * dy] * 3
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
e09_scatter_anomalies_norm_tendency_plot()
