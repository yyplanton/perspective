# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Time series of 2026 vs. 1972, 1982, 1997, 2015
#      - scatterplot
# Taux anomalies are cumulated
# Data from Jun0 to Jan1 as this is when EEP HC is better correlated with ENSO than HC tilt
#
# !!! Warning !!!
# Previous codes where splicing n-month prior ENSO peak, e.g., 24-month 1972: Jan-1971 to Dec-1972
# This code 'centers' n-month (n > 12 & n % 12 == 0) splicing, e.g., 24-month 1972: Jan-1972 to Dec-1973,
# 36-month 1972: Jan-1971 to Dec-1973, 48-month 1972: Jan-1971 to Dec-1974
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
from perspective.wrapper.statistics import linear_regression, numpy__array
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
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "d020": ["peqe"],
        "sohefldo": ["n34e"],
        "sossheig": ["peqe"],
        "sosstsst": ["n34e"],
        "sozotaux": ["peqw"],
        "t300": ["peqe"],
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
        "panel_01": {"x_delt": 4, "x_size": 8, "y_delt": 2, "y_size": 8},
        "panel_02": {"x_delt": 3, "x_size": 8, "y_delt": 2, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "1972": "green",
        "1982": "b",
        "1997": "peru",
        "2015": "darkorchid",
        "2026": "r",
        "nino_mod": "pink",
        "other": "grey",
    },
    # line styles
    "fig_linestyles": {
        "1972": "-.",
        "1982": ":",
        "1997": "--",
        "2015": "-.",
        "2026": "-",
        "nino_mod": "-",
        "other": "-",
    },
    # markers
    "fig_markers": {
        "1972": "D",
        "1982": "D",
        "1997": "D",
        "2015": "D",
        "2026": "D",
        "nino_mod": "P",
        "other": "o",
    },
    # ticks
    "fig_ticks": {
        "sohefldo--det--n34e--1": {
            "panel_01": {
                "lim": [-5, 5],
                "nam": "N3.4 NHFA Jun$_{0}$-Jan$_{1}$",
                "tic": [round(k / 10, 1) for k in range(-50, 51, 25)],
            },
        },
        "sosstsst--det--n34e--1": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 SSTA Jun$_{0}$-Jan$_{1}$",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--rel--n34e--1": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 rSSTA Jun$_{0}$-Jan$_{1}$",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--peqw--1": {
            "panel_01": {
                "lim": [-6, 6],
                "nam": "West EP TauxA Jun$_{0}$-Jan$_{1}$",
                "tic": list(range(-6, 7, 3)),
            },
        },
        "sozotaux--det--peqw--3": {
            "panel_01": {
                "lim": [-14, 14],
                "nam": "West EP TauxA Jun$_{0}$-Jan$_{1}$",
                "tic": list(range(-14, 15, 7)),
            },
        },
        "sozotaux--det--peqw--4": {
            "panel_01": {
                "lim": [-18, 18],
                "nam": "West EP TauxA Jun$_{0}$-Jan$_{1}$",
                "tic": list(range(-18, 19, 9)),
            },
        },
        "t300--det--peqe--1": {
            "panel_01": {
                "lim": [-9, 9],
                "nam": "East T300A Jun$_{0}$-Jan$_{1}$",
                "tic": [round(k / 10, 1) for k in range(-90, 91, 45)],
            },
        },
        "t300--det--tilt--1": {
            "panel_01": {
                "lim": [-14, 14],
                "nam": "East-West T300A Jun$_{0}$-Jan$_{1}$",
                "tic": list(range(-14, 15, 7)),
            },
        },
        "month": {
            "panel_01": {
                # "lab": [str(k2) + "$_{ " + str(((k1 + 1) // 12) - 1) + " }$" for k1, k2, in enumerate(
                #     ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 2)
                #         if k1 % 3 == 0],
                "lab": [str(k2) + "$_{ " + str((k1 + 1) // 12) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 2)
                        if k1 % 3 == 0],
                "lim": [6, 13],
                "nam": "",
                "nbr_minor": 2,
                "tic": list(range(1, 25, 3)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "nino_mod": "mod. El Nino",
        "other": "other",
        # regions
        "n30e": "Nino3",
        "n34e": "Nino3.4",
        "n40e": "Nino4",
        "peqe": "East EP [5S/N - 80-155$^\circ$W]",
        "pequ": "EP [5S/N - 120$^\circ$E-80$^\circ$W]",
        "peqw": "West EP [5S/N - 120$^\circ$E-155$^\circ$W]",
        "tilt": "East minus West EP",
        # variables
        "sohefldo--det--1": "det. NHFA (ref. N3.4)",
        "sosstsst--det--1": "det. SSTA (ref. N3.4)",
        "sosstsst--rel--1": "rel. SSTA (ref. N3.4)",
        "sozotaux--det--1": "det. TauxA (ref. EP)",
        "sozotaux--det--2": "NBR-month cumulative\ndet. TauxA (ref. EP)",
        "sozotaux--det--3": "NBR-month cumulative\ndet. TauxA (ref. EP)",
        "sozotaux--det--4": "NBR-month cumulative\ndet. TauxA (ref. EP)",
        "sozotaux--det--5": "NBR-month cumulative\ndet. TauxA (ref. EP)",
        "t300--det--1": "det. T300A (ref. EP)",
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
def e15_time_series_anomalies_norm_cum_jun0_jan1_plot(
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
            kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition[reg].keys())}
            da_tr = da1.sel(indexers=kw)
            da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
            da2 = copy__deepcopy(da1) - da_tr
            # select region
            reg = proc_region_norm[dia]
            kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition[reg].keys())}
            da_n2 = da2.sel(indexers=kw)
            # horizontal average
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
            for reg in proc_region[dia.split("--")[0]]:
                l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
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
                list_nbr = [3] if "sozotaux" in dia else [1]
                for nbr in list_nbr:
                    da_o = da.rolling(**{dim_t: nbr}).sum() if nbr > 0 else copy__deepcopy(da)
                    # save
                    put_in_dict(dict_anom_norm_reg_cum, copy__deepcopy(da_o),
                                dat, "--".join([dia, reg, str(nbr)]))
    # min-max
    for dat in list(dict_anom_norm_reg_cum.keys()):
        list_dia = sorted(list(dict_anom_norm_reg_cum[dat].keys()), key=lambda s: s.lower())
        for dia in list_dia:
            da = dict_anom_norm_reg_cum[dat][dia]
            print(dat.ljust(10), dia.ljust(22), "{0:.2f}".format(round(float(da.min().values), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da.max().values), 2)).rjust(10))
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
            add_y = proc_sp // 12 - 1 if proc_sp % 12 == 0 else 0
            end_year += add_y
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
            da_o = da_o.assign_coords(year=da_o[dim_t].dt.year - add_y, month=numpy__arange(1, proc_sp + 1))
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
    # panel 01: time series
    panel = "panel_01"
    print("time series", panel)
    for dat in list(dict_spliced.keys()):
        list_dia = sorted(list(dict_spliced[dat].keys()), key=lambda s: s.lower())
        list_dia = [k2 for k1 in data_diagnostics for k2 in list_dia if k1 in k2]
        for dia in list_dia:
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia)
            tuple_k = (dat, grp, pan)
            print(dat.ljust(10), dia.ljust(22), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["month", dia]
            for vv, d1 in zip(l1, l2):
                if check_dict_levels(fig_ticks, d1, panel):
                    for k1, k2 in fig_ticks[d1][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                            continue
                        tmp = copy__deepcopy(k2)
                        if isinstance(tmp, str) and k3 in ["y_nam"]:
                            d2 = d1.split("--")[0]
                            tmp = tmp.replace("UNITS", metadata_netcdf[d2]["units"])
                            tmp = tmp.replace(" ()", "")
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
            dd = "--".join(dia.split("--")[:2] + [dia.split("--")[-1]])
            val = fig_titles[dd] if dd in list(fig_titles.keys()) else copy__deepcopy(dia)
            val = val.replace("NBR", dia.split("--")[-1])
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for yy in dict_spliced[dat][dia]["year"].values:
                if yy not in proc_ye["nino_ext"] + proc_ye["nino_mod"]:
                    continue
                da = copy__deepcopy(dict_spliced[dat][dia]).sel(indexers={"year": yy})
                lc += [fig_colors[str(yy)] if str(yy) in list(fig_colors.keys()) else
                       (fig_colors["nino_mod"] if yy in proc_ye["nino_mod"] else fig_colors["other"])]
                ls += [fig_linestyles[str(yy)]
                       if str(yy) in list(fig_linestyles.keys()) else
                       (fig_linestyles["nino_mod"] if yy in proc_ye["nino_mod"] else fig_linestyles["other"])]
                lw += [3 if str(yy) in list(fig_colors.keys()) else 1]
                lx += [da["month"].values]
                ly += [da.values]
                lz += [3 if str(yy) in list(fig_colors.keys()) else 2]
            list_leg = sorted(list(set(list(fig_colors.keys()) + list(fig_linestyles.keys()))),
                              key=lambda s: s.lower())
            list_leg = [k for k in list_leg if k != "other"]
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
                for kk, yy in enumerate(list_leg):
                    lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[yy] if yy in list(fig_linestyles.keys()) else ":"]
                    lw += [3 if yy in list(fig_colors.keys()) else 1]
                    # if "sohefldo" in dia:
                    #     lx += [[x1 + 2 * dx, x1 + 10 * dx]] if yy == "nino_mod" else \
                    #         [[x1 + ((kk % 3) * 35 + 12) * dx, x1 + ((kk % 3) * 35 + 20) * dx]]
                    #     ly += [[y1 + 5 * dy if yy == "nino_mod" else y2 - ((kk // 3) * 5 + 5) * dy] * 2]
                    # else:
                    #     lx += [[x1 + 12 * dx, x1 + 20 * dx]] if yy == "nino_mod" else \
                    #         [[x1 + ((kk % 3) * 35 + 2) * dx, x1 + ((kk % 3) * 35 + 10) * dx]]
                    #     ly += [[y2 - 5 * dy if yy == "nino_mod" else
                    #             y1 + (((len(list_leg) // 3) - kk // 3) * 8 + 5) * dy] * 2]
                    if "sohefldo" in dia:
                        lx += [[x1 + 12 * dx, x1 + 20 * dx]] if yy == "nino_mod" else \
                            [[x1 + ((kk % 3) * 34 + 2) * dx, x1 + ((kk % 3) * 34 + 10) * dx]]
                        ly += [[y2 - 5 * dy if yy == "nino_mod" else y2 - ((kk // 3) * 8 + 13) * dy] * 2]
                    else:
                        lx += [[x1 + 2 * dx, x1 + 10 * dx]] if yy == "nino_mod" else \
                            [[x1 + ((kk % 3) * 34 + 2) * dx, x1 + ((kk % 3) * 34 + 10) * dx]]
                        ly += [[y1 + 5 * dy if yy == "nino_mod" else
                                y1 + (((len(list_leg) // 3) - kk // 3) * 8 + 5) * dy] * 2]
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
                for kk, yy in enumerate(list_leg):
                    lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lt += [fig_titles[yy] if yy in list(fig_titles.keys()) else yy]
                    lv += ["center"]
                    if "sohefldo" in dia:
                        lx += [x1 + 22 * dx if yy == "nino_mod" else x1 + ((kk % 3) * 34 + 12) * dx]
                        ly += [y2 - 5 * dy if yy == "nino_mod" else y2 - ((kk // 3) * 8 + 13) * dy]
                    else:
                        lx += [x1 + 12 * dx if yy == "nino_mod" else x1 + ((kk % 3) * 34 + 12) * dx]
                        ly += [y1 + 5 * dy if yy == "nino_mod" else
                               y1 + (((len(list_leg) // 3) - kk // 3) * 8 + 5) * dy]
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
    # panel 02: scatter
    panel = "panel_02"
    print("scatter", panel)
    for dat in list(dict_spliced.keys()):
        list_dia = sorted(list(dict_spliced[dat].keys()), key=lambda s: s.lower())
        list_dia = [k2 for k1 in data_diagnostics for k2 in list_dia if k1 in k2]
        for dia_x in list_dia:
            dia_y = [k for k in list_dia
                     if ("sozotaux" in dia_x and "t300" in k) or ("t300" in dia_x and "sosstsst" in k) or
                     ("sosstsst--det" in dia_x and "sohefldo" in k)]
            if len(dia_y) == 0:
                continue
            dia_y = dia_y[0]
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia_x)
            tuple_k = (dat, grp, pan)
            print(dat.ljust(10), dia_x.ljust(22), dia_y.ljust(22), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], [dia_x, dia_y]
            pp = "panel_01"
            for vv, d1 in zip(l1, l2):
                if check_dict_levels(fig_ticks, d1, pp):
                    for k1, k2 in fig_ticks[d1][pp].items():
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
            # -- marker
            lc, lm, ls, lw, lx, ly, lz = [], [], [], [], [], [], []
            arr_x, arr_y = [], []
            if check_dict_levels(dict_spliced, dat, dia_x) and check_dict_levels(dict_spliced, dat, dia_y):
                for yy in dict_spliced[dat][dia_x]["year"].values:
                    yy_as_s = str(yy)
                    da_x = dict_spliced[dat][dia_x].sel(indexers={"year": yy, "month": slice(6, 13)}).compute()
                    da_y = dict_spliced[dat][dia_y].sel(indexers={"year": yy, "month": slice(6, 13)}).compute()
                    valid = da_x.notnull() & da_y.notnull()
                    da_x, da_y = da_x.where(valid, drop=True), da_y.where(valid, drop=True)
                    da_x, da_y = da_x.values.tolist(), da_y.values.tolist()
                    lc += [fig_colors[yy_as_s] if yy_as_s in list(fig_colors.keys()) else
                           (fig_colors["nino_mod"] if yy in proc_ye["nino_mod"] else fig_colors["other"])] * len(da_x)
                    lm += [fig_markers[yy_as_s] if yy_as_s in list(fig_markers.keys()) else
                           (fig_markers["nino_mod"] if yy in proc_ye["nino_mod"] else fig_markers["other"])] * len(da_x)
                    ls += [50] * len(da_x)
                    lw += [0.5] * len(da_x)
                    arr_x += copy__deepcopy(da_x)
                    arr_y += copy__deepcopy(da_y)
                    lz += [7 if yy == 2026 else (6 if yy == 1997 else (5 if yy in proc_ye["nino_ext"] else (
                        4 if yy in proc_ye["nino_mod"] else 3)))] * len(da_x)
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
                        lz += [11]
                # regression
                ln = linear_regression(numpy__array(arr_x), numpy__array(arr_y))
                xx = [x1 + 5 * dx, x2 - 5 * dx]
                lc += ["k"]
                ls += ["-"]
                lw += [2]
                lx += [xx]
                ly += [[ln["s"] * k + ln["i"] for k in xx]]
                lz += [12]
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
                # regression
                if "p" in list(ln.keys()) and "r" in list(ln.keys()):
                    lc += ["k"] * 3
                    lf += [15] * 3
                    lh += ["right", "right", "left"]
                    val = "***" if ln["p"] < 1e-3 else ("**" if ln["p"] < 1e-2 else (
                        "*" if ln["p"] < 0.05 else ""))
                    lt += ["r=", "{0:.2f}".format(round(ln["r"], 2)), str(val)]
                    lv += ["center"] * 3
                    lx += [x2 - 32 * dx, x2 - 11.5 * dx, x2 - 11 * dx]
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
e15_time_series_anomalies_norm_cum_jun0_jan1_plot()
