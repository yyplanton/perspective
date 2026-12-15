# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Time series of 2026 vs. 1972, 1982, 1997, 2015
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
    "data_diagnostics": ["sosstsst", "sozotaux", "t300", "d020", "sossheig"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "sosstsst": ["ORAS5"],
        "sozotaux": ["ORAS5"],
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
    #
    # -- Figure
    #
    # figure format: eps, pdf, png, svg
    "fig_format": "pdf",
    # size of each panel
    "fig_panel_size": {
        "frac": {"x": 0.5, "y": 0.5},
        "panel_01": {"x_delt": 3, "x_size": 16, "y_delt": 3, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "1972": "green",
        "1982": "b",
        "1997": "peru",
        "2015": "darkorchid",
        "2026": "r",
        "other": "grey",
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
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "d020--det--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 D20A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "d020--det--peqe": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "East EP D20A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "d020--det--pequ": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "EP D20A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "d020--det--peqw": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West EP D20A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "d020--det--tilt": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West-East D20A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--det--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 SSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--det--peqe": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "East EP SSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--det--pequ": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "EP SSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--det--peqw": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West EP SSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--det--tilt": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West-East SSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--rel--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 rSSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--rel--peqe": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "East EP rSSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--rel--pequ": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "EP rSSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--rel--peqw": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West EP rSSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--rel--tilt": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West-East rSSTA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 TauxA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--peqe": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "East EP TauxA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--pequ": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "EP TauxA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--peqw": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West EP TauxA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--tilt": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West-East TauxA (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sozotaux--det--sum": {
            "panel_01": {
                # "lim": [0, 280],
                # "nam": "sum(TauxA > 0.5)",
                # "tic": list(range(0, 281, 70)),
                # "lim": [0, 1000],
                # "nam": "sum(TauxA > 0.5)",
                # "tic": list(range(0, 2001, 250)),
                # "lim": [0, 1000],
                # "nam": "sum(TauxA >= 1)",
                # "tic": list(range(0, 2001, 250)),
                "lim": [0, 1000],
                "nam": "sum(TauxA > 1.5)",
                "tic": list(range(0, 2001, 250)),
            },
        },
        "t300--det--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "N3.4 T300A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--det--peqe": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "East EP T300A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--det--pequ": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "EP T300A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--det--peqw": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West EP T300A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--det--tilt": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "West-East T300A (UNITS.UNITS$^{-1}$)",
                "tic": list(range(-4, 5, 2)),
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
        "sosstsst--det--n34e": "norm. det. N3.4 SSTA (UNITS.UNITS$^{-1}$)",
        "sosstsst--rel--n34e": "norm. N3.4 rSSTA (UNITS.UNITS$^{-1}$)",
        "sozotaux--det--peqw": "norm. det. WCEP TauxA (UNITS.UNITS$^{-1}$)",
        "sozotaux--det--sum": "cumulative norm. det. TauxA (UNITS.UNITS$^{-1}$)",
        "t300--det--pequ": "norm. det. EP T300A (UNITS.UNITS$^{-1}$)",
        "other": "mod. El Nino",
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
def e02_time_series_anomalies_plot(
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
    # -- interannual anomalies
    region_ref = {
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 230), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}}
    region = {
        "sosstsst": ["n34e"],  # ["n30e", "n34e"],
        "sozotaux": ["peqw"],
        "t300": ["pequ"]}
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # anomalies
            da = internanual_anomalies(da)
            for reg in region[dia]:
                # select region
                kw = {k2: slice(*region_ref[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                      if k1 in list(region_ref[reg].keys())}
                da_reg = da.sel(indexers=kw)
                # horizontal average
                da_reg = mean_weighted(da_reg, dim=("X", "Y"), skipna=True)
                # detrend
                da_o = detrend(da_reg, dim=dim_t)
                # normalize
                da_o /= da_o.std(dim=dim_t)
                # save
                put_in_dict(dict_anom, copy__deepcopy(da_o), dat, "--".join([dia, "det", reg]))
                # -- relative anomalies
                if dia == "sosstsst":
                    # select region
                    reg2 = "tron"
                    kw = {k2: slice(*region_ref[reg2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(region_ref[reg2].keys())}
                    da_tr = da.sel(indexers=kw)
                    # spatial average
                    da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                    # relative anomalies
                    da_o = da_reg - da_tr
                    # adjust variance
                    da_o *= da_reg.var(dim=dim_t) / da_o.var(dim=dim_t)
                    # normalize
                    da_o /= da_o.std(dim=dim_t)
                    # save
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dat, "--".join([dia, "rel", reg]))
    # -- wind anomalies
    thr = 1.5
    sel_month = 16
    list_m = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    for dia in list(values_netcdf.keys()):
        if dia != "sozotaux":
            continue
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # anomalies
            da = internanual_anomalies(da)
            # select region
            da = da.sel(indexers={dim_x: slice(*(120, 285)), dim_y: slice(*(-5, 5))})
            # meridional average
            da = mean_weighted(da, dim="Y", skipna=True)
            # detrend
            da = detrend(da, dim=dim_t)
            # normalize
            da_n = copy__deepcopy(da)
            if dia in ["sosstsst", "sozotaux"]:
                region = (190, 240) if dia == "sosstsst" else (140, 190)
                da_n = da_n.sel(indexers={dim_x: slice(*region)})
            da_n = mean_weighted(da_n, dim="X", skipna=True)
            da /= da_n.std(dim=dim_t)
            # sum positive anomalies
            da = da.where(da >= thr).sum(dim=dim_x)
            # save
            put_in_dict(dict_anom, copy__deepcopy(da), dat, "--".join([dia, "det", "sum"]))
    # -- splice time series
    dict_spliced = {}
    for dat in list(dict_anom.keys()):
        list_dia = sorted(list(dict_anom[dat].keys()), key=lambda s: s.lower())
        for dia in list_dia:
            # array
            da = copy__deepcopy(dict_anom[dat][dia])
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
            if dia.split("--")[-1] == "sum":
                da_o = da_o.cumsum(dim="month")
                da_o -= da_o.sel(indexers={"month": sel_month})
            # save
            put_in_dict(dict_spliced, copy__deepcopy(da_o), dat, dia)
    # min-max
    for dat in list(dict_spliced.keys()):
        for dia, da in dict_spliced[dat].items():
            print(dat.ljust(15), dia.ljust(20), "{0:.2f}".format(round(float(da.min().values), 2)).rjust(10),
                  "{0:.2f}".format(round(float(da.max().values), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    for dat in list(dict_spliced.keys()):
        list_dia = sorted(list(dict_spliced[dat].keys()), key=lambda s: s.lower())
        for ii, dia1 in enumerate(list_dia):
            pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + ii % 2).zfill(2)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii // 2).zfill(2)
            dia2 = dia1.split("--")[0]
            tuple_k = (dat, grp, pan)
            print(dat.ljust(15), dia1.ljust(20), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["month", dia1]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
                        k3 = str(vv) + str(k1) if vv != "z_" else copy__deepcopy(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                            continue
                        tmp = copy__deepcopy(k2)
                        if k3 == "x_nam" and dia1 not in list_dia[-2:]:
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
            val = fig_titles[dia1] if dia1 in list(fig_titles.keys()) else copy__deepcopy(dia1)
            val = val.replace("UNITS", metadata_netcdf[dia1.split("--")[0]]["units"])
            val = val.replace(" ()", "")
            put_in_dict(plot_data, val, *tuple_k + ("title_col",))
            if ii % 2 == 0:
                val = fig_titles[dia2.split()] if dia2 in list(fig_titles.keys()) else copy__deepcopy(dia2)
                put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for yy in dict_spliced[dat][dia1]["year"].values:
                if yy not in proc_ye["nino_ext"] + proc_ye["nino_mod"]:
                    continue
                da = copy__deepcopy(dict_spliced[dat][dia1]).sel(indexers={"year": yy})
                lc += [fig_colors[str(yy)] if str(yy) in list(fig_colors.keys()) else fig_colors["other"]]
                ls += [fig_linestyles[str(yy)] if str(yy) in list(fig_linestyles.keys()) else fig_linestyles["other"]]
                lw += [2 if str(yy) in list(fig_colors.keys()) else 1]
                lx += [da["month"].values]
                ly += [da.values]
                lz += [3 if str(yy) in list(fig_colors.keys()) else 2]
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
                l1 = sorted(list(set(list(fig_colors.keys()) + list(fig_linestyles.keys()))), key=lambda s: s.lower())
                for k1, y1 in enumerate(l1):
                    k3 = 0 if y1 == "other" and k1 % 3 != 0 else k1 % 3
                    k4 = (k1 // 3) + 1 if y1 == "other"and k1 % 3 != 0 else k1 // 3
                    lc += [fig_colors[y1] if y1 in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[y1] if y1 in list(fig_linestyles.keys()) else ":"]
                    lw += [2 if y1 in list(fig_colors.keys()) else 1]
                    lx += [[x1 + (k3 * 40 + 2) * dx, x1 + (k3 * 40 + 10) * dx]]
                    ly += [[y2 - (k4 * 8 + 15) * dy] * 2]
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
                l1 = sorted(list(set(list(fig_colors.keys()) + list(fig_linestyles.keys()))), key=lambda s: s.lower())
                for k1, y1 in enumerate(l1):
                    k3 = 0 if y1 == "other" and k1 % 3 != 0 else k1 % 3
                    k4 = (k1 // 3) + 1 if y1 == "other" and k1 % 3 != 0 else k1 // 3
                    lc += [fig_colors[y1] if y1 in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lt += [fig_titles[y1] if y1 in list(fig_titles.keys()) else y1]
                    lv += ["center"]
                    lx += [x1 + (k3 * 40 + 12) * dx]
                    ly += [y2 - (k4 * 8 + 15) * dy]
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
    a1 = str(sel_month).zfill(2) + str(list_m[(sel_month - 1) % 12]).lower()
    a2 = str(int(thr * 10)).zfill(2)
    # output plot directory (relative to current file directory)
    figure_directory = "/".join(os__path__dirname(__file__).split("/")[:-2]) + "/figures"
    # figure name
    figure_name = __file__.split("/")[-1].split(".")[0]
    # figure loop
    for dat in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dat].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dat, a1, a2)))
        # plot
        fig_basic(plot_data[dat], list_names, 1, figure_axes[dat], fig_format, figure_name_and_path,
                  figure_panel_size[dat], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e02_time_series_anomalies_plot()
