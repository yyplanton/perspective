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
    "data_diagnostics": ["sosstsst", "sozotaux", "t300"],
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
        "panel_01": {"x_delt": 3, "x_size": 8, "y_delt": 3, "y_size": 8},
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
        "sosstsst--det--n34e": {
            "panel_01": {
                "lim": [0, 4],
                "nam": "N3.4 SSTA",
                "tic": list(range(0, 5, 1)),
            },
        },
        "sosstsst--det--peqe": {
            "panel_01": {
                "lim": [0, 4],
                "nam": "CEEP SSTA",
                "tic": list(range(0, 5, 1)),
            },
        },
        "sosstsst--rel--n34e": {
            "panel_01": {
                "lim": [0, 4],
                "nam": "N3.4 rSSTA",
                "tic": list(range(0, 5, 1)),
            },
        },
        "sosstsst--rel--peqe": {
            "panel_01": {
                "lim": [0, 4],
                "nam": "CEEP rSSTA",
                "tic": list(range(0, 5, 1)),
            },
        },
        "sozotaux--det--sum": {
            "panel_01": {
                # "lim": [0, 200],
                # "nam": "sum(TauxA > THR)",
                # "tic": list(range(0, 201, 50)),
                "lim": [0, 200],
                "nam": "sum(TauxA >= THR)",
                "tic": list(range(0, 201, 50)),
            },
        },
    },
    # titles
    "fig_titles": {
        "sosstsst--det--n34e": "norm. det. N3.4 SSTA",
        "sosstsst--rel--n34e": "norm. N3.4 rSSTA",
        "sosstsst--det--peqe": "norm. det. CEEP SSTA",
        "sosstsst--rel--peqe": "norm. CEEP rSSTA",
        "other": "mod. El Nino",
        "det": "detrended anomalies",
        "rel": "relative anomalies",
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
def e03_time_series_anomalies_plot(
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
        "peqe": {"X": (180, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 230), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}}
    region = {"sosstsst": ["n34e", "peqe"]}
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            if dia not in list(region.keys()):
                continue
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
    thr_ts, thr_ws = 0.5, 1.5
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
            da = da.where(da >= thr_ws).sum(dim=dim_x)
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
            # -- 5. select el nino events
            da_o = da_o.sel(indexers={"year": sorted(proc_ye["nino_ext"] + proc_ye["nino_mod"])})
            # save
            put_in_dict(dict_spliced, copy__deepcopy(da_o), dat, dia)
    # -- detect events
    ev_start = {}
    for dat in list(dict_spliced.keys()):
        for dia in list(dict_spliced[dat].keys()):
            if dia.split("--")[0] != "sosstsst":
                continue
            # array
            da = copy__deepcopy(dict_spliced[dat][dia])
            # select el nino
            years = sorted(proc_ye["nino_ext"] + proc_ye["nino_mod"])
            da = da.sel(indexers={"year": years})
            # 3-month rolling mean
            da_t = da.rolling(**{"month": 3}, min_periods=3, center=False).mean()
            # NaN = acceptable only if it is trailing
            valid = da_t.isnull() | (da_t > thr_ts)
            # check condition backwards through the year
            all_future_valid = valid.isel(month=slice(None, None, -1)).cumprod("month")
            all_future_valid = all_future_valid.isel(month=slice(None, None, -1)).astype(bool)
            # at least one actual observation must exist
            has_data = da_t.notnull().any("month")
            # first True month, using 1-based month numbering
            result = all_future_valid.argmax("month") + 1
            # save
            put_in_dict(ev_start, copy__deepcopy(result), dat, dia)
    # -- select event and compute cumulative wind since event start
    dict_plot = {}
    for dat in list(ev_start.keys()):
        for dia1 in list(ev_start[dat].keys()):
            for dia2 in list(dict_spliced[dat].keys()):
                if dia2.split("--")[0] != "sozotaux" or dia2.split("--")[-1] != "sum":
                    continue
                # array
                da1 = copy__deepcopy(dict_spliced[dat][dia1])
                da2 = copy__deepcopy(dict_spliced[dat][dia2])
                # select event
                for y1, m1 in zip(ev_start[dat][dia1]["year"].values, ev_start[dat][dia1].values):
                    # select event months
                    m2 = max(15, m1)
                    da_t1 = da1.sel(indexers={"year": y1}).sel(indexers={"month": slice(m2, 24)})
                    da_t2 = da2.sel(indexers={"year": y1}).sel(indexers={"month": slice(m2, 24)})
                    # compute cumulative sum
                    da_t2 = da_t2.cumsum(dim="month")
                    # divide by number of month
                    month = da_t2["month"].values
                    da_t2 /= month - month[0] + 1
                    # save
                    put_in_dict(dict_plot, copy__deepcopy(da_t1),
                                dat, "x__" + str(dia1), "y__" + str(dia1), str(y1))
                    put_in_dict(dict_plot, copy__deepcopy(da_t2),
                                dat, "x__" + str(dia1), "y__" + str(dia2), str(y1))
    # min-max
    for dat in list(dict_plot.keys()):
        list_dia2 = sorted(list(set([k2 for k1 in list(dict_plot[dat].keys())
                                     for k2 in list(dict_plot[dat][k1].keys())])), key=lambda s: s.lower())
        for dia2 in list_dia2:
            tt = []
            for dia1 in list(dict_plot[dat].keys()):
                if dia2 not in list(dict_plot[dat][dia1].keys()):
                    continue
                for da in dict_plot[dat][dia1][dia2].values():
                    tt += da.values.tolist()
            print(dat.ljust(15), dia2.split("__")[-1].ljust(20), "{0:.2f}".format(round(min(tt), 2)).rjust(10),
                  "{0:.2f}".format(round(max(tt), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: scatter
    group, panel = "group_01", "panel_01"
    print("scatter", panel)
    for dat in list(dict_plot.keys()):
        list_dia1 = sorted(list(set(["--".join([k2 for k2 in k1.split("--") if k2 not in ["det", "rel"]])
                                     for k1 in list(dict_plot[dat].keys())])), key=lambda s: s.lower())
        print(dat, list_dia1)
        for ii, dia11 in enumerate(list_dia1):
            list_dia2 = sorted([k for k in list(dict_plot[dat].keys())
                                if k.split("--")[0] == dia11.split("--")[0] and
                                k.split("--")[-1] == dia11.split("--")[-1]], key=lambda s: s.lower())
            print(dat, dia11, list_dia2)
            jj = -1
            for dia21 in list_dia2:
                list_dia3 = sorted([k for k in list(dict_plot[dat][dia21].keys())
                                    if "sozotaux" in k.split("--")[0] and
                                    k.split("--")[-1] == "sum"], key=lambda s: s.lower())
                print(dat, dia11, dia21, list_dia3)
                for dia31 in list_dia3:
                    jj += 1
                    pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                    grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                    dia22, dia32 = dia21.split("__")[-1], dia31.split("__")[-1]
                    tuple_k = (dat, grp, pan)
                    print(dat.ljust(15), dia22.ljust(20), dia32.ljust(20), tuple_k)
                    # panel size
                    tk = tuple_k[:-2]
                    if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                        put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                        for k1, k2 in fig_panel_size.items():
                            if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                                put_in_dict(figure_panel_size, k2, *tk + (k1,))
                    # panel axes definition
                    l1, l2 = ["x_", "y_"], [dia22, dia32]
                    for vv, dd in zip(l1, l2):
                        if check_dict_levels(fig_ticks, dd, panel):
                            for k1, k2 in fig_ticks[dd][panel].items():
                                k3 = str(vv) + str(k1) if vv != "z_" else copy__deepcopy(k1)
                                if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                                    continue
                                tmp = copy__deepcopy(k2)
                                if isinstance(tmp, str) and k3 in ["x_nam", "y_nam"]:
                                    tmp = tmp.replace("UNITS", metadata_netcdf[dd.split("--")[0]]["units"])
                                    tmp = tmp.replace(" ()", "")
                                    tmp = tmp.replace("THR", str(thr_ws))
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
                        val = fig_titles[dia22.split("--")[1]] if dia22.split("--")[1] in list(fig_titles.keys()) else \
                            copy__deepcopy(dia22)
                        put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                    if jj == 0:
                        val = fig_titles[dia22] if dia22 in list(fig_titles.keys()) else copy__deepcopy(dia22)
                        put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                    # -- marker
                    lc, lm, ls, lw, lx, ly, lz = [], [], [], [], [], [], []
                    for yy in list(dict_plot[dat][dia21][dia31].keys()):
                        da_x = dict_plot[dat][dia21][dia21.replace("x__", "y__")][yy].values.tolist()
                        da_y = dict_plot[dat][dia21][dia31][yy].values.tolist()
                        lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else fig_colors["other"]] * len(da_x)
                        lm += [fig_markers[yy] if yy in list(fig_markers.keys()) else "o"] * len(da_x)
                        ls += [100] * len(da_x)
                        lw += [0.5]
                        lx += copy__deepcopy(da_x)
                        ly += copy__deepcopy(da_y)
                        lz += [3 if yy in list(fig_colors.keys()) else 2] * len(da_x)
                    plot_type = "mar"
                    if len(lx) > 0 and len(lx) == len(ly):
                        put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                        put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                        put_in_dict(plot_data, copy__deepcopy(lm), *tuple_k + (str(plot_type) + "_m",))
                        put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_s",))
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
                        # years
                        l1 = list(reversed(sorted([k for k in list(fig_colors.keys()) if k != "other"],
                                                  key=lambda s: s.lower())))
                        for kk, yy in enumerate(l1):
                            lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                            lf += [15]
                            lh += ["right"]
                            lt += [fig_titles[yy] if yy in list(fig_titles.keys()) else yy]
                            lv += ["center"]
                            lx += [x2 - 2 * dx]
                            ly += [y1 + (kk * 8 + 5) * dy]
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
    a1 = str(int(thr_ws * 10)).zfill(2) + "ws"
    a2 = str(int(thr_ts * 10)).zfill(2) + "ts"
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
e03_time_series_anomalies_plot()
