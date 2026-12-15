# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Hovmoellers of 2026 vs. 1972, 1982, 1997, 2015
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
from perspective.plots.panels import pandas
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
        "frac": {"x": 0.25, "y": 0.25},
        "panel_01": {"x_delt": 2, "x_size": 12, "y_delt": 2, "y_size": 18},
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
        "d020": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-6, 7, 3)),
                "hov_l1_tic": [round(k / 10, 1) for k in range(-60, 61, 15)],
                "hov_l2_tic": [-1.5, 1.5],  # list(range(-1, 2, 1)),
            },
        },
        "sossheig": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-6, 7, 3)),
                "hov_l1_tic": [round(k / 10, 1) for k in range(-60, 61, 15)],
                "hov_l2_tic": [-1.5, 1.5],  # list(range(-1, 2, 1)),
            },
        },
        "sosstsst": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": list(range(-4, 5, 1)),
                "hov_l2_tic": [-1, 1],  # list(range(-1, 2, 1)),
            },
        },
        "sozotaux": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-4, 5, 2)),
                "hov_l1_tic": list(range(-4, 5, 1)),
                "hov_l2_tic": [-1, 1],  # list(range(-1, 2, 1)),
            },
        },
        "t300": {
            "panel_01": {
                "hov_c_cbar": "cmo.balance",
                "hov_c_nam": "",
                "hov_c_tic": list(range(-6, 7, 3)),
                "hov_l1_tic": [round(k / 10, 1) for k in range(-60, 61, 15)],
                "hov_l2_tic": [-1.5, 1.5],  # list(range(-1, 2, 1)),
            },
        },
        "longitude": {
            "panel_01": {
                "lab": [str(k) + "E" if k < 180 else (str(360 - k) + "W" if k > 180 else str(k))
                        for k in list(range(130, 291, 50))],
                "lim": [120, 290],
                "nam": "",
                "tic": list(range(130, 291, 50)),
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
        "d020--det": "norm. det. D20A (UNITS.UNITS$^{-1}$)",
        "sossheig--det": "norm. det. SSHA (UNITS.UNITS$^{-1}$)",
        "sosstsst--det": "norm. det. SSTA (UNITS.UNITS$^{-1}$)",
        "sosstsst--rel": "norm. rSSTA (UNITS.UNITS$^{-1}$)",
        "sozotaux--det": "norm. det. TauxA (UNITS.UNITS$^{-1}$)",
        "t300--det": "norm. det. T300A (UNITS.UNITS$^{-1}$)",
        "nino_ext": "ext. El Nino",
        "nino_mod": "mod. El Nino",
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
def e01_hovmoeller_anomalies_plot(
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
    print("reader_netcdf", list(values_netcdf.keys()))
    for dia in list(values_netcdf.keys()):
        if not isinstance(values_netcdf[dia], dict):
            print(dia.ljust(15), type(values_netcdf[dia]))
            continue
        for dat in list(values_netcdf[dia].keys()):
            print(dia.ljust(15), dat.ljust(15), type(values_netcdf[dia][dat]))
            # if not isinstance(values_netcdf[dia][dat], dict):
            #     print(dia.ljust(15), dat.ljust(15), type(values_netcdf[dia][dat]))
            #     continue
    #
    # -- Processing
    #
    # -- interannual anomalies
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
            # select region
            da_eq = da.sel(indexers={dim_x: slice(*(120, 285)), dim_y: slice(*(-5, 5))})
            # meridional average
            da_eq = mean_weighted(da_eq, dim="Y", skipna=True)
            # detrend
            da_o = detrend(da_eq, dim=dim_t)
            # normalize
            da_n = copy__deepcopy(da_o)
            if dia in ["sosstsst", "sozotaux"]:
                region = (190, 240) if dia == "sosstsst" else (140, 190)
                da_n = da_n.sel(indexers={dim_x: slice(*region)})
            da_n = mean_weighted(da_n, dim="X", skipna=True)
            da_n = da_n.std(dim=dim_t)
            da_o /= da_n
            # save
            put_in_dict(dict_anom, copy__deepcopy(da_o), dat, "--".join([dia, "det"]))
            # -- relative anomalies
            if dia == "sosstsst":
                # select region
                da_tr = da.sel(indexers={dim_y: slice(*(-20, 20))})
                # spatial average
                da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                # relative anomalies
                da_o = da_eq - da_tr
                # adjust variance
                da_o *= da_eq.var(dim=dim_t) / da_o.var(dim=dim_t)
                # normalize
                da_n = copy__deepcopy(da_o)
                if dia in ["sosstsst", "sozotaux"]:
                    region = (190, 240) if dia == "sosstsst" else (140, 190)
                    da_n = da_n.sel(indexers={dim_x: slice(*region)})
                da_n = mean_weighted(da_n, dim="X", skipna=True)
                da_n = da_n.std(dim=dim_t)
                da_o /= da_n
                # save
                put_in_dict(dict_anom, copy__deepcopy(da_o), dat, "--".join([dia, "rel"]))
    # splice time series
    dict_spliced = {}
    for dat in list(dict_anom.keys()):
        for dia in list(dict_anom[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom[dat][dia])
            print(dia.ljust(10), dia.ljust(15), da.shape, da.dims)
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
            # save
            put_in_dict(dict_spliced, copy__deepcopy(da_o), dat, dia)
    # -- select years
    list_eve = [k for k in [2026, 1997, 2015, 1982, 1972] if k in proc_ye["nino_ext"]]
    dict_years = {str(k): [k] for k in list_eve}
    dict_years["nino_ext"] = [k for k in proc_ye["nino_ext"] if k not in [2026]]
    dict_years["nino_mod"] = proc_ye["nino_mod"]
    dict_plot = {}
    for dat in list(dict_spliced.keys()):
        for dia in list(dict_spliced[dat].keys()):
            # array
            da = copy__deepcopy(dict_spliced[dat][dia])
            for nn, yy in dict_years.items():
                # select year(s)
                da_o = da.sel(indexers={"year": yy})
                # average
                da_o = da_o.mean(dim="year", skipna=True)
                # save
                put_in_dict(dict_plot, copy__deepcopy(da_o), dat, dia, nn)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 11: hovmoellers
    panel = "panel_01"
    print("hovmoellers", panel)
    for dat in list(dict_plot.keys()):
        list_dia = list(dict_plot[dat].keys())
        for ii, dia in enumerate(list_dia):
            list_eve = list(dict_plot[dat][dia].keys())
            for jj, eve in enumerate(list_eve):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = copy__deepcopy(dia)
                tuple_k = (dat, grp, pan)
                print(dat.ljust(15), eve.ljust(5), tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_", "z_"], ["longitude", "month", dia.split("--")[0]]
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
                if ii == 0:
                    val = fig_titles[eve] if eve in list(fig_titles.keys()) else copy__deepcopy(eve)
                    put_in_dict(plot_data, val, *tuple_k + ("title_col",))
                if jj == 0:
                    val = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
                    val = val.replace("UNITS", metadata_netcdf[dia.split("--")[0]]["units"])
                    val = val.replace(" ()", "")
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                # -- hovmoeller
                da_s = dict_plot[dat][dia][eve]
                leg = "right" if eve == list_eve[-1] else None
                da_l1 = None
                if "nino_ext" in list(dict_plot[dat][dia].keys()):
                    da_l1 = dict_plot[dat][dia]["nino_ext"]
                da_l2 = dict_plot[dat][dia][eve]
                ctype1 = "l1"
                dd_l1 = {
                    "colors": ["k"] * len(dt["hov_" + str(ctype1) + "_tic"]),
                    "linestyles": ["-" if k >= 0 else "--" for k in dt["hov_" + str(ctype1) + "_tic"]],
                    "linewidths": [1 if k != 0 else 2 for k in dt["hov_" + str(ctype1) + "_tic"]],
                }
                ctype2 = "l2"
                dd_l2 = {
                    "colors": ["limegreen"] * len(dt["hov_" + str(ctype2) + "_tic"]),
                    "linestyles": ["-" if k >= 0 else "--" for k in dt["hov_" + str(ctype2) + "_tic"]],
                    "linewidths": [1 if k != 0 else 2 for k in dt["hov_" + str(ctype2) + "_tic"]],
                }
                plot_type = "hov"
                put_in_dict(plot_data, copy__deepcopy(da_s), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(da_l1), *tuple_k + (str(plot_type) + "_" + str(ctype1),))
                put_in_dict(plot_data, copy__deepcopy(da_l2), *tuple_k + (str(plot_type) + "_" + str(ctype2),))
                put_in_dict(plot_data, copy__deepcopy(dd_l1), *tuple_k + ("kwargs_" + str(ctype1),))
                put_in_dict(plot_data, copy__deepcopy(dd_l2), *tuple_k + ("kwargs_" + str(ctype2),))
                put_in_dict(plot_data, copy__deepcopy(leg), *tuple_k + ("legend_position",))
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
                  figure_panel_size[dat], fig_title_bool=False, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e01_hovmoeller_anomalies_plot()
