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
    "data_diagnostics": ["t300"],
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
    "proc_sp": 36,
    # select year
    "proc_ye": {
        "nino_mod": [1976, 1977, 1979, 1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1972, 1982, 1997, 2015, 2026],
    },
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "equa": {"X": (100, 300), "Y": (-5, 5)},
        "kelv": {"X": (100, 300), "Y": (-2, 2)},
        "ron1": {"X": (100, 300), "Y": (2, 6)},
        "ron3": {"X": (100, 300), "Y": (6, 10)},
        "ros1": {"X": (100, 300), "Y": (-6, -2)},
        "ros3": {"X": (100, 300), "Y": (-10, -6)},
        "ross": {"X": (100, 300), "Y": (5, 10)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "d020": ["kelv", "ron1", "ron3", "ros1", "ros3"],
        "sohefldo": ["equa"],
        "sossheig": ["kelv", "ron1", "ron3", "ros1", "ros3"],
        "sosstsst": ["equa"],
        "sozotaux": ["equa"],
        "t300": ["kelv", "ro1s", "ro3s"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "equa",
        "sohefldo": "n34e",
        "sossheig": "equa",
        "sosstsst": "n34e",
        "sozotaux": "n40e",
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
                "lab": [str(k2) + "$_{ "+ str(((k1 + 1) // 12) - 2) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 3)
                        if k1 % 6 == 0],
                "lim": [1, 36],
                "nam": "",
                "nbr_minor": 5,
                "tic": list(range(1, 37, 6)),
            },
        },
    },
    # titles
    "fig_titles": {
        "d020--det--equa": "norm. det. D20A [5S/N]",
        "d020--det--kelv": "norm. det. D20A [2.5S/N]",
        "sossheig--det--equa": "norm. det. SSHA [5S/N]",
        "sossheig--det--kelv": "norm. det. SSHA [2S/N]",
        "t300--det--equa": "norm. det. T300A [5S/N]",
        "t300--det--kelv": "norm. det. T300A [2S/N]",
        "t300--det--ro1s": "norm. det. T300A [2-6S/N]",
        "t300--det--ro3s": "norm. det. T300A [6-10S/N]",
        "t300--det--ron1": "norm. det. T300A [2-6N]",
        "t300--det--ron3": "norm. det. T300A [6-10N]",
        "t300--det--ros1": "norm. det. T300A [2-6S]",
        "t300--det--ros3": "norm. det. T300A [6-10S]",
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
def e20_hovmoeller_anomalies_plot(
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
            put_in_dict(dict_anom, copy__deepcopy(da), dat, "--".join([dia, "det"]))
    for dia in list(values_netcdf.keys()):
        if dia not in ["sst", "sosstsst"]:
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
            da_n = da2.sel(indexers=kw)
            # horizontal average
            da_n = mean_weighted(da_n, dim=("X", "Y"), skipna=True)
            # normalize
            da2 /= da_n.std(dim=dim_t)
            put_in_dict(dict_anom, copy__deepcopy(da2), dat, "--".join([dia, "rel"]))
    # -- region average
    dict_anom_reg = {}
    for dat in list(dict_anom.keys()):
        for dia in list(dict_anom[dat].keys()):
            # array
            da = copy__deepcopy(dict_anom[dat][dia])
            # dimensions
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            for reg in proc_region[dia.split("--")[0]]:
                l2 = ["ron1", "ros1"] if reg == "ro1s" else (["ron3", "ros3"] if reg == "ro3s" else [reg])
                da_o = None
                for re2 in l2:
                    # select region
                    kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(proc_region_definition[re2].keys())}
                    da_t = da.sel(indexers=kw)
                    # horizontal average
                    da_t = mean_weighted(da_t, dim="Y", skipna=True)
                    # compute region diff
                    da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                # save
                put_in_dict(dict_anom_reg, copy__deepcopy(da_o), dat, dia, reg)
    # splice time series
    dict_spliced = {}
    for dat in list(dict_anom_reg.keys()):
        for dia in list(dict_anom_reg[dat].keys()):
            for reg in list(dict_anom_reg[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_anom_reg[dat][dia][reg])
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
                put_in_dict(dict_spliced, copy__deepcopy(da_o).compute(), dat, dia, reg)
    # -- select years
    list_eve = [k for k in [2026, 1997, 2015, 1982, 1972] if k in proc_ye["nino_ext"]]
    dict_years = {str(k): [k] for k in list_eve}
    dict_years["nino_ext"] = [k for k in proc_ye["nino_ext"] if k not in [2026]]
    dict_years["nino_mod"] = proc_ye["nino_mod"]
    dict_plot = {}
    for dat in list(dict_spliced.keys()):
        for dia in list(dict_spliced[dat].keys()):
            for reg in list(dict_spliced[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_spliced[dat][dia][reg])
                for nn, yy in dict_years.items():
                    # select year(s)
                    da_o = da.sel(indexers={"year": yy})
                    # average
                    da_o = da_o.mean(dim="year", skipna=True)
                    # save
                    put_in_dict(dict_plot, copy__deepcopy(da_o), dat, "--".join([dia, reg]), nn)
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
                    put_in_dict(plot_data, val, *tuple_k + ("title_row",))
                # -- hovmoeller
                da_s = dict_plot[dat][dia][eve]
                leg = "right" if eve == list_eve[-1] else None
                da_l1 = None
                if "nino_ext" in list(dict_plot[dat][dia].keys()):
                    da_l1 = dict_plot[dat][dia]["nino_ext"]
                da_l2 = None  # dict_plot[dat][dia][eve]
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
e20_hovmoeller_anomalies_plot()
