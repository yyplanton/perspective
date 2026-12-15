# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Time series of variables values vs. detrended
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
from perspective.wrapper.xarray_base import numpy__array, cf_dim_to_dim, concatenate, mean_weighted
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
    "data_diagnostics": ["sst", "prc", "taux", "ssh"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "prc": ["CMAP", "GPCPv2.3"],
        "ssh": ["GODAS", "ORAS5"],
        "sst": ["COBE2", "ERSSTv6"],  # ["GODAS", "ORAS5"],
        "taux": ["GODAS", "ORAS5"],
    },
    #
    # -- Data processing
    #
    # splice time series: int (must be multiple of 12)
    "proc_sp": 24,
    # select year
    "proc_ye": {
        "nino_mod": [1986, 1987, 1991, 1994, 2002, 2004, 2006, 2009, 2014, 2018, 2023],
        "nino_ext": [1982, 1997, 2015, 2026],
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
        "d020": ["pequ", "peqw", "peqe"],  # ["tilt"],
        "prc": ["n30e", "n34e", "n40e"],
        "nhf": ["n34e"],
        "ssh": ["pequ", "peqw", "peqe"],  # ["tilt"],
        "sst": ["n30e", "n34e"],
        "taux": ["n34e", "pequ", "peqw"],  # ["peqw"],
        "t300": ["pequ", "peqw", "peqe"],  # ["tilt"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "pequ",
        "nhf": "n34e",
        "prc": "n34e",
        "ssh": "pequ",
        "sst": "n34e",
        "taux": "n40e",  # "pequ",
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
        "panel_01": {"x_delt": 2, "x_size": 18, "y_delt": 1, "y_size": 8},
    },
    # colors
    "fig_colors": {
        "1982": "b",
        "1997": "peru",
        "2015": "darkorchid",
        "2026": "r",
        "nino_mod": "pink",
        "other": "grey",
    },
    # line styles
    "fig_linestyles": {
        "1982": ":",
        "1997": "--",
        "2015": "-.",
        "2026": "-",
        "nino_mod": "-",
        "other": "-",
    },
    # markers
    "fig_markers": {
        "1982": "D",
        "1997": "D",
        "2015": "D",
        "2026": "D",
        "nino_mod": "P",
        "other": "o",
    },
    # ticks
    "fig_ticks": {
        "nhf--n30e": {
            "panel_01": {
                "lim": [-100, 100],
                "nam": "",
                "tic": list(range(-100, 101, 50)),
            },
        },
        "nhf--n34e": {
            "panel_01": {
                "lim": [-100, 100],
                "nam": "",
                "tic": list(range(-100, 101, 50)),
            },
        },
        "nhf--n40e": {
            "panel_01": {
                "lim": [-100, 100],
                "nam": "",
                "tic": list(range(-100, 101, 50)),
            },
        },
        "nhf--pequ": {
            "panel_01": {
                "lim": [-50, 50],
                "nam": "",
                "tic": list(range(-50, 51, 25)),
            },
        },
        "prc--n30e": {
            "panel_01": {
                "lim": [-3, 9],
                "nam": "",
                "tic": list(range(-3, 10, 3)),
            },
        },
        "prc--n34e": {
            "panel_01": {
                "lim": [-3, 9],
                "nam": "",
                "tic": list(range(-3, 10, 3)),
            },
        },
        "prc--n40e": {
            "panel_01": {
                "lim": [-3.5, 10.5],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-35, 106, 35)],
            },
        },
        "ssh--peqe": {
            "panel_01": {
                "lim": [-3.6, 3.6],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-36, 37, 18)],
            },
        },
        "ssh--pequ": {
            "panel_01": {
                "lim": [-1.6, 1.6],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-16, 17, 8)],
            },
        },
        "ssh--peqw": {
            "panel_01": {
                "lim": [-1.8, 1.8],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-18, 19, 9)],
            },
        },
        "sst--n30e": {
            "panel_01": {
                "lim": [-1.5, 4.5],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-15, 46, 15)],
            },
        },
        "sst--n34e": {
            "panel_01": {
                "lim": [-3.2, 3.2],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-32, 33, 16)],
            },
        },
        "taux--n34e": {
            "panel_01": {
                "lim": [-4.4, 4.4],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-44, 45, 22)],
            },
        },
        "taux--pequ": {
            "panel_01": {
                "lim": [-2.6, 2.6],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-26, 27, 13)],
            },
        },
        "taux--peqw": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--peqe": {
            "panel_01": {
                "lim": [-3.4, 3.4],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-34, 35, 17)],
            },
        },
        "t300--pequ": {
            "panel_01": {
                "lim": [-1.4, 1.4],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-14, 15, 7)],
            },
        },
        "t300--peqw": {
            "panel_01": {
                "lim": [-2.4, 2.4],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-24, 25, 12)],
            },
        },
        "month": {
            "panel_01": {
                "lab": [str(k2) + "$_{ " + str(((k1 + 1) // 12) - 1) + " }$" for k1, k2, in enumerate(
                    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] * 3)
                        if k1 % 3 == 0],
                "lim": [7, 25],
                "nam": "",
                "nbr_minor": 2,
                "tic": list(range(1, 37, 3)),
            },
        },
    },
    # titles
    "fig_titles": {
        # enso
        "nino_mod": "mod. El Nino",
        "other": "other",
        # regions
        "grx1": "East minus West EP",
        "n30e": "Nino3",
        "n34e": "Nino3.4",
        "n40e": "Nino4",
        "peqe": "East EP [5S/N ; 80-155$^\\circ$W]",
        "pequ": "EP [5S/N ; 120$^\\circ$E-80$^\\circ$W]",
        "peqw": "West EP [5S/N ; 120$^\\circ$E-155$^\\circ$W]",
        "tilt": "East minus West EP",
        # tend
        "ano": "anomalies",
        "det": "detrended anomalies",
        "rel": "relative anomalies",
        # variables
        "ssh--peqe": "East EP SSHA (10$^{-1}$ m)",
        "ssh--pequ": "EP SSHA (10$^{-1}$ m)",
        "ssh--peqw": "West EP SSHA (10$^{-1}$ m)",
        "prc--n30e": "N3 PRA (mm.day$^{-1}$)",
        "prc--n34e": "N3.4 PRA (mm.day$^{-1}$)",
        "prc--n40e": "N4 PRA (mm.day$^{-1}$)",
        "sst--n30e": "N3 SSTA ($^\\circ$C)",
        "sst--n34e": "N3.4 SSTA ($^\\circ$C)",
        "sst--n40e": "N4 SSTA ($^\\circ$C)",
        "taux--n34e": "N3.4 TauxA (10$^{-2}$ Pa)",
        "taux--pequ": "EP TauxA (10$^{-2}$ Pa)",
        "taux--peqw": "West EP TauxA (10$^{-2}$ Pa)",
        "t300--peqe": "East EP T300A ($^\\circ$C)",
        "t300--pequ": "EP T300A ($^\\circ$C)",
        "t300--peqw": "West EP T300A ($^\\circ$C)",
    },
    # panel parameters (to modify default values in enso_evolution_with_cc.lib_plot.panels)
    "panel_param": {
        "title_col_h": "center",
        "title_col_x": 50,
        "title_col_y": 5,
        "title_row_x": 25,
    },
}
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Main
# ---------------------------------------------------------------------------------------------------------------------#
def e21_time_series_anomalies_multiobs_value_vs_detrend_plot(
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
                da *= 100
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
    # -- interannual anomalies
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # anomalies
            da = internanual_anomalies(da)
            # save
            put_in_dict(dict_anom, copy__deepcopy(da), dat, dia, "ano")
    # deal with trends
    for dat in list(dict_anom.keys()):
        for dia in list(dict_anom[dat].keys()):
            for det in list(dict_anom[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_anom[dat][dia][det])
                dim_t = cf_dim_to_dim(da, "T")
                # detrend
                da_o = detrend(da, dim=dim_t)
                # save
                put_in_dict(dict_anom, copy__deepcopy(da_o), dat, dia, "det")
                # relative?
                if dia in ["sst"]:
                    dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                    # compute rSST
                    reg = "tron"
                    kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                          if k1 in list(proc_region_definition[reg].keys())}
                    da_tr = da.sel(indexers=kw)
                    da_tr = mean_weighted(da_tr, dim=("X", "Y"), skipna=True)
                    da_o = copy__deepcopy(da) - da_tr
                    # adjust variability
                    da_o *= da.std(dim=dim_t) / da_o.std(dim=dim_t)
                    put_in_dict(dict_anom, copy__deepcopy(da_o), dat, dia, "rel")
    # -- region average
    dict_anom_reg = {}
    for dat in list(dict_anom.keys()):
        for dia in list(dict_anom[dat].keys()):
            for det in list(dict_anom[dat][dia].keys()):
                # array
                da = copy__deepcopy(dict_anom[dat][dia][det])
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
                    put_in_dict(dict_anom_reg, copy__deepcopy(da_o).compute(), dat, dia, reg, det)
    # -- splice time series
    dict_anom_reg_spliced = {}
    for dat in list(dict_anom_reg.keys()):
        for dia in list(dict_anom_reg[dat].keys()):
            for reg in list(dict_anom_reg[dat][dia].keys()):
                for det in list(dict_anom_reg[dat][dia][reg].keys()):
                    # array
                    da = copy__deepcopy(dict_anom_reg[dat][dia][reg][det])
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
                    da_o = da_o.sel(indexers={"year": sorted(proc_ye["nino_ext"])})
                    # save
                    da_o = da_o.compute()
                    put_in_dict(dict_anom_reg_spliced, copy__deepcopy(da_o), dia, reg, det, dat)
    # -- regroup datasets
    to_plot = {}
    for dia in list(dict_anom_reg_spliced.keys()):
        for reg in list(dict_anom_reg_spliced[dia].keys()):
            for det in list(dict_anom_reg_spliced[dia][reg].keys()):
                # array
                da = concatenate(tuple(da for da in dict_anom_reg_spliced[dia][reg][det].values()), dim="dataset")
                # save
                put_in_dict(to_plot, da.compute(), dia, reg, det)
    # min-max
    dict_min_max = {}
    for dia in list(to_plot.keys()):
        for reg in list(to_plot[dia].keys()):
            for da in to_plot[dia][reg].values():
                put_in_dict(dict_min_max, [float(da.min().values), float(da.max().values)], dia, reg)
    for dia in sorted(list(dict_min_max.keys()), key=lambda s: s.lower()):
        for reg in sorted(list(dict_min_max[dia].keys()), key=lambda s: s.lower()):
            print(dia.ljust(10), reg.ljust(5), "{0:.2f}".format(round(min(dict_min_max[dia][reg]), 2)).rjust(10),
                  "{0:.2f}".format(round(max(dict_min_max[dia][reg]), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    list_dia_reg = [(k1, k2) for k1 in list(to_plot.keys()) for k2 in list(to_plot[k1].keys())]
    for ii, dia_reg in enumerate(list_dia_reg):
        dia, reg = dia_reg[0], dia_reg[1]
        list_det = list(to_plot[dia][reg].keys())
        for jj, det in enumerate(list_det):
            pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
            tuple_k = (str(len(dict_anom.keys())).zfill(2) + "obs", grp, pan)
            print(dia.ljust(10), reg.ljust(5), det, tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["month", "--".join([dia, reg])]
            for vv, d1 in zip(l1, l2):
                if check_dict_levels(fig_ticks, d1, panel):
                    for k1, k2 in fig_ticks[d1][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                            continue
                        tmp = copy__deepcopy(k2)
                        if k3 == "x_nam" and dia_reg != list_dia_reg[-1]:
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
                put_in_dict(plot_data, fig_titles[det], *tuple_k + ("title_col",))
            if jj == 0:
                put_in_dict(plot_data, fig_titles["--".join([dia, reg])], *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for yy in to_plot[dia][reg][det]["year"].values:
                if yy not in proc_ye["nino_ext"] + proc_ye["nino_mod"]:
                    continue
                da = copy__deepcopy(to_plot[dia][reg][det]).sel(indexers={"year": yy})
                lc += [fig_colors[str(yy)] if str(yy) in list(fig_colors.keys()) else
                       (fig_colors["nino_mod"] if yy in proc_ye["nino_mod"] else fig_colors["other"])]
                ls += [fig_linestyles[str(yy)]
                       if str(yy) in list(fig_linestyles.keys()) else
                       (fig_linestyles["nino_mod"] if yy in proc_ye["nino_mod"] else fig_linestyles["other"])]
                lw += [2 if str(yy) in list(fig_colors.keys()) else 1]
                lx += [da["month"].values]
                ly += [da.mean(dim="dataset").values]
                lz += [3 if str(yy) in list(fig_colors.keys()) else 2]
            list_leg = sorted(list(set(list(fig_colors.keys()) + list(fig_linestyles.keys()))), key=lambda s: s.lower())
            list_leg = [k for k in list_leg if k not in ["nino_mod", "other"]]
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
                # legend color / line style
                for kk, yy in enumerate(list_leg):
                    lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                    ls += [fig_linestyles[yy] if yy in list(fig_linestyles.keys()) else ":"]
                    lw += [2 if yy in list(fig_colors.keys()) else 1]
                    lx += [[x1 + 10 * dx, x1 + 23 * dx]] if yy == "nino_mod" else \
                        [[x1 + (kk * 40 + 2) * dx, x1 + (kk * 40 + 15) * dx]]
                    ly += [[y2 - 5 * dy if yy == "nino_mod" else y1 + 5 * dy] * 2]
                    lz += [1]
                # legend line
                lc += ["k"]
                ls += ["-"]
                lw += [2]
                lx += [[x1 + 10 * dx, x1 + 23 * dx]]
                ly += [[y2 - 5 * dy] * 2]
                lz += [1]
            plot_type = "cur"
            if len(lx) > 0 and len(lx) == len(ly):
                put_in_dict(plot_data, copy__deepcopy(lc), *tuple_k + (str(plot_type) + "_c",))
                put_in_dict(plot_data, copy__deepcopy(ls), *tuple_k + (str(plot_type) + "_ls",))
                put_in_dict(plot_data, copy__deepcopy(lw), *tuple_k + (str(plot_type) + "_lw",))
                put_in_dict(plot_data, copy__deepcopy(lx), *tuple_k + (str(plot_type) + "_x",))
                put_in_dict(plot_data, copy__deepcopy(ly), *tuple_k + (str(plot_type) + "_y",))
                put_in_dict(plot_data, copy__deepcopy(lz), *tuple_k + (str(plot_type) + "_z",))
            # -- shading
            la, lc, lx, ly1, ly2, lz = [], [], [], [], [], []
            for yy in to_plot[dia][reg][det]["year"].values:
                if yy not in proc_ye["nino_ext"] + proc_ye["nino_mod"]:
                    continue
                da = copy__deepcopy(to_plot[dia][reg][det]).sel(indexers={"year": yy})
                la += [0.3]
                lc += [fig_colors[str(yy)] if str(yy) in list(fig_colors.keys()) else
                       (fig_colors["nino_mod"] if yy in proc_ye["nino_mod"] else fig_colors["other"])]
                lx += [da["month"].values]
                ly1 += [da.min(dim="dataset").values]
                ly2 += [da.max(dim="dataset").values]
                lz += [1]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                la += [0.3]
                lc += ["k"]
                lx += [[x1 + 10 * dx, x1 + 23 * dx]]
                ly1 += [[y2 - (8 + 5 + 3) * dy] * 2]
                ly2 += [[y2 - (8 + 5 - 3) * dy] * 2]
                lz += [1]
            plot_type = "sha"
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
                for kk, yy in enumerate(list_leg):
                    lc += [fig_colors[yy] if yy in list(fig_colors.keys()) else "cyan"]
                    lf += [15]
                    lh += ["left"]
                    lt += [fig_titles[yy] if yy in list(fig_titles.keys()) else yy]
                    lv += ["center"]
                    lx += [x1 + 22 * dx if yy == "nino_mod" else x1 + (kk * 40 + 17) * dx]
                    ly += [y2 - 5 * dy if yy == "nino_mod" else y1 + 5 * dy]
                    lz += [1]
                # legend line / shading
                for kk, mm in enumerate(["multi-obs mean", "multi-obs range"]):
                    lc += ["k"]
                    lf += [15]
                    lh += ["left"]
                    lt += [mm]
                    lv += ["center"]
                    lx += [x1 + 25 * dx ]
                    ly += [y2 - (8 * kk + 5) * dy]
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
e21_time_series_anomalies_multiobs_value_vs_detrend_plot()
