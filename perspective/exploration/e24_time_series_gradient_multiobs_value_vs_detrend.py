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
from perspective.wrapper.statistics import numpy__array, correlation_pearson
from perspective.wrapper.xarray_base import xarray, cf_dim_to_dim, concatenate, mean_weighted
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "ssh": ["GODAS", "ORAS5"],
        "sst": ["GODAS", "ORAS5"],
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
        "equa": {"X": (140, 285), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "d020": ["pequ", "peqw", "peqe"],  # ["tilt"],
        "nhf": ["n34e"],
        "ssh": ["pequ", "peqw", "peqe"],  # ["tilt"],
        "sst": ["n34e"],
        "taux": ["pequ", "peqw"],  # ["peqw"],
        "t300": ["pequ", "peqw", "peqe"],  # ["tilt"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "pequ",
        "nhf": "n34e",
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
        "lon_grad10": {
            "panel_01": {
                "lim": [160, 280],
                "nam": "",
                "tic": list(range(160, 281, 30)),
            },
        },
        "lon_grad15": {
            "panel_01": {
                "lim": [150, 270],
                "nam": "",
                "tic": list(range(150, 271, 30)),
            },
        },
        "lon_grad20": {
            "panel_01": {
                "lim": [150, 270],
                "nam": "",
                "tic": list(range(150, 271, 30)),
            },
        },
        "lon_grad25": {
            "panel_01": {
                "lim": [160, 260],
                "nam": "",
                "tic": list(range(160, 261, 25)),
            },
        },
        "lon_grad30": {
            "panel_01": {
                "lim": [160, 260],
                "nam": "",
                "tic": list(range(160, 261, 25)),
            },
        },
        "lon_grad35": {
            "panel_01": {
                "lim": [170, 250],
                "nam": "",
                "tic": list(range(170, 251, 20)),
            },
        },
        "lon_grad40": {
            "panel_01": {
                "lim": [170, 250],
                "nam": "",
                "tic": list(range(170, 251, 20)),
            },
        },
        "lon_grad45": {
            "panel_01": {
                "lim": [180, 240],
                "nam": "",
                "tic": list(range(180, 241, 15)),
            },
        },
        "lon_grad50": {
            "panel_01": {
                "lim": [180, 240],
                "nam": "",
                "tic": list(range(180, 241, 15)),
            },
        },
        "lon_sst280": {
            "panel_01": {
                "lim": [160, 280],
                "nam": "",
                "tic": list(range(160, 281, 30)),
            },
        },
        "lon_sst285": {
            "panel_01": {
                "lim": [160, 280],
                "nam": "",
                "tic": list(range(140, 281, 30)),
            },
        },
        "lon_sst290": {
            "panel_01": {
                "lim": [160, 240],
                "nam": "",
                "tic": list(range(140, 241, 20)),
            },
        },
        "lon_sst295": {
            "panel_01": {
                "lim": [140, 240],
                "nam": "",
                "tic": list(range(140, 241, 25)),
            },
        },
        "max_grad10": {
            "panel_01": {
                "lim": [0.2, 1.8],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(2, 19, 4)],
            },
        },
        "max_grad15": {
            "panel_01": {
                "lim": [0.4, 2.0],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(4, 21, 4)],
            },
        },
        "max_grad20": {
            "panel_01": {
                "lim": [0.6, 2.2],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(6, 23, 4)],
            },
        },
        "max_grad25": {
            "panel_01": {
                "lim": [0.6, 2.6],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(6, 27, 5)],
            },
        },
        "max_grad30": {
            "panel_01": {
                "lim": [0.7, 3.1],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(7, 32, 6)],
            },
        },
        "max_grad35": {
            "panel_01": {
                "lim": [0.9, 3.3],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(9, 34, 6)],
            },
        },
        "max_grad40": {
            "panel_01": {
                "lim": [0.8, 3.6],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(8, 37, 7)],
            },
        },
        "max_grad45": {
            "panel_01": {
                "lim": [0.8, 4.0],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(8, 41, 8)],
            },
        },
        "max_grad50": {
            "panel_01": {
                "lim": [0.7, 4.3],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(7, 44, 9)],
            },
        },
        "max_sst280": {
            "panel_01": {
                "lim": [0., 3.2],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(0, 33, 8)],
            },
        },
        "max_sst285": {
            "panel_01": {
                "lim": [0., 3.2],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(0, 33, 8)],
            },
        },
        "max_sst290": {
            "panel_01": {
                "lim": [0.6, 2.6],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(6, 27, 5)],
            },
        },
        "max_sst295": {
            "panel_01": {
                "lim": [-1.8, 1.8],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-18, 19, 9)],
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
        # variable
        "grad10": "max $\\Delta_{x}$ (10$^\\circ$)",
        "grad15": "max $\\Delta_{x}$ (15$^\\circ$)",
        "grad20": "max $\\Delta_{x}$ (20$^\\circ$)",
        "grad25": "max $\\Delta_{x}$ (25$^\\circ$)",
        "grad30": "max $\\Delta_{x}$ (30$^\\circ$)",
        "grad35": "max $\\Delta_{x}$ (35$^\\circ$)",
        "grad40": "max $\\Delta_{x}$ (40$^\\circ$)",
        "grad45": "max $\\Delta_{x}$ (45$^\\circ$)",
        "grad50": "max $\\Delta_{x}$ (50$^\\circ$)",
        "lon": "longitude ($^\\circ$E)",
        "max": "value ($^\\circ$C)",
        "sst280": "iso(28.0$^\\circ$C)",
        "sst285": "iso(28.5$^\\circ$C)",
        "sst290": "iso(29.0$^\\circ$C)",
        "sst295": "iso(29.5$^\\circ$C)",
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
def e24_time_series_gradient_multiobs_value_vs_detrend_plot(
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
    # -- gradient
    var_new = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            if dat == "GODAS":
                da = da.where(da < 1000).where(da > -1000)
            if dia == "sst" and float(da.max(skipna=True).values) > 100:
                da -= 273.15
            elif dia == "ssh":
                da *= 10
            elif dia == "taux":
                da *= 100
            # dimensions
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # meridional average
            reg = "equa"
            kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition[reg].keys())}
            da = da.sel(indexers=kw)
            da = mean_weighted(da, dim="Y", skipna=True)
            # compute gradient using dlon boxes
            # for dlon in range(30, 51, 5):
            for dlon in range(30, 41, 5):
                grad = da.rolling(dim={dim_x: dlon}, center=False, min_periods=dlon).mean()
                grad = grad - grad.shift(shifts={dim_x: -dlon})
                # location of the maximum gradient
                idx = grad.argmax(dim=dim_x)
                da_o1 = grad[dim_x].isel(indexers={dim_x: idx})
                # maximum gradient
                da_o2 = grad.max(dim=dim_x)
                # save
                put_in_dict(var_new, da_o1.compute(), "lon_grad" + str(dlon), dat)
                put_in_dict(var_new, da_o2.compute(), "max_grad" + str(dlon), dat)
    # -- isotherm
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            if dat == "GODAS":
                da = da.where(da < 1000).where(da > -1000)
            if dia == "sst" and float(da.max(skipna=True).values) > 100:
                da -= 273.15
            elif dia == "ssh":
                da *= 10
            elif dia == "taux":
                da *= 100
            # dimensions
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # meridional average
            reg = "equa"
            kw = {k2: slice(*proc_region_definition[reg][k1]) for k1, k2 in zip(["X", "Y"], [dim_x, dim_y])
                  if k1 in list(proc_region_definition[reg].keys())}
            da = da.sel(indexers=kw)
            da = mean_weighted(da, dim="Y", skipna=True)
            # zonal smoothing
            da_t = da.rolling(dim={dim_x: 15}, center=True).mean()
            # locate isotherm
            for iso in range(280, 291, 5):
                dlon = 30
                # Easternmost longitude where SST >= target
                da_o1 = da_t[dim_x].where(da_t >= iso / 10).max(dim=dim_x)
                # Check whether all longitudes are above or below the target
                all_above = (da_t >= iso / 10).where(da_t.notnull(), True).all(dim=dim_x)
                all_below = (da_t < iso / 10).where(da_t.notnull(), True).all(dim=dim_x)
                # Select the appropriate longitude
                # da_o1 = xarray.where(all_above, da_t[dim_x].max() - dlon,
                #                      xarray.where(all_below, da_t[dim_x].min() + dlon, da_o1))
                da_o1 = xarray.where(all_above, da_t[dim_x].max(),
                                     xarray.where(all_below, da_t[dim_x].min(), da_o1))
                # gradient around isotherm
                da_o2 = da.rolling(dim={dim_x: dlon}, center=False, min_periods=dlon).mean()
                da_o2 = da_o2 - da_o2.shift(shifts={dim_x: -dlon})
                da_o2 = da_o2.sel(indexers={dim_x: da_o1})
                # save
                put_in_dict(var_new, da_o1.compute(), "lon_" + str(dia) + str(iso), dat)
                put_in_dict(var_new, da_o2.compute(), "max_" + str(dia) + str(iso), dat)
    # -- correlation
    print("correlation")
    list_v = sorted([k for k in list(var_new.keys()) if k.split("_")[0] == "lon"], key=lambda s: s.lower())
    dict_corr = {}
    for ii, dia1 in enumerate(list_v[:-1]):
        for dia2 in list_v[ii + 1:]:
            for dat in list(var_new[dia1].keys()):
                if dat not in list(var_new[dia2].keys()):
                    continue
                # arrays
                da1, da2 = copy__deepcopy(var_new[dia1][dat]), copy__deepcopy(var_new[dia2][dat])
                # dimension
                dim_t = cf_dim_to_dim(da1, "T")
                # correlation
                corr = float(correlation_pearson(da1, da2, dim=dim_t).values)
                # save
                put_in_dict(dict_corr, [corr], "--".join([dia1, dia2]))
    dict_corr = {k: abs(float(numpy__array(v).mean())) for k, v in dict_corr.items()}
    dict_corr = dict(sorted(dict_corr.items(), key=lambda item: item[1]))
    for k in list(dict_corr.keys()):
        print(str(k).rjust(20), "{0:.3f}".format(round(dict_corr[k], 3)).rjust(6))
    # -- splice time series
    var_new_spliced = {}
    for dia in list(var_new.keys()):
        for dat in list(var_new[dia].keys()):
            # array
            da = copy__deepcopy(var_new[dia][dat])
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
            put_in_dict(var_new_spliced, copy__deepcopy(da_o), dia, dat)
    # -- regroup datasets
    to_plot = {}
    for dia in sorted(list(var_new_spliced.keys()), key=lambda s: s.lower()):
        # array
        da = concatenate(tuple(da for da in var_new_spliced[dia].values()), dim="dataset")
        # save
        put_in_dict(to_plot, da.compute(), dia)
    # min-max
    for dia in sorted(list(to_plot.keys()), key=lambda s: s.lower()):
        da = to_plot[dia]
        print(dia.ljust(10), "{0:.2f}".format(round(float(da.min().values), 2)).rjust(10),
              "{0:.2f}".format(round(float(da.max().values), 2)).rjust(10))
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    group, panel = "group_01", "panel_01"
    print("time series", panel)
    list_dia1 = sorted([k for k in list(to_plot.keys()) if k.split("_")[0] == "lon"], key=lambda s: s.lower())
    for ii, dia1 in enumerate(list_dia1):
        list_dia2 = [k for k in [dia1, dia1.replace("lon_", "max_")] if k in list(to_plot.keys())]
        for jj, dia2 in enumerate(list_dia2):
            pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
            grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
            tuple_k = (str(data_diagnostics[0]), grp, pan)
            print(dia1.ljust(10), dia2.ljust(10), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["month", dia2]
            for vv, d1 in zip(l1, l2):
                if check_dict_levels(fig_ticks, d1, panel):
                    for k1, k2 in fig_ticks[d1][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
                            continue
                        tmp = copy__deepcopy(k2)
                        if k3 == "x_nam" and dia1 != list_dia1[-1]:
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
                put_in_dict(plot_data, fig_titles[dia2.split("_")[0]], *tuple_k + ("title_col",))
            if jj == 0:
                put_in_dict(plot_data, fig_titles[dia2.split("_")[1]], *tuple_k + ("title_row",))
            # -- curve
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            for yy in to_plot[dia2]["year"].values:
                if yy not in proc_ye["nino_ext"] + proc_ye["nino_mod"]:
                    continue
                da = copy__deepcopy(to_plot[dia2]).sel(indexers={"year": yy})
                lc += [fig_colors[str(yy)] if str(yy) in list(fig_colors.keys()) else
                       (fig_colors["nino_mod"] if yy in proc_ye["nino_mod"] else fig_colors["other"])]
                ls += [fig_linestyles[str(yy)]
                       if str(yy) in list(fig_linestyles.keys()) else
                       (fig_linestyles["nino_mod"] if yy in proc_ye["nino_mod"] else fig_linestyles["other"])]
                lw += [2 if str(yy) in list(fig_colors.keys()) else 1]
                lx += [da["month"].values]
                ly += [da.mean(dim="dataset", skipna=True).values]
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
            for yy in to_plot[dia2]["year"].values:
                if yy not in proc_ye["nino_ext"] + proc_ye["nino_mod"]:
                    continue
                da = copy__deepcopy(to_plot[dia2]).sel(indexers={"year": yy})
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
e24_time_series_gradient_multiobs_value_vs_detrend_plot()
