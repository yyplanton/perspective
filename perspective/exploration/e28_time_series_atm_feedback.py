# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Time series of decadal variability of the atmospheric feedbacks (SSTA-OLRA, SSTA-PRA, SSTA-TauxA)
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from datetime import datetime
from os.path import dirname as os__path__dirname
from os.path import join as os__path__join
import sys
from typing import Literal

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot, pandas
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import linear_regression_slope
from perspective.wrapper.xarray_base import cf_dim_to_dim, concatenate, mean_weighted, polyval
from perspective.wrapper.xarray_tools import numpy__array, detrend, internanual_anomalies
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sst", "olr", "prc", "taux"],
    # "data_diagnostics": ["sst", "olr"],
    # dictionary of observational datasets desired for each diagnostic: dict[str, list[str]]
    "data_observational_datasets":  {
        "olr": ["NOAA-OLRv03r00"],
        "prc": ["CMAP", "GPCPv2.3"],
        "sst": ["COBE2", "HadISST", "GODAS", "ORAS5"],
        # "taux": ["CMEMS-Wind", "GODAS", "ORAS5"],
        "taux": ["GODAS", "ORAS5"],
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
        "equa": {"X": (100, 300), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "n40e": {"X": (160, 210), "Y": (-5, 5)},
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "olr": ["n40e"],
        "prc": ["n40e"],
        "sst": ["n34e"],
        "taux": ["n40e"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "equa",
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
        "panel_01": {"x_delt": 2, "x_size": 32, "y_delt": 3, "y_size": 16},
    },
    # colors
    "fig_colors": {},
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {
        "sst--n34e___olr--n40e": {
            "panel_01": {
                "lim": [-15.2, -12.8],
                "nam": "W.m$^{-2}$.K$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(-152, -127, 6)],
            },
        },
        "sst--n34e___prc--n40e": {
            "panel_01": {
                "lim": [1.8, 3.0],
                "nam": "mm.day$^{-1}$.K$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(18, 31, 3)],
            },
        },
        "sst--n34e___taux--n40e": {
            "panel_01": {
                "lim": [10.5, 14.9],
                "nam": "10$^{-3}$ Pa.K$^{-1}$",
                "tic": [round(k / 10, 1) for k in range(105, 150, 11)],
            },
        },
        "year": {
            "panel_01": {
                "lab": [str(k) for k in range(1990, 2016, 5)],
                "lim": [1989, 2016],
                "nam": "",
                "nbr_minor": 4,
                "tic": list(range(1990, 2016, 5)),
            },
        },
    },
    # titles
    "fig_titles": {
        "ano___sst--n34e___olr--n40e": "N4 OLRA onto N3.4 SSTA",
        "ano___sst--n34e___prc--n40e": "N4 PRA onto N3.4 SSTA",
        "ano___sst--n34e___taux--n40e": "N4 TauxA onto N3.4 SSTA",
        "det___sst--n34e___olr--n40e": "det. N4 OLRA onto N3.4 SSTA",
        "det___sst--n34e___prc--n40e": "det. N4 PRA onto N3.4 SSTA",
        "det___sst--n34e___taux--n40e": "det. N4 TauxA onto N3.4 SSTA",
        "olr": "OLRA",
        "prc": "PRA",
        "sst--n34e": "SSTA",
        "taux": "TauxA",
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
def e28_time_series_atm_feedback_plot(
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
    t1 = datetime.now()
    # values_netcdf = {"diagnostic": {"dataset": DataArray}}
    values_netcdf, metadata_netcdf = reader_netcdf(
        data_diagnostics=data_diagnostics, data_observational_datasets=data_observational_datasets,
        data_region={"X": (139, 286), "Y": (-6, 6)})
    print("reader_netcdf", list(values_netcdf.keys()))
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
    # -- interannual anomalies
    dict_anom = {}
    for dia in list(values_netcdf.keys()):
        for dat in list(values_netcdf[dia].keys()):
            # array
            da = copy__deepcopy(values_netcdf[dia][dat])
            # dimensions
            dim_t = cf_dim_to_dim(da, "T")
            years = da[dim_t].dt.year.values
            # compute anomalies relative to 20-year sliding window
            y1, y2 = years[0], years[-1]
            dy = 10
            list_year = list(range(y1 + dy, y2 + 1 - dy))
            for yea in list_year:
                da_o = da.sel(indexers={dim_t: slice(str(yea - dy) + "-01-01", str(yea + dy - 1) + "-12-31")})
                # anomalies
                da_o = internanual_anomalies(da_o)
                put_in_dict(dict_anom, copy__deepcopy(da_o), "ano", dia, dat, yea)
                # detrend
                da_o = detrend(da_o, dim=dim_t)
                put_in_dict(dict_anom, copy__deepcopy(da_o), "det", dia, dat, yea)
    # -- region average
    dict_anom_reg = {}
    for typ in list(dict_anom.keys()):
        for dia in list(dict_anom[typ].keys()):
            for dat in list(dict_anom[typ][dia].keys()):
                for yea in list(dict_anom[typ][dia][dat].keys()):
                    # array
                    da = copy__deepcopy(dict_anom[typ][dia][dat][yea])
                    # dimensions
                    dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                    for reg in proc_region[dia.split("--")[0]]:
                        l2 = ["peqe", "peqw"] if reg == "tilt" else [reg]
                        da_o = None
                        for re2 in l2:
                            # select region
                            kw = {k2: slice(*proc_region_definition[re2][k1]) for k1, k2 in
                                  zip(["X", "Y"], [dim_x, dim_y])
                                  if k1 in list(proc_region_definition[re2].keys())}
                            da_t = da.sel(indexers=kw)
                            # horizontal average
                            da_t = mean_weighted(da_t, dim=("X", "Y"), skipna=True)
                            # compute region diff
                            da_o = copy__deepcopy(da_t) if da_o is None else da_o - da_t
                        # save
                        put_in_dict(dict_anom_reg, copy__deepcopy(da_o), typ, "--".join([dia, reg]), dat, yea)
    # compute atm feedback
    regression = {}
    print("regression")
    for typ in list(dict_anom_reg.keys()):
        for dia_x in list(dict_anom_reg[typ].keys()):
            if "sst" not in dia_x:
                continue
            for dat_x in list(dict_anom_reg[typ][dia_x].keys()):
                if typ not in list(dict_anom_reg.keys()):
                    continue
                for dia_y in list(dict_anom_reg[typ].keys()):
                    if dia_y.split("--")[0] not in ["olr", "prc", "taux"] or (
                            dia_y.split("--")[0] in ["olr", "prc"] and dat_x in ["GODAS", "ORAS5"]):
                        continue
                    for dat_y in list(dict_anom_reg[typ][dia_y].keys()):
                        if dia_y.split("--")[0] != "taux" or (dia_y.split("--")[0] == "taux" and dat_x == dat_y) or (
                                dia_y.split("--")[0] == "taux" and dat_x not in ["GODAS", "ORAS5"] and
                                dat_y not in ["GODAS", "ORAS5"]):
                            pass
                        else:
                            continue
                        # if not (dia_y.split("--")[0] == "taux" and dat_x == dat_y) and not (
                        #         dia_y.split("--")[0] == "taux" and
                        #         (dat_x not in ["GODAS", "ORAS5"] and dat_y not in ["GODAS", "ORAS5"])):
                        #     continue
                        print(typ, dia_x, dat_x.ljust(14), dia_y.ljust(4), dat_y)
                        list_year = sorted(list(set(list(dict_anom_reg[typ][dia_x][dat_x].keys())) &
                                                set(list(dict_anom_reg[typ][dia_y][dat_y].keys()))))
                        for yea in list_year:
                            # arrays
                            da_x = copy__deepcopy(dict_anom_reg[typ][dia_x][dat_x][yea])
                            da_y = copy__deepcopy(dict_anom_reg[typ][dia_y][dat_y][yea])
                            # dimensions
                            dim_t = cf_dim_to_dim(da_y, "T")
                            # slope of the linear regression
                            da_o = linear_regression_slope(da_x, da_y, dim=dim_t)
                            # save
                            lk = ("___".join([typ, dia_x, dia_y]), "___".join([dat_x, dat_y]), yea)
                            put_in_dict(regression, copy__deepcopy(da_o), *lk)
    # concatenate
    to_plot = {}
    for dia in list(regression.keys()):
        # concatenate datasets
        da_o = ()
        for dat in list(regression[dia].keys()):
            # concatenate epochs
            list_years = sorted(list(regression[dia][dat].keys()))
            da = concatenate(tuple(regression[dia][dat][yea] for yea in list_years), "year")
            da_o += (da.assign_coords({"year": numpy__array(list_years)}),)
        da_o = concatenate(da_o, "dataset").compute()
        # average
        print("concatenate", dia.rjust(28), da_o.shape, da_o.dims)
        print(dia.rjust(40), "{0:.2f}".format(round(float(da_o.min(skipna=True)), 2)).rjust(10),
              "{0:.2f}".format(round(float(da_o.max(skipna=True)), 2)).rjust(10))
        # save
        put_in_dict(to_plot, copy__deepcopy(da_o), dia)
    #
    # -- Organize data for plot
    #
    # x/y values for scatterplot
    figure_axes, figure_panel_size, plot_data = {}, {}, {}
    # panel 01: time series
    panel = "panel_01"
    print("time series", panel)
    for typ in ["ano", "det"]:
        list_dia = sorted(list(set([k for k in list(to_plot.keys()) if k.split("___")[0] == typ])),
                          key=lambda s: s.lower())
        for ii, dia in enumerate(list_dia):
            pan = copy__deepcopy(panel)
            grp = copy__deepcopy(dia)
            tuple_k = (typ, grp, pan)
            print(dia.ljust(20), tuple_k)
            # panel size
            tk = tuple_k[:-2]
            if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                for k1, k2 in fig_panel_size.items():
                    if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                        put_in_dict(figure_panel_size, k2, *tk + (k1,))
            # panel axes definition
            l1, l2 = ["x_", "y_"], ["year", "___".join(dia.split("___")[1:])]
            for vv, dd in zip(l1, l2):
                if check_dict_levels(fig_ticks, dd, panel):
                    for k1, k2 in fig_ticks[dd][panel].items():
                        k3 = str(vv) + str(k1)
                        if check_dict_levels(figure_axes, *tuple_k + (k3,)):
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
            if ii == 0:
                val = "atm. feedbacks"
                put_in_dict(plot_data, val, *tuple_k + ("title_col",))
            val = fig_titles[dia] if dia in list(fig_titles.keys()) else copy__deepcopy(dia)
            put_in_dict(plot_data, val, *tuple_k + ("title_row",))
            # -- curve
            da = copy__deepcopy(to_plot[dia])
            coeff = da.polyfit("year", 1)["polyfit_coefficients"]
            lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
            lc += ["k"]
            ls += ["-"]
            lw += [2]
            lx += [da["year"].values]
            ly += [da.mean(dim="dataset", skipna=True).values]
            lz += [2]
            lc += ["r"]
            ls += ["-"]
            lw += [2]
            lx += [da["year"].values]
            ly += [polyval(da["year"], coeff, degree_dim="degree").mean(dim="dataset", skipna=True).values]
            lz += [4]
            legend = ["obs. mean"]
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
                for k, v in enumerate(legend):
                    lc += ["k"]
                    ls += ["-"]
                    lw += [2]
                    lx += [[x2 - 12 * dx, x2 - 2 * dx]]
                    ly += [[y1 + (k * 8 + 5) * dy] * 2]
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
            la += [0.3]
            lc += ["k"]
            lx += [da["year"].values]
            ly1 += [da.min(dim="dataset", skipna=True).values]
            ly2 += [da.max(dim="dataset", skipna=True).values]
            lz += [2]
            legend += ["obs. range"]
            if isinstance(do_legend, bool) and do_legend:
                df = read_from_dict(figure_panel_size, *tk)
                x1, x2, y1, y2 = dt["x_lim"] + dt["y_lim"]
                dx = (x2 - x1) * default_plot["size_x"] / (100 * df[pan]["x_size"] * df["frac"]["x"])
                dy = (y2 - y1) * default_plot["size_y"] / (100 * df[pan]["y_size"] * df["frac"]["y"])
                # legend
                for k, v in enumerate(legend):
                    if "range" in v:
                        la += [0.3]
                        lc += ["k"]
                        lx += [[x2 - 12 * dx, x2 - 2 * dx]]
                        ly1 += [[y1 + (k * 8 + 5 + 3) * dy] * 2]
                        ly2 += [[y1 + (k * 8 + 5 - 3) * dy] * 2]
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
                for k, v in enumerate(legend):
                    lc += ["k"]
                    lf += [15]
                    lh += ["right"]
                    lt += [v]
                    lv += ["center"]
                    lx += [x2 - 14 * dx]
                    ly += [y1 + (k * 8 + 5) * dy]
                # trend
                coeff = coeff.sel(indexers={"degree": 1}).values * 100
                lc += ["r"]
                lf += [15]
                lh += ["left"]
                lt += ["trend = " + "{0:.1f}".format(round(float(coeff.mean()), 1)) + " (" +
                       "{0:.1f}".format(round(float(coeff.min()), 1)) + " to " +
                       "{0:.1f}".format(round(float(coeff.max()), 1)) + ") century$^{-1}$"]
                lv += ["center"]
                lx += [x1 + 15 * dx]
                ly += [y2 - 6 * dy]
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
    delta_t = datetime.now() - t1
    hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
    mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
    ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
    print("plot", ":".join([hh, mm, ss]))
    # output plot directory (relative to current file directory)
    figure_directory = "/".join(os__path__dirname(__file__).split("/")[:-2]) + "/figures"
    # figure name
    figure_name = __file__.split("/")[-1].split(".")[0]
    # figure loop
    for dia in sorted(list(plot_data.keys()), key=lambda s: s.lower()):
        # list plot names
        list_names = list(plot_data[dia].keys())
        # path to output figure
        figure_name_and_path = os__path__join(figure_directory, figure_name + "_".join(("", dia)))
        # plot
        fig_basic(plot_data[dia], list_names, 1, figure_axes[dia], fig_format, figure_name_and_path,
                  figure_panel_size[dia], fig_title_bool=True, panel_param=panel_param)
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e28_time_series_atm_feedback_plot()
