# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure:
#      - Time series of variables with trend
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

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.plots.panels import default_plot
from perspective.plots.templates import fig_basic
from perspective.tools import check_dict_levels, none_to_default, put_in_dict, read_from_dict
from perspective.wrapper.numpy_tools import get_time_plot
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.xarray_base import cf_dim_to_dim, mean_weighted, polyval
from perspective.wrapper.xarray_tools import internanual_anomalies
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Default arguments
# ---------------------------------------------------------------------------------------------------------------------#
default = {
    #
    # -- Data
    #
    # list of diagnostics: list[str]
    "data_diagnostics": ["sosstsst", "sozotaux", "t300", "d020", "sohefldo"],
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
        "d020": ["pequ", "n40e", "n34e", "n30e"],  # ["tilt"],
        "sohefldo": ["pequ", "n40e", "n34e", "n30e"],
        "sossheig": ["pequ", "n40e", "n34e", "n30e"],  # ["tilt"],
        "sosstsst": ["pequ", "n40e", "n34e", "n30e"],
        "sozotaux": ["pequ", "n40e", "n34e", "n30e"],  # ["peqw"],
        "t300": ["pequ", "n40e", "n34e", "n30e"],  # ["tilt"],
    },
    # region used for normalization for each variable: dict[str, str]
    "proc_region_norm": {
        "d020": "pequ",
        "sohefldo": "n34e",
        "sossheig": "pequ",
        "sosstsst": "n34e",
        "sozotaux": "n40e",  # "pequ",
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
        "panel_01": {"x_delt": 2, "x_size": 16, "y_delt": 1, "y_size": 8},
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
        "d020--n30e": {
            "panel_01": {
                "lim": [-60, 60],
                "nam": "",
                "tic": list(range(-60, 61, 30)),
            },
        },
        "d020--n34e": {
            "panel_01": {
                "lim": [-60, 60],
                "nam": "",
                "tic": list(range(-60, 61, 30)),
            },
        },
        "d020--n40e": {
            "panel_01": {
                "lim": [-60, 60],
                "nam": "",
                "tic": list(range(-60, 61, 30)),
            },
        },
        "d020--pequ": {
            "panel_01": {
                "lim": [-30, 30],
                "nam": "",
                "tic": list(range(-30, 31, 15)),
            },
        },
        "sohefldo--n30e": {
            "panel_01": {
                "lim": [-100, 100],
                "nam": "",
                "tic": list(range(-100, 101, 50)),
            },
        },
        "sohefldo--n34e": {
            "panel_01": {
                "lim": [-100, 100],
                "nam": "",
                "tic": list(range(-100, 101, 50)),
            },
        },
        "sohefldo--n40e": {
            "panel_01": {
                "lim": [-100, 100],
                "nam": "",
                "tic": list(range(-100, 101, 50)),
            },
        },
        "sohefldo--pequ": {
            "panel_01": {
                "lim": [-50, 50],
                "nam": "",
                "tic": list(range(-50, 51, 25)),
            },
        },
        "sosstsst--n30e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--n40e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "sosstsst--pequ": {
            "panel_01": {
                "lim": [-2, 2],
                "nam": "",
                "tic": list(range(-2, 3, 1)),
            },
        },
        "sozotaux--n30e": {
            "panel_01": {
                "lim": [-6, 6],
                "nam": "",
                "tic": list(range(-6, 7, 3)),
            },
        },
        "sozotaux--n34e": {
            "panel_01": {
                "lim": [-6, 6],
                "nam": "",
                "tic": list(range(-6, 7, 3)),
            },
        },
        "sozotaux--n40e": {
            "panel_01": {
                "lim": [-6, 6],
                "nam": "",
                "tic": list(range(-6, 7, 3)),
            },
        },
        "sozotaux--pequ": {
            "panel_01": {
                "lim": [-3, 3],
                "nam": "",
                "tic": [round(k / 10, 1) for k in range(-30, 31, 15)],
            },
        },
        "t300--n30e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--n34e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--n40e": {
            "panel_01": {
                "lim": [-4, 4],
                "nam": "",
                "tic": list(range(-4, 5, 2)),
            },
        },
        "t300--pequ": {
            "panel_01": {
                "lim": [-2, 2],
                "nam": "",
                "tic": list(range(-2, 3, 1)),
            },
        },
        "time": {
            "panel_01": {
                "lim": [1970, 2028],
                "nam": "",
                "nbr_minor": 1,
                "tic": list(range(1970, 2027, 10)),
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
        "peqe": "East EP [5S/N ; 80-155$^\circ$W]",
        "pequ": "EP [5S/N ; 120$^\circ$E-80$^\circ$W]",
        "peqw": "West EP [5S/N ; 120$^\circ$E-155$^\circ$W]",
        "tilt": "East minus West EP",
        # variables
        "d020": "D20A (m)",
        "sohefldo": "NHFA (W.m$^{-2}$)",
        "sosstsst": "SSTA ($^\circ$C)",
        "sozotaux": "TauxA (10$^{-2}$ Pa)",
        "t300": "T300A ($^\circ$C)",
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
def e18_time_series_anomalies_trend_plot(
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
            # anomalies
            da = internanual_anomalies(da)
            if dia == "sozotaux":
                da *= 100
            # save
            put_in_dict(dict_anom_norm, copy__deepcopy(da), dat, dia)
    # -- region average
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
                put_in_dict(dict_anom_norm_reg, copy__deepcopy(da_o).compute(), dat, dia, reg)
    # min-max
    dict_min_max = {}
    for dat in list(dict_anom_norm_reg.keys()):
        for dia in list(dict_anom_norm_reg[dat].keys()):
            for reg, da in dict_anom_norm_reg[dat][dia].items():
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
    for dat in list(dict_anom_norm_reg.keys()):
        list_dia = list(dict_anom_norm_reg[dat].keys())
        for ii, dia in enumerate(list_dia):
            list_reg = list(dict_anom_norm_reg[dat][dia].keys())
            for jj, reg in enumerate(list_reg):
                pan = str(panel.split("_")[0]) + "_" + str(int(panel.split("_")[-1]) + jj).zfill(2)
                grp = str(group.split("_")[0]) + "_" + str(int(group.split("_")[-1]) + ii).zfill(2)
                tuple_k = (dat, grp, pan)
                print(dat.ljust(10), dia.ljust(10), reg.ljust(5), tuple_k)
                # panel size
                tk = tuple_k[:-2]
                if not check_dict_levels(figure_panel_size, *tk + (pan,)):
                    put_in_dict(figure_panel_size, copy__deepcopy(fig_panel_size[panel]), *tk + (pan,))
                    for k1, k2 in fig_panel_size.items():
                        if k1[:6] != "panel_" and not check_dict_levels(figure_panel_size, *tk + (k1,)):
                            put_in_dict(figure_panel_size, k2, *tk + (k1,))
                # panel axes definition
                l1, l2 = ["x_", "y_"], ["time", "--".join([dia, reg])]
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
                    put_in_dict(plot_data, fig_titles[reg], *tuple_k + ("title_col",))
                if jj == 0:
                    put_in_dict(plot_data, fig_titles[dia], *tuple_k + ("title_row",))
                # -- curve
                lc, ls, lw, lx, ly, lz = [], [], [], [], [], []
                da = copy__deepcopy(dict_anom_norm_reg[dat][dia][reg])
                dim_t = cf_dim_to_dim(da, "T")
                p = da.polyfit(dim_t, 1)
                trend = p["polyfit_coefficients"].sel(indexers={"degree": 1}).values * 1e9 * 60 * 60 * 24 * 36525
                time = get_time_plot(da[dim_t].to_index())
                lc += ["r"]
                ls += ["-"]
                lw += [2]
                lx += [time]
                ly += [da.values]
                lz += [2]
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
                    # trend
                    lc += ["k"]
                    ls += ["-"]
                    lw += [2]
                    lx += [time]
                    ly += [polyval(da[dim_t], p["polyfit_coefficients"], degree_dim="degree").values]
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
                    # trend
                    lc += ["k"]
                    lf += [15]
                    lh += ["right"]
                    val = "{0:.2f}".format(round(float(trend), 2)) if abs(trend) < 10 else (
                        "{0:.1f}".format(round(float(trend), 1)) if abs(trend) < 100 else str(int(round(float(trend)))))
                    lt += ["trend = " + str(val) + " century$^{-1}$"]
                    lv += ["center"]
                    lx += [x2 - 2 * dx]
                    ly += [y1 + 5 * dy if dia in ["sosstsst"] else y2 - 5 * dy]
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
e18_time_series_anomalies_trend_plot()
