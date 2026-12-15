# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Figure: Scatterplot of 2026 vs. 1972, 1982, 1997, 2015
# Anomalies are normalized using a given box for all regions
# Can SSTA explain TauxA? Can TauxA explain HCA? Can HCA explain SSTA?
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from datetime import datetime
from os.path import dirname as os__path__dirname
import sys

# add local package directory (relative to current file directory) to sys
sys.path.insert(0, "/".join(os__path__dirname(__file__).split("/")[:-2]))
# local package
from perspective.tools import none_to_default, put_in_dict
from perspective.wrapper.processors import reader_netcdf
from perspective.wrapper.statistics import correlation_pearson, numpy__array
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
    "data_diagnostics": ["sosstsst", "sossheig", "sozotaux"],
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
    "proc_sp": 12,
    # select year
    "proc_ye": {},
    # region definitions: dict[str, dict[str, tuple[float]]]
    "proc_region_definition": {
        "gxe1": {"X": (180, 270), "Y": (-5, 5)},
        "gxw1": {"X": (120, 180), "Y": (-5, 5)},
        "n30e": {"X": (210, 270), "Y": (-5, 5)},
        "n34e": {"X": (190, 240), "Y": (-5, 5)},
        "peqe": {"X": (205, 280), "Y": (-5, 5)},
        "pequ": {"X": (120, 280), "Y": (-5, 5)},
        "peqw": {"X": (120, 205), "Y": (-5, 5)},
        "ptau": {"X": (135, 225), "Y": (-5, 5)},
        "tron": {"Y": (-20, 20)}
    },
    # regions to compute for each variable: dict[str, list[str]]
    "proc_region": {
        "d020": ["grx1", "peqe"],  # ["n30e", "n34e", "peqe", "tilt"],
        "sohefldo": ["n30e", "n34e"],
        "sossheig": ["grx1", "peqe"],  # ["peqe"],  # ["n30e", "n34e", "peqe", "tilt"],
        "sosstsst": ["n34e"],  # ["n30e", "n34e"],
        "sozotaux": ["ptau"],  # ["pequ", "peqw"],
        "t300": ["grx1", "peqe"],  # ["n30e", "n34e", "peqe", "tilt"],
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
    "fig_panel_size": {},
    # colors
    "fig_colors": {},
    # line styles
    "fig_linestyles": {},
    # markers
    "fig_markers": {},
    # ticks
    "fig_ticks": {},
    # titles
    "fig_titles": {},
    # panel parameters (to modify default values in enso_evolution_with_cc.lib_plot.panels)
    "panel_param": {},
}
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Main
# ---------------------------------------------------------------------------------------------------------------------#
def e12_scatter_anomalies_norm_correlations_plot(
        data_diagnostics: list = None,
        data_observational_datasets: dict = None,
        proc_region: dict[str, list[str]] = None,
        proc_region_definition: dict[str, dict[str, tuple[float]]] = None,
        proc_region_norm: dict[str, str] = None,
        **kwargs):
    #
    # -- Set to default
    #
    data_diagnostics = none_to_default(data_diagnostics, default["data_diagnostics"])
    data_observational_datasets = none_to_default(data_observational_datasets, default["data_observational_datasets"])
    proc_region = none_to_default(proc_region, default["proc_region"])
    proc_region_definition = none_to_default(proc_region_definition, default["proc_region_definition"])
    proc_region_norm = none_to_default(proc_region_norm, default["proc_region_norm"])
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
                put_in_dict(dict_anom_norm_reg, copy__deepcopy(da_o), dat, dia, reg)
    #
    # -------------------- lag correlations --------------------
    #
    #
    # -- Link between HCA in different regions with SSTA
    #
    print("local HCA & SSTA")
    for dat in list(dict_anom_norm_reg.keys()):
        dict_r = {}
        t1 = datetime.now()
        print("local HCA & SSTA", dat, t1.strftime("%m/%d %H-%M"))
        for dia_x in list(dict_anom_norm[dat].keys()):
            if not ("d020" in dia_x or "sossheig" in dia_x or "t300" in dia_x):
                continue
            # array for 'x' values
            da = copy__deepcopy(dict_anom_norm[dat][dia_x]).compute()
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # select given month
            da = da.where((da[dim_t].dt.month >= 7) | (da[dim_t].dt.month == 1), drop=True)
            for dia_y in list(dict_anom_norm_reg[dat].keys()):
                if not (("d020" in dia_x or "sossheig" in dia_x or "t300" in dia_x) and "sosstsst" in dia_y):
                    continue
                for reg_y in list(dict_anom_norm_reg[dat][dia_y].keys()):
                    # array for 'y' values
                    da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y]).compute()
                    # select given month
                    da_y = da_y.where((da_y[dim_t].dt.month >= 7) | (da_y[dim_t].dt.month == 1), drop=True)
                    # region average
                    # for la in range(3, 11, 1):
                    if ' ':
                        la = 5
                        for lo1 in range(120, 236, 5):
                            for lo2 in range(lo1 + 50, 286, 5):
                                # mask outside region
                                da_x = da.sel(indexers={dim_x: slice(*(lo1, lo2)), dim_y: slice(*(-la, la))})
                                # horizontal average
                                da_x = mean_weighted(da_x, dim=[dim_y, dim_x], skipna=True)
                                # correlation with ENSO change
                                corr = float(correlation_pearson(da_x, da_y, dim=dim_t).values)
                                # save correlation
                                reg = "[" + str(abs(la)).rjust(2) + "S/N ; " + str(lo1) + "-" + str(lo2) + "E]"
                                put_in_dict(dict_r, [corr], reg)
        dict_r = {k: abs(float(numpy__array(v).mean())) for k, v in dict_r.items()}
        dict_r = dict(sorted(dict_r.items(), key=lambda item: item[1]))
        for thr in range(10, 99, 1):
            tmp = {k: v for k, v in dict_r.items() if v >= round(thr / 100, 2)}
            if len(list(tmp.keys())) > 500:
                dict_r = copy__deepcopy(tmp)
            else:
                break
        delta_t = datetime.now() - t1
        hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
        mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
        ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
        print("local HCA & SSTA", dat, str(hh) + ":" + str(mm) + ":" + str(ss))
        for k in list(dict_r.keys()):
            print("local HCA & SSTA", dat, k, "{0:.3f}".format(round(dict_r[k], 3)).rjust(6))
    print("zonal HCA & SSTA")
    for dat in list(dict_anom_norm_reg.keys()):
        dict_r = {}
        t1 = datetime.now()
        print("zonal HCA & SSTA", dat, t1.strftime("%m/%d %H-%M"))
        for dia_x in list(dict_anom_norm[dat].keys()):
            if not ("d020" in dia_x or "sossheig" in dia_x or "t300" in dia_x):
                continue
            # array for 'x' values
            da = copy__deepcopy(dict_anom_norm[dat][dia_x]).compute()
            dim_t = cf_dim_to_dim(da, "T")
            dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
            # select given month
            da = da.where((da[dim_t].dt.month >= 7) | (da[dim_t].dt.month == 1), drop=True)
            for dia_y in list(dict_anom_norm_reg[dat].keys()):
                if not (("d020" in dia_x or "sossheig" in dia_x or "t300" in dia_x) and "sosstsst" in dia_y):
                    continue
                for reg_y in list(dict_anom_norm_reg[dat][dia_y].keys()):
                    # array for 'y' values
                    da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y]).compute()
                    # select given month
                    da_y = da_y.where((da_y[dim_t].dt.month >= 7) | (da_y[dim_t].dt.month == 1), drop=True)
                    # region average
                    # for la1 in range(3, 21, 1):
                    #     for la2 in range(3, 21, 1):
                    if ' ':
                        if ' ':
                            la1, la2 = 5, 5
                            for lo1 in range(120, 186, 5):
                                for lo2 in range(lo1 + 50, 236, 5):
                                    for lo3 in range(lo2 + 50, 286, 5):
                                        # mask outside region
                                        da_w = da.sel(indexers={dim_x: slice(*(lo1, lo2)), dim_y: slice(*(-la1, la1))})
                                        da_e = da.sel(indexers={dim_x: slice(*(lo2, lo3)), dim_y: slice(*(-la2, la2))})
                                        # horizontal average
                                        da_w = mean_weighted(da_w, dim=[dim_y, dim_x], skipna=True)
                                        da_e = mean_weighted(da_e, dim=[dim_y, dim_x], skipna=True)
                                        # zonal gradient
                                        da_x = da_w - da_e
                                        # correlation with ENSO change
                                        corr = float(correlation_pearson(da_x, da_y, dim=dim_t).values)
                                        # save correlation
                                        reg = "[" + str(abs(la1)).rjust(2) + "S/N ; " + str(lo1) + "-" + str(lo2) + \
                                              "E] vs. " + "[" + str(abs(la2)).rjust(2) + "S/N ; " + str(lo2) + "-" + \
                                              str(lo3) + "E]"
                                        put_in_dict(dict_r, [corr], reg)
        dict_r = {k: abs(float(numpy__array(v).mean())) for k, v in dict_r.items()}
        dict_r = dict(sorted(dict_r.items(), key=lambda item: item[1]))
        for thr in range(10, 99, 1):
            tmp = {k: v for k, v in dict_r.items() if v >= round(thr / 100, 2)}
            if len(list(tmp.keys())) > 500:
                dict_r = copy__deepcopy(tmp)
            else:
                break
        delta_t = datetime.now() - t1
        hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
        mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
        ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
        print("zonal HCA & SSTA", dat, str(hh) + ":" + str(mm) + ":" + str(ss))
        for k in list(dict_r.keys()):
            print("zonal HCA & SSTA", dat, k, "{0:.3f}".format(round(dict_r[k], 3)).rjust(6))
    stop
    #
    # -- Link between TauxA in different regions with HCA
    #
    print("TauxA & HCA")
    for dat in list(dict_anom_norm_reg.keys()):
        list_reg_y = sorted(list(set([k2 for k1 in list(dict_anom_norm_reg[dat].keys())
                                      for k2 in list(dict_anom_norm_reg[dat][k1].keys())
                                      if "d020" in k1 or "sossheig" in k1 or "t300" in k1])), key=lambda s: s.lower())
        for reg_y in list_reg_y:
            dict_r = {}
            t1 = datetime.now()
            print("TauxA & " + str(reg_y) + " HCA", dat, t1.strftime("%m/%d %H-%M"))
            list_dia_y = sorted([k for k in list(dict_anom_norm_reg[dat].keys())
                                 if ("d020" in k or "sossheig" in k or "t300" in k) and
                                 reg_y in list(dict_anom_norm_reg[dat][k].keys())], key=lambda s: s.lower())
            for dia_y in list_dia_y:
                # array for 'y' values
                da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y]).compute()
                # x loop
                list_dia_x = sorted([k for k in list(dict_anom_norm[dat].keys()) if "sozotaux" in k],
                                    key=lambda s: s.lower())
                for dia_x in list_dia_x:
                    print("TauxA & " + str(reg_y) + " HCA", dat, dia_y, dia_x, datetime.now().strftime("%m/%d %H-%M"))
                    # array for 'x' values
                    da = copy__deepcopy(dict_anom_norm[dat][dia_x]).compute()
                    dim_t = cf_dim_to_dim(da, "T")
                    dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
                    # region average
                    # for la in range(3, 21, 1):
                    if ' ':
                        la = 5
                        for lo1 in range(120, 236, 5):
                            for lo2 in range(lo1 + 50, 286, 5):
                                # mask outside region
                                da_x = da.sel(indexers={dim_x: slice(*(lo1, lo2)), dim_y: slice(*(-la, la))})
                                # horizontal average
                                da_x = mean_weighted(da_x, dim=[dim_y, dim_x], skipna=True)
                                for cum in range(1, 11, 1):
                                    da_xt = da_x.rolling(**{dim_t: cum}).sum()
                                    # correlation with ENSO change
                                    corr = float(correlation_pearson(da_xt, da_y, dim=dim_t).values)
                                    # save correlation
                                    reg = "[" + str(abs(la)).rjust(2) + "S/N ; " + str(lo1).rjust(2) + "-" + \
                                          str(lo2).rjust(2) + "E] " + str(cum).rjust(2) + "cum"
                                    put_in_dict(dict_r, [corr], reg)
            dict_r = {k: abs(float(numpy__array(v).mean())) for k, v in dict_r.items()}
            dict_r = dict(sorted(dict_r.items(), key=lambda item: item[1]))
            for thr in range(10, 99, 1):
                tmp = {k: v for k, v in dict_r.items() if v >= round(thr / 100, 2)}
                if len(list(tmp.keys())) > 500:
                    dict_r = copy__deepcopy(tmp)
                else:
                    break
            delta_t = datetime.now() - t1
            hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
            mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
            ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
            print("TauxA & " + str(reg_y) + " HCA", dat, str(hh) + ":" + str(mm) + ":" + str(ss))
            for k in list(dict_r.keys()):
                print("TauxA & " + str(reg_y) + " HCA", dat, k, "{0:.3f}".format(round(dict_r[k], 3)).rjust(6))
    stop
    #
    # -- Link between SSTA with TauxA
    #
    # print("SSTA & TauxA")
    # for dat in list(dict_anom_norm_reg.keys()):
    #     list_reg_y = sorted(list(set([k2 for k1 in list(dict_anom_norm_reg[dat].keys())
    #                                   for k2 in list(dict_anom_norm_reg[dat][k1].keys()) if "sozotaux" in k1])),
    #                         key=lambda s: s.lower())
    #     for reg_y in list_reg_y:
    #         dict_r = {}
    #         t1 = datetime.now()
    #         print("SSTA & " + str(reg_y) + " TauxA", dat, t1.strftime("%m/%d %H-%M"))
    #         list_dia_y = sorted([k for k in list(dict_anom_norm_reg[dat].keys())
    #                              if "sozotaux" in k and reg_y in list(dict_anom_norm_reg[dat][k].keys())],
    #                             key=lambda s: s.lower())
    #         for dia_y in list_dia_y:
    #             # array for 'y' values
    #             da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y]).compute()
    #             dim_t = cf_dim_to_dim(da_y, "T")
    #             # da_y = da_y.rolling(**{dim_t: 3}).sum()
    #             # x loop
    #             list_dia_x = sorted([k for k in list(dict_anom_norm[dat].keys()) if "sosstsst" in k],
    #                                 key=lambda s: s.lower())
    #             for dia_x in list_dia_x:
    #                 print("SSTA & " + str(reg_y) + " TauxA", dat, dia_y, dia_x, datetime.now().strftime("%m/%d %H-%M"))
    #                 # array for 'x' values
    #                 da = copy__deepcopy(dict_anom_norm[dat][dia_x]).compute()
    #                 dim_t = cf_dim_to_dim(da, "T")
    #                 dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
    #                 # region average
    #                 # for la in range(3, 21, 1):
    #                 if ' ':
    #                     la = 5
    #                     for lo1 in range(120, 236, 5):
    #                         for lo2 in range(lo1 + 50, 286, 5):
    #                             # mask outside region
    #                             da_x = da.sel(indexers={dim_x: slice(*(lo1, lo2)), dim_y: slice(*(-la, la))})
    #                             # horizontal average
    #                             da_x = mean_weighted(da_x, dim=[dim_y, dim_x], skipna=True)
    #                             # correlation with ENSO change
    #                             corr = float(correlation_pearson(da_x, da_y, dim=dim_t).values)
    #                             # save correlation
    #                             reg = "[" + str(abs(la)).rjust(2) + "S/N ; " + str(lo1).rjust(2) + "-" + \
    #                                   str(lo2).rjust(2) + "E] "
    #                             put_in_dict(dict_r, [corr], reg)
    #         dict_r = {k: abs(float(numpy__array(v).mean())) for k, v in dict_r.items()}
    #         dict_r = dict(sorted(dict_r.items(), key=lambda item: item[1]))
    #         for thr in range(10, 99, 1):
    #             tmp = {k: v for k, v in dict_r.items() if v >= round(thr / 100, 2)}
    #             if len(list(tmp.keys())) > 100:
    #                 dict_r = copy__deepcopy(tmp)
    #             else:
    #                 break
    #         delta_t = datetime.now() - t1
    #         hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
    #         mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
    #         ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
    #         print("SSTA & " + str(reg_y) + " TauxA", dat, str(hh) + ":" + str(mm) + ":" + str(ss))
    #         for k in list(dict_r.keys()):
    #             print("SSTA & " + str(reg_y) + " TauxA", dat, k, "{0:.3f}".format(round(dict_r[k], 3)).rjust(6))
    # stop
    # print("zonal SSTA & TauxA")
    # for dat in list(dict_anom_norm_reg.keys()):
    #     list_reg_y = sorted(list(set([k2 for k1 in list(dict_anom_norm_reg[dat].keys())
    #                                   for k2 in list(dict_anom_norm_reg[dat][k1].keys()) if "sozotaux" in k1])),
    #                         key=lambda s: s.lower())
    #     for reg_y in list_reg_y:
    #         dict_r = {}
    #         t1 = datetime.now()
    #         print("zonal SSTA & " + str(reg_y) + " TauxA", dat, t1.strftime("%m/%d %H-%M"))
    #         list_dia_y = sorted([k for k in list(dict_anom_norm_reg[dat].keys())
    #                              if "sozotaux" in k and reg_y in list(dict_anom_norm_reg[dat][k].keys())],
    #                             key=lambda s: s.lower())
    #         for dia_y in list_dia_y:
    #             # array for 'y' values
    #             da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y]).compute()
    #             dim_t = cf_dim_to_dim(da_y, "T")
    #             # da_y = da_y.rolling(**{dim_t: 3}).sum()
    #             # x loop
    #             list_dia_x = sorted([k for k in list(dict_anom_norm[dat].keys()) if "sosstsst" in k],
    #                                 key=lambda s: s.lower())
    #             for dia_x in list_dia_x:
    #                 print("zonal SSTA & " + str(reg_y) + " TauxA", dat, dia_y, dia_x,
    #                       datetime.now().strftime("%m/%d %H-%M"))
    #                 # array for 'x' values
    #                 da = copy__deepcopy(dict_anom_norm[dat][dia_x]).compute()
    #                 dim_t = cf_dim_to_dim(da, "T")
    #                 dim_x, dim_y = cf_dim_to_dim(da, "X"), cf_dim_to_dim(da, "Y")
    #                 # region average
    #                 # for la in range(3, 21, 1):
    #                 if ' ':
    #                     la = 5
    #                     for lo1 in range(80, 186, 5):
    #                         for lo2 in range(lo1 + 50, 236, 5):
    #                             for lo3 in range(lo2 + 50, 286, 5):
    #                                 # mask outside region
    #                                 da_w = da.sel(indexers={dim_x: slice(*(lo1, lo2)), dim_y: slice(*(-la, la))})
    #                                 da_e = da.sel(indexers={dim_x: slice(*(lo2, lo3)), dim_y: slice(*(-la, la))})
    #                                 # horizontal average
    #                                 da_w = mean_weighted(da_w, dim=[dim_y, dim_x], skipna=True)
    #                                 da_e = mean_weighted(da_e, dim=[dim_y, dim_x], skipna=True)
    #                                 # zonal gradient
    #                                 da_x = da_w - da_e
    #                                 # correlation with ENSO change
    #                                 corr = float(correlation_pearson(da_x, da_y, dim=dim_t).values)
    #                                 # save correlation
    #                                 reg = "[" + str(abs(la)).rjust(2) + "S/N ; " + str(lo1).rjust(3) + "-" + \
    #                                       str(lo2).rjust(3) + "-" + str(lo3).rjust(3) + "E]"
    #                                 put_in_dict(dict_r, [corr], reg)
    #         dict_r = {k: abs(float(numpy__array(v).mean())) for k, v in dict_r.items()}
    #         dict_r = dict(sorted(dict_r.items(), key=lambda item: item[1]))
    #         for thr in range(10, 99, 1):
    #             tmp = {k: v for k, v in dict_r.items() if v >= round(thr / 100, 2)}
    #             if len(list(tmp.keys())) > 100:
    #                 dict_r = copy__deepcopy(tmp)
    #             else:
    #                 break
    #         delta_t = datetime.now() - t1
    #         hh = str().ljust(20) + str(int(round(delta_t.seconds // 3600))).zfill(2)
    #         mm = str(int(round((delta_t.seconds % 3600) // 60))).zfill(2)
    #         ss = str(int(round((delta_t.seconds % 3600) % 60))).zfill(2)
    #         print("zonal SSTA & " + str(reg_y) + " TauxA", dat, str(hh) + ":" + str(mm) + ":" + str(ss))
    #         for k in list(dict_r.keys()):
    #             print("zonal SSTA & " + str(reg_y) + " TauxA", dat, k, "{0:.3f}".format(round(dict_r[k], 3)).rjust(6))
    # stop
    #
    # -- Link between HCA in different regions with SSTA
    #
    # for dat in list(dict_anom_norm_reg.keys()):
    #     for dia_y in list(dict_anom_norm_reg[dat].keys()):
    #         if "sosstsst" not in dia_y:
    #             continue
    #         for reg_y in list(dict_anom_norm_reg[dat][dia_y].keys()):
    #             dict_r = {}
    #             for dia_x in list(dict_anom_norm_reg[dat].keys()):
    #                 if not ("sosstsst" in dia_y and ("d020" in dia_x or "sossheig" in dia_x or "t300" in dia_x)):
    #                     continue
    #                 for reg_x in list(dict_anom_norm_reg[dat][dia_x].keys()):
    #                     # arrays
    #                     da_x = copy__deepcopy(dict_anom_norm_reg[dat][dia_x][reg_x])
    #                     da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y])
    #                     dim_t = cf_dim_to_dim(da_x, "T")
    #                     for lag in range(-3, 1, 1):
    #                         x_lag, y_lag = copy__deepcopy(da_x), copy__deepcopy(da_y)
    #                         # lag
    #                         if lag > 0:
    #                             # x[t] vs y[t-lag] => y precedes x
    #                             x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
    #                             y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
    #                         elif lag < 0:
    #                             # x[t] vs y[t+|lag|] => x precedes y
    #                             x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
    #                             y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
    #                         # align and remove NaNs
    #                         x_lag, y_lag = align(x_lag, y_lag, join="inner")
    #                         valid = x_lag.notnull() & y_lag.notnull()
    #                         # correlation
    #                         corr = float(correlation_pearson(x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
    #                         # save
    #                         put_in_dict(dict_r, copy__deepcopy(corr), reg_x, lag)
    #             list_reg_x = sorted(list(dict_r.keys()), key=lambda s: s.lower())
    #             for reg_x in list_reg_x:
    #                 list_lag = sorted(list(dict_r[reg_x].keys()))
    #                 for lag in list_lag:
    #                     corr = float(numpy__array(dict_r[reg_x][lag]).mean())
    #                     print("r(HCA " + str(reg_x) + ", " + str(dia_y) + " " + str(reg_y) + ") at lag " +
    #                           str(lag).rjust(2) + " = " + "{0:.2f}".format(round(corr, 2)).rjust(5))
    #
    # -- Link between SSTA in different regions with NHFA
    #
    # for dat in list(dict_anom_norm_reg.keys()):
    #     for dia_x in list(dict_anom_norm_reg[dat].keys()):
    #         if "sosstsst" not in dia_x:
    #             continue
    #         for reg_x in list(dict_anom_norm_reg[dat][dia_x].keys()):
    #             dict_r = {}
    #             for dia_y in list(dict_anom_norm_reg[dat].keys()):
    #                 if not ("sosstsst" in dia_x and "sohefldo" in dia_y):
    #                     continue
    #                 for reg_y in list(dict_anom_norm_reg[dat][dia_y].keys()):
    #                     # arrays
    #                     da_x = copy__deepcopy(dict_anom_norm_reg[dat][dia_x][reg_x])
    #                     da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y])
    #                     dim_t = cf_dim_to_dim(da_x, "T")
    #                     for lag in range(-3, 4, 1):
    #                         x_lag, y_lag = copy__deepcopy(da_x), copy__deepcopy(da_y)
    #                         # lag
    #                         if lag > 0:
    #                             # x[t] vs y[t-lag] => y precedes x
    #                             x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
    #                             y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
    #                         elif lag < 0:
    #                             # x[t] vs y[t+|lag|] => x precedes y
    #                             x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
    #                             y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
    #                         # align and remove NaNs
    #                         x_lag, y_lag = align(x_lag, y_lag, join="inner")
    #                         valid = x_lag.notnull() & y_lag.notnull()
    #                         # correlation
    #                         corr = float(correlation_pearson(x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
    #                         # save
    #                         put_in_dict(dict_r, copy__deepcopy(corr), reg_y, lag)
    #             list_reg_y = sorted(list(dict_r.keys()), key=lambda s: s.lower())
    #             for reg_y in list_reg_y:
    #                 list_lag = sorted(list(dict_r[reg_y].keys()))
    #                 for lag in list_lag:
    #                     corr = float(numpy__array(dict_r[reg_y][lag]).mean())
    #                     print("r(" + str(dia_x) + " " + str(reg_x) + ", NHFA " + str(reg_y) + ") at lag " +
    #                           str(lag).rjust(2) + " = " + "{0:.2f}".format(round(corr, 2)).rjust(5))
    #
    # -- Link between cumulated SSTA in different regions with NHFA
    #
    # for dat in list(dict_anom_norm_reg.keys()):
    #     dict_r = {}
    #     for dia_x in list(dict_anom_norm_reg[dat].keys()):
    #         if "sosstsst" not in dia_x:
    #             continue
    #         for reg_x in list(dict_anom_norm_reg[dat][dia_x].keys()):
    #             for dia_y in list(dict_anom_norm_reg[dat].keys()):
    #                 if not ("sosstsst" in dia_x and "sohefldo" in dia_y):
    #                     continue
    #                 for reg_y in list(dict_anom_norm_reg[dat][dia_y].keys()):
    #                     # arrays
    #                     da_x = copy__deepcopy(dict_anom_norm_reg[dat][dia_x][reg_x])
    #                     da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y])
    #                     dim_t = cf_dim_to_dim(da_x, "T")
    #                     for cum in range(1, 13, 1):
    #                         da_xt = da_x.rolling(**{dim_t: cum}).sum() if cum > 0 else copy__deepcopy(da_x)
    #                         da_yt = copy__deepcopy(da_y)
    #                         for lag in range(-10, 11, 1):
    #                             x_lag, y_lag = copy__deepcopy(da_xt), copy__deepcopy(da_yt)
    #                             # lag
    #                             if lag > 0:
    #                                 # x[t] vs y[t-lag] => y precedes x
    #                                 x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
    #                                 y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
    #                             elif lag < 0:
    #                                 # x[t] vs y[t+|lag|] => x precedes y
    #                                 x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
    #                                 y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
    #                             # align and remove NaNs
    #                             x_lag, y_lag = align(x_lag, y_lag, join="inner")
    #                             valid = x_lag.notnull() & y_lag.notnull()
    #                             # correlation
    #                             corr = float(
    #                                 correlation_pearson(x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
    #                             if abs(corr) < 0.6:
    #                                 continue
    #                             # save
    #                             lk = (dia_x.split("--")[0], reg_x, dia_y.split("--")[0], reg_y, "c" + str(cum).zfill(2),
    #                                   "l" + str(lag).zfill(2))
    #                             put_in_dict(dict_r, copy__deepcopy(corr),*lk)
    #     for dia_x in sorted(list(dict_r.keys()), key=lambda s: s.lower()):
    #         for reg_x in sorted(list(dict_r[dia_x].keys()), key=lambda s: s.lower()):
    #             for dia_y in sorted(list(dict_r[dia_x][reg_x].keys()), key=lambda s: s.lower()):
    #                 for reg_y in sorted(list(dict_r[dia_x][reg_x][dia_y].keys()), key=lambda s: s.lower()):
    #                     for cum in sorted(list(dict_r[dia_x][reg_x][dia_y][reg_y].keys()), key=lambda s: s.lower()):
    #                         lags = sorted(list(dict_r[dia_x][reg_x][dia_y][reg_y][cum].keys()), key=lambda s: s.lower())
    #                         for lag in lags:
    #                             corr = float(numpy__array(dict_r[dia_x][reg_x][dia_y][reg_y][cum][lag]).mean())
    #                             print("r(" + str(dia_x) + " " + str(reg_x) + ", " + str(dia_y) + " " + str(reg_y) +
    #                                   ") x cum for " + str(cum).rjust(2) + " lag " + str(lag).rjust(2) + " = " +
    #                                   "{0:.2f}".format(round(corr, 2)).rjust(5))
    #                     print("")
    #             print("\n")
    #
    # -- Link between cumulated NHFA in different regions with SSTA
    #
    # for dat in list(dict_anom_norm_reg.keys()):
    #     dict_r = {}
    #     for dia_x in list(dict_anom_norm_reg[dat].keys()):
    #         if "sohefldo" not in dia_x:
    #             continue
    #         for reg_x in list(dict_anom_norm_reg[dat][dia_x].keys()):
    #             for dia_y in list(dict_anom_norm_reg[dat].keys()):
    #                 if not ("sohefldo" in dia_x and "sosstsst" in dia_y):
    #                     continue
    #                 for reg_y in list(dict_anom_norm_reg[dat][dia_y].keys()):
    #                     # arrays
    #                     da_x = copy__deepcopy(dict_anom_norm_reg[dat][dia_x][reg_x])
    #                     da_y = copy__deepcopy(dict_anom_norm_reg[dat][dia_y][reg_y])
    #                     dim_t = cf_dim_to_dim(da_x, "T")
    #                     for cum in range(1, 13, 1):
    #                         da_xt = da_x.rolling(**{dim_t: cum}).sum() if cum > 0 else copy__deepcopy(da_x)
    #                         da_yt = copy__deepcopy(da_y)
    #                         for lag in range(-10, 11, 1):
    #                             x_lag, y_lag = copy__deepcopy(da_xt), copy__deepcopy(da_yt)
    #                             # lag
    #                             if lag > 0:
    #                                 # x[t] vs y[t-lag] => y precedes x
    #                                 x_lag = x_lag.isel(**{dim_t: slice(lag, None)})
    #                                 y_lag = y_lag.isel(**{dim_t: slice(None, -lag)})
    #                             elif lag < 0:
    #                                 # x[t] vs y[t+|lag|] => x precedes y
    #                                 x_lag = x_lag.isel(**{dim_t: slice(None, lag)})
    #                                 y_lag = y_lag.isel(**{dim_t: slice(-lag, None)})
    #                             # align and remove NaNs
    #                             x_lag, y_lag = align(x_lag, y_lag, join="inner")
    #                             valid = x_lag.notnull() & y_lag.notnull()
    #                             # correlation
    #                             corr = float(
    #                                 correlation_pearson(x_lag.where(valid), y_lag.where(valid), dim=dim_t).values)
    #                             if abs(corr) < 0.6:
    #                                 continue
    #                             # save
    #                             lk = (dia_x.split("--")[0], reg_x, dia_y.split("--")[0], reg_y, "c" + str(cum).zfill(2),
    #                                   lag)
    #                             put_in_dict(dict_r, copy__deepcopy(corr), *lk)
    #     for dia_x in sorted(list(dict_r.keys()), key=lambda s: s.lower()):
    #         for reg_x in sorted(list(dict_r[dia_x].keys()), key=lambda s: s.lower()):
    #             for dia_y in sorted(list(dict_r[dia_x][reg_x].keys()), key=lambda s: s.lower()):
    #                 for reg_y in sorted(list(dict_r[dia_x][reg_x][dia_y].keys()), key=lambda s: s.lower()):
    #                     for cum in sorted(list(dict_r[dia_x][reg_x][dia_y][reg_y].keys()), key=lambda s: s.lower()):
    #                         for lag in sorted(list(dict_r[dia_x][reg_x][dia_y][reg_y][cum].keys())):
    #                             corr = float(numpy__array(dict_r[dia_x][reg_x][dia_y][reg_y][cum][lag]).mean())
    #                             print("r(" + str(dia_x) + " " + str(reg_x) + ", " + str(dia_y) + " " + str(reg_y) +
    #                                   ") x cum for " + str(cum).rjust(2) + " lag " + str(lag).rjust(2) + " = " +
    #                                   "{0:.2f}".format(round(corr, 2)).rjust(5))
    #                     print("")
    #             print("\n")
# ---------------------------------------------------------------------------------------------------------------------#


# call function
e12_scatter_anomalies_norm_correlations_plot()
