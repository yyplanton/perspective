# -*- coding:UTF-8 -*-
# ---------------------------------------------------------------------------------------------------------------------#
# Basic tools built over xarray
# ---------------------------------------------------------------------------------------------------------------------#


# ---------------------------------------------------#
# Import packages
# ---------------------------------------------------#
# basic python package
from copy import deepcopy as copy__deepcopy
from typing import Hashable, Literal, Union
# numpy
from numpy import arange as numpy__arange
from numpy import array as numpy__array
from numpy import ndarray as numpy__ndarray
from numpy.random import default_rng as numpy__random__default_rng

# panda
from pandas import DatetimeIndex as pandas__DatetimeIndex
from pandas import period_range as pandas__period_range
from pandas import Timestamp as pandas__Timestamp

# regionmask
import regionmask

# local functions
from perspective.tools import check_is_dim, default_tools
from perspective.wrapper import numpy_tools
from perspective.wrapper import statistics
from perspective.wrapper import xarray_base
from perspective.wrapper.xarray_base import array_wrapper, cf_dim_to_dim, recreate_array
# ---------------------------------------------------#


# ---------------------------------------------------------------------------------------------------------------------#
# Functions
# ---------------------------------------------------------------------------------------------------------------------#
def cross_linear_regression(
        da_x: array_wrapper,
        da_y: array_wrapper,
        lags: Union[list[int], tuple[int], numpy__ndarray],
        dim: str = "time",
        stat: Literal["corr", "slope"] = "corr",
        **kwargs) -> array_wrapper:
    """
    Compute full-series lead-lag Pearson correlations between:
        da_x: 1D DataArray along `dim`
        da_y: ND DataArray containing `dim` (e.g. time, lat, lon)
    Positive lag: da_x leads da_y.
    Negative lag: da_y leads da_x.

    Input
    -----
    :param da_x: xr.DataArray
        One-dimensional reference series.
    :param da_y: xr.DataArray
        N-dimensional array containing at least the same dimension as da_x.
    :param lags: iterable of int
        Lag offsets in samples.
    :param dim: str, optional
        Name of the time dimension.
        Default is 'time'
    :param stat: {"corr", "slope"}, optional
        Compute either the pearson correlation of the slope of the linear regression.
        Default is 'corr'

    Output
    ------
    :return: xr.DataArray
        New object, with lead-lag correlations, the first dimension corresponds to the given lags, then da_y dimensions
        and the indicated dimension `dim` removed.
    """
    # sanity checks
    if dim not in da_x.dims or dim not in da_y.dims:
        raise ValueError(f"Both arrays must contain dimension {dim!r}")
    # if da_x.ndim != 1:
    #     raise ValueError("da_x must be one-dimensional")
    # Align shared coordinates and dimension labels
    da_x, da_y = xarray_base.align(da_x, da_y, join="inner")
    # compute lead-lag correlations
    dict_fct = {"corr": statistics.correlation_pearson, "slope": statistics.linear_regression_slope}
    results = []
    for lag in lags:
        # shift da_y (i.e., shift values by 'lag' along 'dim')
        da_y_shifted = da_y.shift({dim: -int(lag)})
        # compute statistic
        v = dict_fct[stat](da_x, da_y_shifted, dim=dim, **kwargs)
        # expand data to obtain a lag dimension
        results.append(v.expand_dims(lag=[lag]))
    return xarray_base.concatenate(results, dim="lag")


def detrend(
        da_i: array_wrapper,
        deg: int = 1,
        dim: Union[Hashable, str, None] = None,
        kwargs_polyfit: dict = None,
        **kwargs) -> array_wrapper:
    """
    Remove the least squares polynomial fit from given xarray.DataArray.

    Input:
    ------
    :param da_i: xarray.DataArray
    :param deg: int, optional
        Degree of the fitting polynomial.
        Default is 1
    :param dim: Hashable or str or None, optional
        Name of dimension(s) (xarray) along which to compute statistic; e.g., dim="time".
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array)
    :param kwargs_polyfit: dict, optional
        Arguments for the polyfit function.
        https://docs.xarray.dev/en/latest/generated/xarray.DataArray.polyfit.html
            - 'cov' (bool or "unscaled", default: False)
                Whether to return to the covariance matrix in addition to the coefficients. The matrix is not scaled if
                cov='unscaled'.
            - 'full' (bool, default: False)
                Whether to return the residuals, matrix rank and singular values in addition to the coefficients.
            - 'rcond' (float or None, optional)
                Relative condition number to the fit.
            - 'skipna' (bool or None, optional)
                If True, removes all invalid values before fitting each 1D slices of the array. Default is True if data
                is stored in a dask.array or if there is any invalid values, False otherwise.
            - 'w' (Hashable, array-like or None, optional)
                Weights to apply to the y-coordinate of the sample points. Can be an array-like object or the name of a
                coordinate in the dataset.
    **kwargs - Discarded

    Output:
    -------
    :return: xarray.DataArray
        Input object with the least squares polynomial fit removed.
    """
    kwargs_polyfit = default_tools.none_to_default(kwargs_polyfit, {})
    # compute coefficient
    p = da_i.polyfit(dim, deg, **kwargs_polyfit)
    # remove fit
    da_o = da_i.copy(deep=True) - xarray_base.polyval(da_i[dim], p["polyfit_coefficients"], degree_dim="degree")
    return da_o + da_i.mean(dim=dim)


def internanual_anomalies(da_i: array_wrapper, year_b: int = None, year_e: int = None) -> array_wrapper:
    da_o = None
    # fake loop to be able to break out when an error occurs
    for _ in [0]:
        # get time axis name
        dim_t = cf_dim_to_dim(da_i, "T")
        if not check_is_dim(dim_t):
            break
        # group time axis by month
        da_ref = copy__deepcopy(da_i)
        if isinstance(year_b, int) and isinstance(year_e, int):
            da_ref = da_i.sel(indexers={dim_t: slice(str(year_b) + "-01-01", str(year_e) + "-12-31")})
        monthly_climatology = da_ref.groupby(str(dim_t) + ".month").mean(dim_t)
        # interannual anomalies
        da_o = da_i.groupby(str(dim_t) + ".month") - monthly_climatology
    return da_o

# def create_land_sea_mask(
#         da_i: array_wrapper,
#         mask_as_boolean: bool = False,
#         **kwargs) -> Union[array_wrapper, None]:
#     """
#     Create a land-sea mask (1: land, 0: sea) for given dataset, using regionmask.
#     https://regionmask.readthedocs.io/en/stable/defined_landmask.html
#
#     Input:
#     ------
#     :param da_i: xarray.DataArray
#     :param mask_as_boolean : bool, optional
#         Define mask as (1: land, 0: sea) or (True: land, False: sea); e.g., mask_as_boolean = False.
#         If True, define cells as boolean.
#         If False, define cells as float.
#         Default is False
#     **kwargs - Discarded
#
#     Output:
#     -------
#     :return: xarray.DataArray
#         New DataArray of land-sea mask (1: land, 0: sea) or (True: land, False: sea).
#     """
#     # get lat-lon dimensions and arrays
#     dim_x, dim_y = cf_dim_to_dim(da_i, "X"), cf_dim_to_dim(da_i, "Y")
#     da_x, da_y = da_i[dim_x], da_i[dim_y]
#     # create a land-sea mask using regionmask
#     land_sea_mask = regionmask.defined_regions.natural_earth_v5_0_0.land_110
#     # adapt land-sea mask to input dataset or array -> land-sea mask is 0 on land and NaN on ocean
#     land_sea_mask = land_sea_mask.mask(da_x, da_y)
#     # convert zeros to 1 (1: land) and NaN to 0 (0: sea)
#     land_sea_mask = land_sea_mask.where(land_sea_mask.isnull(), other=1)
#     land_sea_mask = land_sea_mask.where(land_sea_mask == 1, other=0)
#     if isinstance(mask_as_boolean, bool) and mask_as_boolean:
#         # convert the land-sea mask to a boolean mask
#         land_sea_mask = land_sea_mask.astype("bool")
#     return land_sea_mask


def resample(
        arr_i1: array_wrapper,
        arr_i2: Union[array_wrapper, None] = None,
        axis: Union[int, None] = 0,
        data_var_i1: str = None,
        data_var_i2: str = None,
        dim: Union[Hashable, str, None] = None,
        pseudo_sample_size: int = 10000,
        sample_method: Literal["combination", "random"] = "random",
        sample_size: int = None,
        **kwargs) -> tuple[array_wrapper, Union[array_wrapper, None]]:
    """
    Compute a bootstrap on input numpy.ndarray or xarray.DataArray

    Input:
    ------
    :param arr_i1: array_like
    :param arr_i2: array_like, optional
        Second array if both need the same resampling
        Default is None
    :param axis: int or list[int] or tuple[int] or None, optional
        Axis(es) (numpy) along which to compute statistic; e.g., axis=0.
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array).
    :param data_var_i1: str, optional
        Data variable in arr_i1 if it is instance of xarray.DataArray; e.g., data_var_i1 = "ts".
        Default is None
    :param data_var_i2: str, optional
        Data variable in arr_i2 if it is instance of xarray.DataArray; e.g., data_var_i2 = "ts".
        Default is None
    :param dim: Hashable or str or list[Hashable] or list[str] or tuple[Hashable] tuple[str] or None, optional
        Name of dimension(s) (xarray) along which to compute statistic; e.g., dim="time".
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array)
    :param pseudo_sample_size: int, optional
        Number of resamples to randomly generate for the bootstrap; e.g., pseudo_sample_size = 1000
        Default is 10000
    :param sample_method: {"combination", "random"}, optional
        Method to create resamples:
            - "combination": creates 'pseudo_sample_size' combinations (distinct members) of 'sample_size', if possible
                             all combinations are unique but if 'pseudo_sample_size' is larger than the maximum number
                             of combinations, the combinations are repeated to fill 'pseudo_sample_size'
            - "random": creates 'pseudo_sample_size' random selection, with replacement (non distinct members), of
                        'sample_size'
        Default is "random"
    :param sample_size: int, optional
        Number of item in each sample; e.g., sample_size = 10
        Default is None (the sample size is the array size)
    **kwargs - Discarded

    :return: xarray.DataArray, xarray.DataArray or None
        Resampled objects, first axis of the result corresponds to the resampling and a resample dimension is added to
        the return array. The other dimensions are the dimensions of the input array.
    """
    # numpy arrays are manipulated in this function
    arr_t1 = arr_i1.to_numpy()
    arr_t2 = None
    if isinstance(arr_i2, array_wrapper):
        arr_t2 = arr_i2.to_numpy()
    # set axis and dimension (if axis is given find dimension name and conversely)
    axis, dim = xarray_base.get_axis_dim(arr_i1, axis=axis, dim=dim)
    # sample size
    if isinstance(arr_t1, numpy__ndarray) and sample_size is None:
        sample_size = arr_t1.shape[axis]
    # create random indices
    if sample_method == "random":
        idx = numpy_tools.resampling_indices(arr_t1.shape[axis], pseudo_sample_size, sample_size)
    else:
        idx = numpy_tools.combination_indices(arr_t1.shape[axis], pseudo_sample_size, sample_size)
    # transpose arrays (put axis 'axis' in first position)
    arr_t1 = numpy_tools.transpose_axis_to_first_dimension(arr_t1, axis)
    # select random indices
    sample_1 = arr_t1[idx]
    # do the same for the second array
    sample_2 = None
    if isinstance(arr_i2, array_wrapper):
        arr_t2 = numpy_tools.transpose_axis_to_first_dimension(arr_t2, axis)
        sample_2 = arr_t2[idx]
    # recreate DataArray
    dim_removed = [dim] if isinstance(dim, (Hashable, str)) is True else copy__deepcopy(dim)
    coordinates = {
        "resample": numpy__array(list(range(pseudo_sample_size))),
        dim: numpy__array(list(range(sample_size)))}
    sample_1 = recreate_array(sample_1, arr_i1, axis_added=[0, 1], coords_added=coordinates, data_var=data_var_i1,
                              dim_added=["resample", dim], dim_removed=dim_removed)
    if isinstance(arr_i2, array_wrapper):
        sample_2 = recreate_array(sample_2, arr_i2, axis_added=[0, 1], coords_added=coordinates, data_var=data_var_i2,
                                  dim_added=["resample", dim], dim_removed=dim_removed)
    return sample_1, sample_2


def resample_spaced(
        arr_i1: array_wrapper,
        arr_i2: Union[array_wrapper, None] = None,
        axis: Union[int, None] = 0,
        data_var_i1: str = None,
        data_var_i2: str = None,
        dim: Union[Hashable, str, None] = None,
        pseudo_sample_size: int = 10000,
        sample_size: int = None,
        seed: int = None,
        spacing: int = 1,
        **kwargs) -> tuple[array_wrapper, Union[array_wrapper, None]]:
    # numpy arrays are manipulated in this function
    arr_t1 = arr_i1.to_numpy()
    arr_t2 = None
    if isinstance(arr_i2, array_wrapper):
        arr_t2 = arr_i2.to_numpy()
    # set axis and dimension (if axis is given find dimension name and conversely)
    axis, dim = xarray_base.get_axis_dim(arr_i1, axis=axis, dim=dim)
    # sample size
    if isinstance(arr_t1, numpy__ndarray) and sample_size is None:
        sample_size = arr_t1.shape[axis]
    # population size
    size = arr_t1.shape[axis]
    # minimum spacing
    spacing = copy__deepcopy(spacing) if size / spacing >= 2 * sample_size else size / (2 * sample_size)
    # random generator
    rng = numpy__random__default_rng(seed)
    # create random indices
    idx = []
    for _ in range(pseudo_sample_size):
        # Random permutation of available indices
        candidates = rng.permutation(size)
        selected = []
        for ii in candidates:
            if all(abs(ii - jj) >= spacing for jj in selected):
                selected.append(ii)
                if len(selected) == sample_size:
                    break
        if len(selected) < sample_size:
            raise ValueError(
                f"Could not select {sample_size} samples with minimum spacing {spacing} from {size} points.")
        idx.append(selected)
    idx = numpy__array(idx)
    # transpose arrays (put axis 'axis' in first position)
    arr_t1 = numpy_tools.transpose_axis_to_first_dimension(arr_t1, axis)
    # select random indices
    sample_1 = arr_t1[idx]
    # do the same for the second array
    sample_2 = None
    if isinstance(arr_i2, array_wrapper):
        arr_t2 = numpy_tools.transpose_axis_to_first_dimension(arr_t2, axis)
        sample_2 = arr_t2[idx]
    # recreate DataArray
    dim_removed = [dim] if isinstance(dim, (Hashable, str)) is True else copy__deepcopy(dim)
    coordinates = {
        "resample": numpy__array(list(range(pseudo_sample_size))),
        dim: numpy__array(list(range(sample_size)))}
    sample_1 = recreate_array(sample_1, arr_i1, axis_added=[0, 1], coords_added=coordinates, data_var=data_var_i1,
                              dim_added=["resample", dim], dim_removed=dim_removed)
    if isinstance(arr_i2, array_wrapper):
        sample_2 = recreate_array(sample_2, arr_i2, axis_added=[0, 1], coords_added=coordinates, data_var=data_var_i2,
                                  dim_added=["resample", dim], dim_removed=dim_removed)
    return sample_1, sample_2


def select_region(
        da_i: array_wrapper,
        X: list = None ,
        Y: list = None ,
        mask_outside: bool = True,
        **kwargs) -> array_wrapper:
    """

    :param da_i: xarray.DataArray
    :param X: list[float], optional
        List of longitudes. Either 2 points if the region is rectangular (e.g., X = [180, 280]) or vertices of
        polygonal region (e.g., X = [180, 280, 280, 180, 180])
        Note: length of X and Y lists must be equal
    :param Y: list[float], optional
        List of latitudes. Either 2 points if the region is rectangular (e.g., Y = [-5, 5]) or vertices of polygonal
        region (e.g., Y = [-10, -5, 5, 10, -10])
        Note: length of X and Y lists must be equal
    :param mask_outside: bool, optional
        Mask outside given region
        Default is True
     - Discarded

    Output:
    -------
    :return: xarray.DataArray
        Input object with cells masked (NaN) outside the defined region.
    """
    # get lat-lon dimensions and arrays
    dim_x, dim_y = cf_dim_to_dim(da_i, "X"), cf_dim_to_dim(da_i, "Y")
    da_x, da_y = da_i[dim_x], da_i[dim_y]
    # define conditions to mask
    if isinstance(Y, (list, tuple)) and len(Y) == 2 and isinstance(X, (list, tuple)) and len(X) == 2 and (
            max(Y) - min(Y) < 180 or max(X) - min(X) < 360):
        la1, la2, lo1, lo2 = min(Y), max(Y), min(X), max(X)
        # -- rectangular region
        if la2 - la1 < 180 and lo2 - lo1 >= 360:
            # select latitude only
            cond = (la1 <= da_y) & (da_y <= la2)
        elif la2 - la1 >= 180 and lo2 - lo1 < 360:
            # select longitude only
            cond = (lo1 <= da_x) & (da_x <= lo2)
        else:
            cond = (la1 <= da_y) & (da_y <= la2) & (lo1 <= da_x) & (da_x <= lo2)
    elif isinstance(Y, (list, tuple)) and len(Y) == 2 and not isinstance(X, (list, tuple)) and max(Y) - min(Y) < 180:
        la1, la2 = min(Y), max(Y)
        # -- rectangular region
        # select latitude only
        cond = (la1 <= da_y) & (da_y <= la2)
    elif not isinstance(Y, (list, tuple)) and isinstance(X, (list, tuple)) and len(X) == 2 and max(X) - min(X) < 360:
        lo1, lo2 = min(X), max(X)
        # -- rectangular region
        # select longitude only
        cond = (lo1 <= da_x) & (da_x <= lo2)
    else:
        # -- polygonal region
        # create region using regionmask
        region = numpy__array([[lo, la] for la, lo in zip(Y, X)])
        region = regionmask.Regions([region])
        mask = region.mask(da_x, da_y)
        cond = mask.notnull()
    # mask data outside region
    if isinstance(mask_outside, bool) and mask_outside:
        da_o = da_i.where(cond)
    else:
        da_o = da_i.where(~cond)
    return da_o


def splice(
        da: array_wrapper,
        alignment: Literal["before", "center", "after"] = "before",
        dim: str = "time",
        freq: Literal["D", "M"] = "M",
        window: int = 2,
        **kwargs) -> array_wrapper:
    """
    Splice time series (fold on itself)

    Input
    -----
    :param da: xr.DataArray
        N-dimensional DataArray.
    :param alignment: {"before", "center", "after"}, optional
        Define the alignment of the splice:
            - 'before': means data (days or month) for year 2000 happened before the end of year 2000, e.g., Jan-1999 to
                        Dec-2000
            - 'center': means data (days or month) for year 2000 are centered on the end of year 2000, e.g., Jan-2000 to
                        Dec-2001
            - 'after':  means data (days or month) for year 2000 happened after the end of year 2000, e.g., Jan-2001 to
                        Dec-2002
        Note that 'center' works only if 'window' is at least 2 years, then if window is and odd number, data for year
        n range from year n - window // 2 + 1 to year n + window // 2, e.g., window = 3 and year = 2000, data ranges
        from Jan-1999 to Dec-2001.
        Default is 'before'.
    :param dim: str, optional
        Name of the time dimension.
        Default is 'time'.
    :param freq: {"D", "M"}, optional
        Data frequency:
            - 'D': daily
            - 'M': monthly
        Default is 'M'.
    :param window: int, optional
        Window length (in years) for the splicing. Must be an integer greater than 0.
        Default is 2.

    Output
    ------
    :return: xr.DataArray
        New object, with lead-lag correlations, the first dimension corresponds to the given lags, then da_y dimensions
        and the indicated dimension `dim` removed.
    """
    # sanity checks
    known_alignment = ["before", "center", "after"]
    known_freq = ["D", "M"]
    if alignment not in known_alignment:
        raise ValueError(f"alignment {alignment!r} must be one of {known_alignment!r}")
    if dim not in da.dims:
        raise ValueError(f"Arrays must contain dimension {dim!r}")
    if freq not in known_freq:
        raise ValueError(f"freq {freq!r} must be one of {known_freq!r}")
    if not isinstance(window, int) or window <= 0:
        raise ValueError(f"window {window!r} must be int > 0")
    # define the number of time steps used for splicing
    ntime = window * (365 if freq == "D" else 12)
    # define add year depending on alignment option
    add_y = 0
    if alignment == "after":
        add_y = copy__deepcopy(window)
    elif alignment == "centered":
        add_y = (window + 1) // 2
    #
    # -- 1. extend time axis to December of the final year
    #
    # time array
    time = da[dim]
    # extract year/month from the original time coordinate
    years, months, days = time.dt.year.values, time.dt.month.values, time.dt.day.values
    # start / end years
    year_s, year_e = years[0], years[-1] + add_y
    # explicitly construct every year-month combination
    start, end = f"{year_s}-01" + ("-01" if freq == "D" else ""), f"{year_e}-12" + ("-31" if freq == "D" else "")
    full_periods = pandas__period_range(start=start, end=end, freq=freq)
    # convert PeriodIndex to timestamps: use the same day-of-month as the original data
    if freq == "D":
        full_time = pandas__DatetimeIndex(
            [pandas__Timestamp(year=p.year, month=p.month, day=p.day) for p in full_periods])
    else:
        full_time = pandas__DatetimeIndex([pandas__Timestamp(year=p.year, month=p.month, day=1) for p in full_periods])
    # set normalized axis to original data
    original_time = pandas__DatetimeIndex(
        [pandas__Timestamp(year=y, month=m, day=d) for y, m, d in zip(years, months, days)])
    da_full = da.assign_coords({dim: original_time})
    # add missing months as NaN
    da_full = da_full.reindex({dim: full_time})
    #
    # -- 2. construct n-time step rolling windows
    #
    new_dim_name = "day" if freq == "D" else "month"
    da_o = da_full.rolling(**{dim: ntime}, min_periods=ntime).construct(new_dim_name)
    #
    # -- 3. keep December 31st endpoints
    #
    cond = (da_o[dim].dt.month == 12) & (da_o[dim].dt.day == 31) if freq == "D" else da_o[dim].dt.month == 12
    da_o = da_o.sel({dim: cond})
    #
    # -- 4. replace time with the corresponding year
    #
    da_o = da_o.assign_coords(coords={"year": da_o[dim].dt.year - add_y,
                                      new_dim_name: numpy__arange(1, ntime + 1)})
    da_o = da_o.swap_dims({dim: "year"}).drop_vars(dim).transpose("year", new_dim_name, ...)
    return da_o


def statistic_resampled(
        arr_i1: array_wrapper,
        arr_i2: Union[array_wrapper, None] = None,
        axis: Union[int, None] = 0,
        data_var_i1: str = None,
        data_var_i2: str = None,
        dim: Union[Hashable, str, None] = None,
        pseudo_sample_size: int = 10000,
        sample_method: Literal["combination", "random", "spaced"] = "random",
        sample_size: int = None,
        **kwargs) -> array_wrapper:
    """
    Compute a bootstrap for the given statistic on input numpy.ndarray or xarray.DataArray

    Input:
    ------
    :param arr_i1: array_like
    :param arr_i2: array_like, optional
        Needed for two array statistics:
            correlation (statistic = 'cor'),
        Default is None
    :param axis: int or list[int] or tuple[int] or None, optional
        Axis(es) (numpy) along which to compute statistic; e.g., axis=0.
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array).
    :param data_var_i1: str, optional
        Data variable in arr_i1 if it is instance of xarray.DataArray; e.g., data_var_i1 = "ts".
        Default is None
    :param data_var_i2: str, optional
        Data variable in arr_i2 if it is instance of xarray.DataArray; e.g., data_var_i2 = "ts".
        Default is None
    :param dim: Hashable or str or list[Hashable] or list[str] or tuple[Hashable] tuple[str] or None, optional
        Name of dimension(s) (xarray) along which to compute statistic; e.g., dim="time".
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array)
    :param pseudo_sample_size: int, optional
        Number of resamples to randomly generate for the bootstrap; e.g., pseudo_sample_size = 1000
        Default is 10000
    :param sample_method: {"combination", "random"}, optional
        Method to create resamples:
            - "combination": creates 'pseudo_sample_size' combinations (distinct members) of 'sample_size', if possible
                             all combinations are unique but if 'pseudo_sample_size' is larger than the maximum number
                             of combinations, the combinations are repeated to fill 'pseudo_sample_size'
            - "random": creates 'pseudo_sample_size' random selection, with replacement (non distinct members), of
                        'sample_size'
        Default is "random"
    :param sample_size: int, optional
        Number of item in each sample; e.g., sample_size = 10
        Default is None (the sample size is the array size)
    **kwargs: dict
        The following options are available to select a statistic (see statistic function for details):
            'stat': Nickname of the desired statistic {"cor", "kur", "mea", "med", "per", "ske", "std", "tin", "var"}
        The following options are available for statistics using standard deviation or variance (see specific function
        for details):
            'ddof': divisor used in the calculation is N - ddof, where N represents the number of elements
        The following options are available for statistics using kurtosis or skewness (see specific function for
        details):
            'bias': False to corrected for statistical bias
        The following options are available for percentile (statistic = 'per', see stat_percentile for details):
            'per': Percentile(s) at which to extract score. Values should be in range [0, 100]
        The following options are sometimes available for xarray (see specific function for details):
            'keep_attrs': True to copy the dataset's attributes (attrs) from the original object to the new one
            'method' (stat_percentile): Interpolation method to use when the desired quantile lies between two data
                points
            'weights' (stat_correlation_pearson): array of weights

    :return: xarray.DataArray
        Statistic computed on resampled data, first axis of the result corresponds to the resampling and a resample
        dimension is added to the return array. The other dimensions are the dimensions that remain after the reduction
        of the array.
    """
    # set axis and dimension (if axis is given find dimension name and conversely)
    axis, dim = xarray_base.get_axis_dim(arr_i1, axis=axis, dim=dim)
    # resample
    if sample_method == "spaced":
        sample_1, sample_2 = resample_spaced(
            arr_i1, arr_i2=arr_i2, axis=axis, data_var_i1=data_var_i1, data_var_i2=data_var_i2, dim=dim,
            pseudo_sample_size=pseudo_sample_size, sample_size=sample_size, **kwargs)
    else:
        sample_1, sample_2 = resample(
            arr_i1, arr_i2=arr_i2, axis=axis, data_var_i1=data_var_i1, data_var_i2=data_var_i2, dim=dim,
            pseudo_sample_size=pseudo_sample_size, sample_method=sample_method, sample_size=sample_size)
    # compute statistic
    if sample_2 is not None:
        kwargs.update({"arr_i2": sample_2})
    return statistic(sample_1, dim=dim, **kwargs)


def statistic(
        arr_i1: Union[array_wrapper, list, numpy__ndarray],
        arr_i2: Union[array_wrapper, list, numpy__ndarray] = None,
        axis: Union[int, list[int], tuple[int], None] = None,
        dim: Union[Hashable, str, list[Hashable], list[str], tuple[Hashable], tuple[str], None] = None,
        stat: str = "mea",
        **kwargs) -> Union[float, array_wrapper, array_wrapper, numpy__ndarray]:
    """
    Compute given statistic on input numpy.ndarray or xarray.DataArray

    Input:
    ------
    :param arr_i1: array_like
    :param arr_i2: array_like, optional
        Needed for two array statistics:
            correlation (statistic = 'cor'),
        Default is None
    :param axis: int or list[int] or tuple[int] or None, optional
        Axis(es) (numpy) along which to compute statistic; e.g., axis=0.
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array).
    :param dim: Hashable or str or list[Hashable] or list[str] or tuple[Hashable] tuple[str] or None, optional
        Name of dimension(s) (xarray) along which to compute statistic; e.g., dim="time".
        Only one of the 'axis' and 'dim' arguments can be supplied.
        Default is None (compute statistic of the flattened array)
    :param stat: str, optional
        Nickname of the desired statistic (see statistics)
    **kwargs: dict
        The following options are available for statistics using standard deviation or variance (see specific function
        for details):
            'ddof': divisor used in the calculation is N - ddof, where N represents the number of elements
        The following options are available for statistics using kurtosis or skewness (see specific function for
        details):
            'bias': False to corrected for statistical bias
        The following options are available for percentile (statistic = 'per', see stat_percentile for details):
            'per': Percentile(s) at which to extract score. Values should be in range [0, 100]
        The following options are sometimes available for xarray (see specific function for details):
            'keep_attrs': True to copy the dataset's attributes (attrs) from the original object to the new one
            'method' (stat_percentile): Interpolation method to use when the desired quantile lies between two data
                points
            'weights' (stat_correlation_pearson): array of weights

    Output:
    -------
    :return: float or xarray.DataArray or numpy.ndarray
        The desired statistical value(s).
    """
    arr_i1, arr_i2 = numpy_tools.do_list_to_array(arr_i1), numpy_tools.do_list_to_array(arr_i2)
    # set axis and dimension (if axis is given find dimension name and conversely)
    if isinstance(arr_i1, array_wrapper):
        axis, dim = xarray_base.get_axis_dim(arr_i1, axis=axis, dim=dim)
    elif isinstance(arr_i2, array_wrapper):
        axis, dim = xarray_base.get_axis_dim(arr_i2, axis=axis, dim=dim)
    # known statistics
    stat_1_arr = {
        "kur": statistics.kurtosis, "mea": statistics.mean, "med": statistics.median, "per": statistics.percentile,
        "ske": statistics.skewness, "std": statistics.standard_deviation, "tin": statistics.student_confidence_interval,
        "var": statistics.variance}
    stat_2_arr = {"cor": statistics.correlation_pearson}
    # compute statistic
    if stat in list(stat_1_arr.keys()):
        arr_o = stat_1_arr[stat](arr_i1, axis=axis, dim=dim, **kwargs)
    else:
        arr_o = stat_2_arr[stat](arr_i1, arr_i2, axis=axis, dim=dim, **kwargs)
    return arr_o
# ---------------------------------------------------------------------------------------------------------------------#
