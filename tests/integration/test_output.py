import argparse
import sys
import pathlib

import numpy as np
import xarray

def test_sum(x, y, relative_tolerance=1e-14, keep_time_dim=True):
    """Compute the relative difference between the sum of x and y and compare to relative_tolerance.
    If the relative difference is larger than the tolerance, returns an error message as a string. 

    Arguments:
    x -- xarray.DataArray
    y -- xarray.DataArray

    Keyword arguments:
    relative_tolerance -- tolerance for the relative difference between sums (default 1e-14)
    keep_time_dim -- do not sum over the time dimension (default true)
    """
    if keep_time_dim:
        sum_dims=list(x.dims)
        sum_dims.remove('time_counter')
    else:
        sum_dims=None

    x_sum = x.sum(dim=sum_dims)
    y_sum = y.sum(dim=sum_dims)
    diff = x_sum - y_sum
    rdiff = diff / x_sum

    if np.any(rdiff > relative_tolerance):
        error_msg = "Failed! Relative difference between sums is {0}, which is above tolerance of {1}\n".format(rdiff.data, relative_tolerance)
        return error_msg

def test_local_diff(x, y, relative_tolerance=1e-14):
    """Compute the relative difference between x and y at each location, and compare to
    relative_tolerance.  If the relative difference is larger than the tolerance at any location,
    returns an error message as a string. 

    Arguments:
    x -- xarray.DataArray
    y -- xarray.DataArray

    Keyword arguments:
    relative_tolerance -- tolerance for the relative difference between values (default 1e-14)
    """
    diff = x - y
    rdiff = diff / np.maximum(x, y)
    local_differences = rdiff.where(rdiff > relative_tolerance, drop=True)
    count = local_differences.count()

    if count > 0:
        total = local_differences.sum()
        std = local_differences.std()
        mean = total/count
        minimum = local_differences.min()
        maximum = local_differences.max()

        error_msg = "Found {0} locations outside of tolerance!\n".format(count)
        error_msg += "Sum: {0}, Mean: {1}, Std: {2}, Min: {3}, Max: {4}".format(total, mean, std, minimum, maximum)

        return error_msg

if __name__ == "__main__":
    """Perform numerical test on netcdf outputs, comparing to a golden output"""
    parser = argparse.ArgumentParser(prog="test_output")
    parser.add_argument('filename', help='name of the file to compare between test and golden')
    parser.add_argument('golden_dir', help='directory of the golden output file(s)')
    parser.add_argument('test_dir', help='directory of the test files to compare to the golden output')
    parser.add_argument('-r', '--relative_tolerance', 
            default=1e-14,
            type=float,
            help='relative tolerance for comparisons')

    args = parser.parse_args()

    golden_file = pathlib.Path(args.golden_dir, args.filename).resolve()
    if golden_file.exists():
        golden_ds = xarray.open_dataset(golden_file)
    else:
        sys.exit("Could not find golden file at: {}".format(golden_file))


    test_file = pathlib.Path(args.test_dir, args.filename).resolve()
    if test_file.exists():
        test_ds = xarray.open_dataset(test_file)
    else:
        sys.exit("Could not find test file at: {}".format(test_file))

    error_log = []

    # Perform the tests separately for each variable
    for key in golden_ds.keys():
        if key not in ["deptht_bounds", "time_centered_bounds", "time_counter_bounds"]:
            sum_msg = test_sum(golden_ds[key], test_ds[key], args.relative_tolerance)
            if sum_msg is not None:
                error_log.append("\n".join([key, sum_msg]))
            diff_msg = test_local_diff(golden_ds[key], test_ds[key], args.relative_tolerance)
            if diff_msg is not None:
                error_log.append("\n".join([key, diff_msg]))

    # Check if error_log is empty, if not then tests failed!
    assert not error_log, "Test failed with the following errors:\n{}".format("\n".join(error_log))
