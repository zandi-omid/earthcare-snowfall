#!/usr/bin/env python3
"""Combine verified daily ERA5 files into one NetCDF, copying one hour at a time."""

from __future__ import annotations

import argparse
from datetime import date, timedelta
import hashlib
import json
from pathlib import Path
import shutil

import netCDF4
import numpy as np

from era5_downloader import GROUPS, request_for, verify


def same_attributes(left, right):
    return left.keys() == right.keys() and all(
        np.array_equal(np.asarray(left[key]), np.asarray(right[key])) for key in left
    )


def combine(paths, requests, target, compression):
    expected_times = [
        f"{request['year'][0]}-{request['month'][0]}-{request['day'][0]}T{hour}:00"
        for request in requests for hour in request["time"]
    ]
    partial = target.with_name(target.name + ".part")
    target.parent.mkdir(parents=True, exist_ok=True)
    estimate = sum(path.stat().st_size for path in paths)
    free = shutil.disk_usage(target.parent).free
    print(f"Daily source size: {estimate / 1024**3:.2f} GiB; free space: {free / 1024**3:.1f} GiB", flush=True)
    if free < estimate:
        raise ValueError("insufficient free space for the estimated combined output")
    with netCDF4.Dataset(paths[0]) as first, netCDF4.Dataset(partial, "w", format="NETCDF4") as out:
        time_name = "valid_time" if "valid_time" in first.variables else "time"
        schema = {}
        dimensions = {name: len(dim) for name, dim in first.dimensions.items()}
        out.setncatts(first.__dict__)
        out.setncattr("source_files", json.dumps([str(path) for path in paths]))
        out.setncattr("combination_method", "Hourly concatenation; exact grids; no interpolation or unit conversion")
        out.setncattr("coverage_start", expected_times[0])
        out.setncattr("coverage_end", expected_times[-1])
        for name, length in dimensions.items():
            out.createDimension(name, None if name == time_name else length)
        for name, variable in first.variables.items():
            variable.set_auto_maskandscale(False)
            schema[name] = (variable.dimensions, str(variable.dtype), dict(variable.__dict__))
            attrs = dict(variable.__dict__)
            fill = attrs.pop("_FillValue", None)
            options = {"fill_value": fill} if fill is not None else {}
            if np.dtype(variable.dtype).kind in "fiu" and variable.ndim:
                options.update(zlib=compression > 0, complevel=compression)
                if time_name in variable.dimensions:
                    options["chunksizes"] = tuple(
                        1 if dim == time_name else min(dimensions[dim], 180)
                        for dim in variable.dimensions
                    )
            dest = out.createVariable(name, variable.datatype, variable.dimensions, **options)
            dest.setncatts(attrs)
            dest.set_auto_maskandscale(False)
            if time_name not in variable.dimensions:
                dest[...] = variable[...]
        offset = 0
        for index, (path, request) in enumerate(zip(paths, requests), start=1):
            verify(path, request)
            with netCDF4.Dataset(path) as source:
                if set(source.variables) != set(schema) or set(source.dimensions) != set(dimensions):
                    raise ValueError(f"schema differs in {path.name}")
                for name, dim in source.dimensions.items():
                    if name != time_name and len(dim) != dimensions[name]:
                        raise ValueError(f"dimension {name} differs in {path.name}")
                hours = len(source.dimensions[time_name])
                for name, variable in source.variables.items():
                    variable.set_auto_maskandscale(False)
                    dims, dtype, attrs = schema[name]
                    if variable.dimensions != dims or str(variable.dtype) != dtype or not same_attributes(attrs, variable.__dict__):
                        raise ValueError(f"variable metadata differs: {name} in {path.name}")
                    dest = out.variables[name]
                    if time_name not in dims:
                        if not np.array_equal(variable[...], dest[...]):
                            raise ValueError(f"static coordinate differs: {name} in {path.name}")
                        continue
                    for hour in range(hours):
                        src_index = tuple(hour if dim == time_name else slice(None) for dim in dims)
                        dst_index = tuple(offset + hour if dim == time_name else slice(None) for dim in dims)
                        dest[dst_index] = variable[src_index]
                offset += hours
            print(f"[{index}/{len(paths)}] {path.name}; {offset} hours written", flush=True)
    with netCDF4.Dataset(partial) as result:
        variable = result[time_name]
        decoded = netCDF4.num2date(variable[:], variable.units, calendar=getattr(variable, "calendar", "standard"))
        actual_times = [t.strftime("%Y-%m-%dT%H:%M:%S") for t in decoded]
        if actual_times != expected_times or len(set(actual_times)) != len(actual_times):
            raise ValueError("combined timestamps are missing, duplicated, or out of order")
        if set(result.variables) != set(schema):
            raise ValueError("combined file is missing variables")
        for name, variable in result.variables.items():
            if time_name in variable.dimensions:
                for hour in (0, len(expected_times) - 1):
                    index = tuple(hour if dim == time_name else 0 for dim in variable.dimensions)
                    _ = variable[index]
    partial.replace(target)
    print(f"Combined file: {target.resolve()} ({target.stat().st_size / 1024**3:.2f} GiB)", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=date.fromisoformat, required=True)
    parser.add_argument("--end", type=date.fromisoformat, required=True, help="inclusive UTC day")
    parser.add_argument("--input-dir", type=Path, default=Path("era5_data"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--area", type=float, nargs=4, metavar=("NORTH", "WEST", "SOUTH", "EAST"))
    parser.add_argument("--hours", type=int, nargs="+", default=list(range(24)))
    parser.add_argument("--groups", choices=list(GROUPS), nargs="+", default=list(GROUPS))
    parser.add_argument("--compression-level", type=int, choices=range(10), default=4)
    args = parser.parse_args()
    if args.end < args.start:
        parser.error("end precedes start")
    args.hours = sorted(set(args.hours))
    if any(hour < 0 or hour > 23 for hour in args.hours):
        parser.error("hours must be in 0..23")
    variables = [v for group in dict.fromkeys(args.groups) for v in GROUPS[group]]
    paths, requests = [], []
    for offset in range((args.end - args.start).days + 1):
        day = args.start + timedelta(days=offset)
        request = request_for(day, variables, args.hours, args.area)
        digest = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()[:12]
        paths.append(args.input_dir / f"{day:%Y/%m/%d}" / f"era5_combined_{day:%Y%m%d}_{digest}.nc")
        requests.append(request)
    target = args.output or args.input_dir / f"era5_{args.start:%Y%m%d}_{args.end:%Y%m%d}.nc"
    if target.resolve() in {path.resolve() for path in paths}:
        parser.error("output must differ from daily source files")
    missing = [path for path in paths if not path.is_file()]
    if missing:
        print(f"ERROR: {len(missing)} daily combined files are missing; first: {missing[0]}")
        print("Finish era5_downloader.py with daily combining enabled before combining the period.")
        return 1
    try:
        combine(paths, requests, target, args.compression_level)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        print(f"ERROR: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
