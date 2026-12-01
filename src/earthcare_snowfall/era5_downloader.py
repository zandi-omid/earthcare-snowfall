#!/usr/bin/env python3
"""Download and verify daily ERA5 snowfall and surface meteorology from CDS."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
from datetime import date, timedelta
import hashlib
import fcntl
import json
import logging
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

import netCDF4
import numpy as np


DATASET = "reanalysis-era5-single-levels"
GROUPS = {
    "snowfall": ["snowfall", "convective_snowfall", "large_scale_snowfall"],
    "meteorology": ["2m_temperature", "2m_dewpoint_temperature", "surface_pressure",
                    "total_column_water_vapour", "10m_u_component_of_wind", "10m_v_component_of_wind"],
}
NAMES = {
    "snowfall": "sf", "convective_snowfall": "csf", "large_scale_snowfall": "lsf",
    "2m_temperature": "t2m", "2m_dewpoint_temperature": "d2m", "surface_pressure": "sp",
    "total_column_water_vapour": "tcwv", "10m_u_component_of_wind": "u10",
    "10m_v_component_of_wind": "v10",
}


def append_manifest(path, record):
    # Worker processes share the manifest but never share NetCDF handles.
    with path.open("a") as stream:
        fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        stream.write(json.dumps(record) + "\n")
        stream.flush()
        fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def parallel_days(args, days):
    """Run independent day processes; CDS sessions and NetCDF handles stay isolated."""
    def run_day(day):
        command = [sys.executable, "-u", "-m", "earthcare_snowfall.era5_downloader", *sys.argv[1:],
                   "--start", str(day), "--end", str(day), "--limit-days", "1", "--workers", "1"]
        try:
            return subprocess.run(command, check=False).returncode
        except OSError:
            return 1

    failures = 0
    completed = 0
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs = {executor.submit(run_day, args.start + timedelta(days=i)): args.start + timedelta(days=i)
                for i in range(days)}
        for future in as_completed(jobs):
            day = jobs[future]
            result = future.result()
            completed += 1
            failures += result != 0
            print(f"[Days {completed}/{days}] {day}: {'verified' if result == 0 else 'FAILED'}", flush=True)
    print(f"Daily jobs completed: {completed}; failed days: {failures}", flush=True)
    return 1 if failures else 0


def request_for(day, variables, hours, area):
    request = {
        "product_type": ["reanalysis"], "variable": variables,
        "year": [f"{day.year:04}"], "month": [f"{day.month:02}"], "day": [f"{day.day:02}"],
        "time": [f"{hour:02}:00" for hour in hours],
        "data_format": "netcdf", "download_format": "unarchived",
    }
    if area:
        request["area"] = area  # CDS order: north, west, south, east.
    return request


def verify(path, request):
    """Check variable presence and exact UTC validity times, including split ZIP outputs."""
    expected_times = {f"{request['year'][0]}-{request['month'][0]}-{request['day'][0]}T{h}:00"
                      for h in request["time"]}
    found = set()
    metadata = {}

    def inspect(nc_path):
        with netCDF4.Dataset(nc_path) as ds:
            time_name = "valid_time" if "valid_time" in ds.variables else "time"
            tv = ds.variables[time_name]
            decoded = netCDF4.num2date(tv[:], units=tv.units, calendar=getattr(tv, "calendar", "standard"))
            actual_times = [t.strftime("%Y-%m-%dT%H:%M:%S") for t in np.asarray(decoded).ravel()]
            for variable in request["variable"]:
                name = next((n for n in (NAMES[variable], variable) if n in ds.variables), None)
                if name is None:
                    continue
                data = ds.variables[name]
                if time_name not in data.dimensions:
                    raise ValueError(f"{name} lacks the validity-time dimension")
                if set(actual_times) != expected_times or len(actual_times) != len(expected_times):
                    raise ValueError(f"{name} has unexpected or duplicate validity times")
                if not all(data.shape):
                    raise ValueError(f"empty data variable: {name}")
                # Touch one cell at each hour so unreadable data chunks fail verification.
                index = tuple(slice(None) if dim == time_name else 0 for dim in data.dimensions)
                _ = data[index]
                metadata[name] = {"units": str(getattr(data, "units", "unknown")), "shape": list(data.shape)}
                found.add(variable)

    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as archive, tempfile.TemporaryDirectory() as directory:
            members = [m for m in archive.infolist() if m.filename.lower().endswith(".nc")]
            if not members:
                raise ValueError("CDS archive contains no NetCDF files")
            for i, member in enumerate(members):
                extracted = Path(directory) / f"part_{i}.nc"
                with archive.open(member) as source, extracted.open("wb") as destination:
                    shutil.copyfileobj(source, destination)
                inspect(extracted)
                extracted.unlink()
    else:
        inspect(path)
    missing = set(request["variable"]) - found
    if missing:
        raise ValueError("missing ERA5 variables: " + ", ".join(sorted(missing)))
    return metadata


def combine_daily(paths, target, request):
    """Copy one time slice at a time; retain field metadata and reject grid differences."""
    if target.is_file():
        try:
            return "skipped_verified", verify(target, request)
        except Exception:
            pass
    partial = target.with_name(target.name + ".part")
    with ExitStack() as stack:
        sources = []
        source_labels = []
        for path in paths:
            if zipfile.is_zipfile(path):
                directory = Path(stack.enter_context(tempfile.TemporaryDirectory()))
                with zipfile.ZipFile(path) as archive:
                    for i, member in enumerate(archive.infolist()):
                        if not member.filename.lower().endswith(".nc"):
                            continue
                        extracted = directory / f"member_{i}.nc"
                        with archive.open(member) as src, extracted.open("wb") as dst:
                            shutil.copyfileobj(src, dst)
                        sources.append(stack.enter_context(netCDF4.Dataset(extracted)))
                        source_labels.append(path.name)
            else:
                sources.append(stack.enter_context(netCDF4.Dataset(path)))
                source_labels.append(path.name)
        if not sources:
            raise ValueError("no source NetCDF datasets")
        versions = [source.variables.get("expver") for source in sources]
        present_versions = [version for version in versions if version is not None]
        for version in present_versions:
            version.set_auto_maskandscale(False)
        separate_versions = bool(present_versions) and (
            len(present_versions) != len(sources)
            or any(version.dimensions != present_versions[0].dimensions
                   or not np.array_equal(version[:], present_versions[0][:])
                   or version.__dict__ != present_versions[0].__dict__
                   for version in present_versions[1:])
        )
        version_names = []
        for index, label in enumerate(source_labels):
            group = next((group for group in GROUPS if label.startswith(f"era5_{group}_")),
                         f"source_{index + 1}")
            name = f"expver_{group}" if separate_versions else "expver"
            if separate_versions and name in version_names:
                name += f"_{index + 1}"
            version_names.append(name)
        dimensions = {name: len(dim) for name, dim in sources[0].dimensions.items()}
        with netCDF4.Dataset(partial, "w", format="NETCDF4") as out:
            out.setncatts(sources[0].__dict__)
            out.setncattr("source_files", json.dumps([p.name for p in paths]))
            out.setncattr("combination_method", "Exact grid and coordinate merge; no interpolation or unit conversion")
            for name, length in dimensions.items():
                out.createDimension(name, length)
            for source, version_name in zip(sources, version_names):
                if {name: len(dim) for name, dim in source.dimensions.items()} != dimensions:
                    raise ValueError("source dimensions differ")
                for name, variable in source.variables.items():
                    variable.set_auto_maskandscale(False)
                    output_name = version_name if name == "expver" else name
                    if output_name in out.variables:
                        existing = out.variables[output_name]
                        existing.set_auto_maskandscale(False)
                        if existing.dimensions != variable.dimensions or not np.array_equal(existing[:], variable[:]):
                            raise ValueError(f"shared variable or coordinate differs: {name}")
                        for attribute in ("units", "calendar", "scale_factor", "add_offset"):
                            if getattr(existing, attribute, None) != getattr(variable, attribute, None):
                                raise ValueError(f"shared variable {name} has different {attribute}")
                        continue
                    attributes = dict(variable.__dict__)
                    if separate_versions and "expver" in source.variables:
                        if "coordinates" in attributes:
                            attributes["coordinates"] = " ".join(
                                version_name if coordinate == "expver" else coordinate
                                for coordinate in attributes["coordinates"].split()
                            )
                        if name != "expver" and name not in dimensions and variable.ndim:
                            attributes["source_expver"] = version_name
                    fill = attributes.pop("_FillValue", None)
                    options = {"fill_value": fill} if fill is not None else {}
                    if np.dtype(variable.dtype).kind in "fiu" and variable.ndim:
                        options.update(zlib=True, complevel=4)
                        if "valid_time" in variable.dimensions:
                            options["chunksizes"] = tuple(
                                1 if dim == "valid_time" else min(dimensions[dim], 180)
                                for dim in variable.dimensions
                            )
                    result = out.createVariable(output_name, variable.datatype, variable.dimensions, **options)
                    result.setncatts(attributes)
                    result.set_auto_maskandscale(False)
                    time_dim = next((d for d in ("valid_time", "time") if d in variable.dimensions), None)
                    if time_dim:
                        for hour in range(dimensions[time_dim]):
                            index = tuple(hour if dim == time_dim else slice(None) for dim in variable.dimensions)
                            result[index] = variable[index]
                    else:
                        result[...] = variable[...]
    metadata = verify(partial, request)
    partial.replace(target)
    return "combined_verified", metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=date.fromisoformat, required=True)
    parser.add_argument("--end", type=date.fromisoformat, required=True, help="inclusive UTC day")
    parser.add_argument("--area", type=float, nargs=4, metavar=("NORTH", "WEST", "SOUTH", "EAST"),
                        help="omit for global data; CDS order differs from the EarthCARE bbox")
    parser.add_argument("--hours", type=int, nargs="+", default=list(range(24)))
    parser.add_argument("--groups", choices=list(GROUPS), nargs="+", default=list(GROUPS))
    parser.add_argument("--output-dir", type=Path, default=Path("era5_data"))
    parser.add_argument("--limit-days", type=int, help="restrict to the first N days for a test")
    parser.add_argument("--dry-run", action="store_true", help="show requests without contacting CDS")
    parser.add_argument("--retries", type=int, default=2)
    parser.add_argument("--workers", type=int, default=1,
                        help="concurrent day jobs (1..4; start with 2; default: 1)")
    parser.add_argument("--combine-daily", action=argparse.BooleanOptionalAction, default=True,
                        help="also write one daily NetCDF containing all requested variables (default: enabled)")
    parser.add_argument("--merge-only", action="store_true", help="combine existing verified downloads without contacting CDS")
    args = parser.parse_args()
    if not 1 <= args.workers <= 4:
        parser.error("--workers must be in 1..4")
    if args.end < args.start or args.retries < 0 or (args.limit_days is not None and args.limit_days < 1):
        parser.error("invalid date range, retry count, or day limit")
    args.hours = sorted(set(args.hours))
    args.groups = list(dict.fromkeys(args.groups))
    if not args.hours or any(h < 0 or h > 23 for h in args.hours):
        parser.error("hours must be in 0..23 UTC")
    if args.area:
        north, west, south, east = args.area
        if not (-90 <= south < north <= 90 and -180 <= west < east <= 180):
            parser.error("area must satisfy south < north and west < east within geographic bounds")
    days = (args.end - args.start).days + 1
    days = min(days, args.limit_days) if args.limit_days else days
    print(f"ERA5: {days} days, {len(args.hours)} hours/day, {len(args.groups)} request groups/day", flush=True)
    print("Coverage:", args.area or "global", "(north, west, south, east)", flush=True)
    if args.dry_run:
        for group in args.groups:
            print(json.dumps({"dataset": DATASET, "group": group,
                              "first_day_request": request_for(args.start, GROUPS[group], args.hours, args.area)}, indent=2))
        return 0
    args.output_dir.mkdir(parents=True, exist_ok=True)
    print(f"Free disk space: {shutil.disk_usage(args.output_dir).free / 1024**3:.1f} GiB", flush=True)
    print(f"CDS output size is unknown until retrieval; concurrent day jobs: {args.workers}.", flush=True)
    client = None
    try:
        import cdsapi
        # Suppress HTTP/client logs which can contain temporary signed download URLs.
        logging.getLogger("cdsapi").setLevel(logging.CRITICAL)
        logging.getLogger("ecmwf.datastores").setLevel(logging.CRITICAL)
        if not args.merge_only:
            client = cdsapi.Client(quiet=True, debug=False, timeout=120, retry_max=3, sleep_max=30)
    except Exception as exc:
        print(f"CDS client setup failed ({type(exc).__name__}); configure ~/.cdsapirc locally.")
        return 2
    if args.workers > 1:
        return parallel_days(args, days)
    manifest = args.output_dir / "manifest.jsonl"
    counts = {"downloaded_verified": 0, "skipped_verified": 0, "failed": 0}
    total_bytes = 0
    merge_failures = 0
    for offset in range(days):
        day = args.start + timedelta(days=offset)
        directory = args.output_dir / f"{day:%Y/%m/%d}"
        directory.mkdir(parents=True, exist_ok=True)
        day_paths = []
        for group in args.groups:
            request = request_for(day, GROUPS[group], args.hours, args.area)
            digest = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()[:12]
            stem = directory / f"era5_{group}_{day:%Y%m%d}_{digest}"
            candidates = [stem.with_suffix(".nc"), stem.with_suffix(".zip")]
            partial = stem.with_suffix(".part")
            status, metadata, target, error = "failed", {}, candidates[0], None
            print(f"[{day} {group}]", flush=True)
            for existing in candidates:
                if existing.is_file():
                    try:
                        metadata = verify(existing, request)
                        status, target = "skipped_verified", existing
                        break
                    except Exception:
                        print("Existing output failed verification; retrieving again.", flush=True)
            if status != "skipped_verified" and args.merge_only:
                error = "missing_verified_source_for_merge"
            elif status != "skipped_verified":
                for attempt in range(args.retries + 1):
                    try:
                        client.retrieve(DATASET, request, str(partial))
                        metadata = verify(partial, request)
                        target = candidates[1] if zipfile.is_zipfile(partial) else candidates[0]
                        partial.replace(target)
                        status, error = "downloaded_verified", None
                        break
                    except Exception as exc:
                        error = type(exc).__name__  # Never log HTTP bodies, credentials, or signed URLs.
                        if attempt < args.retries:
                            print(f"Attempt failed ({error}); retrying.", flush=True)
                            time.sleep(min(2 ** (attempt + 1), 30))
            size = target.stat().st_size if status != "failed" else 0
            counts[status] += 1
            total_bytes += size
            if status != "failed":
                day_paths.append(target)
            record = {"day": str(day), "group": group, "request": request,
                      "filename": str(target), "status": status, "bytes": size,
                      "metadata": metadata, "error": error}
            append_manifest(manifest, record)
            print(f"  {status}; {size / 1024**2:.1f} MiB" + (f"; error type: {error}" if error else ""), flush=True)
        if args.combine_daily and len(day_paths) == len(args.groups):
            variables = [v for group in args.groups for v in GROUPS[group]]
            combined_request = request_for(day, variables, args.hours, args.area)
            digest = hashlib.sha256(json.dumps(combined_request, sort_keys=True).encode()).hexdigest()[:12]
            target = directory / f"era5_combined_{day:%Y%m%d}_{digest}.nc"
            try:
                status, metadata = combine_daily(day_paths, target, combined_request)
                record = {"day": str(day), "group": "combined", "request": combined_request,
                          "filename": str(target), "status": status, "bytes": target.stat().st_size,
                          "metadata": metadata, "error": None}
                print(f"  Combined daily file: {target} ({status})", flush=True)
            except Exception as exc:
                merge_failures += 1
                record = {"day": str(day), "group": "combined", "filename": str(target),
                          "status": "failed", "error": type(exc).__name__}
                print(f"  Daily merge failed ({type(exc).__name__})", flush=True)
            append_manifest(manifest, record)
    print(json.dumps(counts), f"verified size: {total_bytes / 1024**3:.2f} GiB", flush=True)
    print(f"Daily merge failures: {merge_failures}", flush=True)
    return 1 if counts["failed"] or merge_failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
