#!/usr/bin/env python3
"""Reproducible individual-profile EarthCARE/ATMS coincidence datasets."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sqlite3
import sys

import h5py
import netCDF4
import numpy as np
from pyproj import Geod
from scipy.spatial import cKDTree

from earthcare_snowfall.collocate_earthcare_noaa import filename_interval, _neighbor_spacing
from earthcare_snowfall.inspect_ac_tc import frame_metadata, parse_definition


SCHEMA = "001"
GEOD = Geod(ellps="WGS84")
# Minimum metric radius of WGS84: conservative spherical search, then exact distances.
MIN_RADIUS_KM = 6335.439
STATUSES = {0: "matched", 1: "invalid_cpr_coordinates_or_time",
            2: "no_observation_within_distance", 3: "spatial_candidates_outside_time_window",
            4: "no_candidate_files", 5: "no_valid_atms_observations"}
TIME_UNITS = "seconds since 1970-01-01 00:00:00 UTC"
DEFAULTS = dict(max_abs_time_difference_minutes=60.0, max_distance_km=25.0,
                context_scans=50, store_context=True, workers=2, compression=2,
                ac_tc_dir="earthcare_data/AC__TC__2B", noaa_dir="box_data",
                index="collocation_datasets/atms_index.sqlite",
                output_dir="collocation_datasets", quicklooks=False, classification_mapping=None,
                fixed_height={}, era5_dir=None, analysis_period_utc=None)


def json_value(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray):
        return [json_value(v) for v in value.tolist()] if value.ndim else json_value(value.item())
    if isinstance(value, np.generic):
        return json_value(value.item())
    if isinstance(value,float) and not np.isfinite(value):
        return None
    if isinstance(value, dict):
        return {str(k): json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_value(v) for v in value]
    return value


def digest(value):
    return hashlib.sha256(json.dumps(json_value(value), sort_keys=True).encode()).hexdigest()


def fingerprint(path):
    stat = path.stat()
    return dict(filename=path.name, bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def seconds(variable):
    """Decode only declared fills/packing, not questionable retrieval valid ranges."""
    values = decoded(variable)
    units = getattr(variable, "units", "")
    if "since" not in units:
        description = getattr(variable, "long_name", "")
        if variable.name != "BeamTime" or "1958/01/01 00:00:00 UTC" not in description:
            raise ValueError(f"unresolved time units: {variable.name}")
        units = "seconds since 1958-01-01 00:00:00 UTC"
    calendar = getattr(variable, "calendar", "standard")
    if calendar not in ("standard", "gregorian", "proleptic_gregorian"):
        raise ValueError(f"unsupported UTC calendar: {calendar}")
    output = np.full(values.shape, np.nan)
    good = np.isfinite(values)
    dates = netCDF4.num2date(values[good], units, calendar,
                            only_use_cftime_datetimes=False)
    output[good] = netCDF4.date2num(dates, TIME_UNITS, calendar="proleptic_gregorian")
    return output


def decoded(variable, selection=None):
    variable.set_auto_maskandscale(False)
    raw = np.asarray(variable[...] if selection is None else variable[selection])
    result = raw.astype(float)
    invalid = ~np.isfinite(result)
    for attribute in ("_FillValue", "missing_value"):
        for fill in np.asarray(getattr(variable, attribute, [])).ravel():
            invalid |= raw == fill
    result = result * getattr(variable, "scale_factor", 1) + getattr(variable, "add_offset", 0)
    result[invalid] = np.nan
    return result


def utc(value):
    return datetime.fromtimestamp(float(value), timezone.utc).isoformat().replace("+00:00", "Z")


def valid_geo(lat, lon, time):
    return np.isfinite(lat) & np.isfinite(lon) & np.isfinite(time) & (np.abs(lat) <= 90) & (np.abs(lon) <= 180)


def vectors(lat, lon):
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    return np.column_stack((np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)))


def match_profiles(cpr, atms, max_distance_km, max_minutes, have_files=True):
    n = len(cpr["time"])
    selected = np.full(n, -1, dtype=np.int64)
    status = np.full(n, 2 if have_files else 4, dtype=np.int8)
    distance, delta = np.full(n, np.nan), np.full(n, np.nan)
    good_cpr = valid_geo(cpr["latitude"], cpr["longitude"], cpr["time"])
    status[~good_cpr] = 1
    good = valid_geo(atms["latitude"], atms["longitude"], atms["time"])
    original = np.flatnonzero(good)
    if not len(original):
        status[good_cpr] = 5 if have_files else 4
        return selected, status, distance, delta
    tree = cKDTree(vectors(atms["latitude"][good], atms["longitude"][good]))
    radius = 2 * np.sin(min(max_distance_km / MIN_RADIUS_KM, np.pi) / 2)
    for profile in np.flatnonzero(good_cpr):
        indices = original[tree.query_ball_point(vectors(
            cpr["latitude"][[profile]], cpr["longitude"][[profile]])[0], radius)]
        if not len(indices):
            continue
        if len(indices)==1:
            meters=np.array([GEOD.inv(float(cpr["longitude"][profile]),float(cpr["latitude"][profile]),
                                      float(atms["longitude"][indices[0]]),float(atms["latitude"][indices[0]]))[2]])
        else:
            _, _, meters = GEOD.inv(np.full(len(indices), cpr["longitude"][profile]),
                                    np.full(len(indices), cpr["latitude"][profile]),
                                    atms["longitude"][indices], atms["latitude"][indices])
        within = meters <= max_distance_km * 1000
        indices, meters = indices[within], meters[within]
        if not len(indices):
            continue
        signed = cpr["time"][profile] - atms["time"][indices]
        eligible = np.abs(signed) <= max_minutes * 60
        if not eligible.any():
            status[profile] = 3
            continue
        indices, meters, signed = indices[eligible], meters[eligible], signed[eligible]
        order = np.lexsort((atms["pixel"][indices], atms["scan"][indices],
                            atms["source"][indices], np.abs(signed), meters))
        choice = order[0]
        selected[profile], status[profile] = indices[choice], 0
        distance[profile], delta[profile] = meters[choice] / 1000, signed[choice]
    return selected, status, distance, delta


def db_connect(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(path)
    connection.execute("CREATE TABLE IF NOT EXISTS files (path TEXT PRIMARY KEY, bytes INTEGER, mtime INTEGER, start REAL, end REAL, platform TEXT, metadata TEXT, error TEXT)")
    connection.execute("CREATE INDEX IF NOT EXISTS time_index ON files(start,end)")
    connection.execute("CREATE TABLE IF NOT EXISTS coverage (start REAL, end REAL)")
    return connection


def index_atms(config, start, end):
    lower = datetime.fromisoformat(start).replace(tzinfo=timezone.utc).timestamp()
    upper = datetime.fromisoformat(end).replace(tzinfo=timezone.utc).timestamp() + 86400
    padding = config["max_abs_time_difference_minutes"] * 60
    paths = sorted(Path(config["noaa_dir"]).rglob("*.nc"))
    database = db_connect(Path(config["index"]))
    count, errors = 0, 0
    cached = {row[0]: row[1:] for row in database.execute("SELECT path,bytes,mtime FROM files")}
    for path in paths:
        interval = filename_interval(path)
        if interval is not None:
            lo = float((interval[0] - np.datetime64("1970-01-01")) / np.timedelta64(1, "s"))
            hi = float((interval[1] - np.datetime64("1970-01-01")) / np.timedelta64(1, "s"))
            # Filenames preselect granules only. Expanded bounds include scan-time rounding.
            if hi < lower - padding - 60 or lo > upper + padding + 60:
                continue
        resolved = str(path.resolve())
        stat = path.stat()
        count += 1
        if cached.get(resolved) == (stat.st_size, stat.st_mtime_ns):
            continue
        try:
            with netCDF4.Dataset(path) as dataset:
                if str(getattr(dataset, "instrument", "")).upper() != "ATMS":
                    raise ValueError("not identified as ATMS")
                platform = str(getattr(dataset, "platform", ""))
                if not platform:
                    raise ValueError("missing platform metadata")
                times = seconds(dataset["BeamTime"])
                finite = times[np.isfinite(times)]
                if not len(finite):
                    raise ValueError("no valid scan times")
                metadata = dict(platform=platform, attributes=json_value(dataset.__dict__),
                                variables={n: dict(dimensions=v.dimensions, dtype=str(v.dtype),
                                                  attributes=json_value(v.__dict__)) for n, v in dataset.variables.items()},
                                dimensions={n: len(d) for n, d in dataset.dimensions.items()})
                database.execute("INSERT OR REPLACE INTO files VALUES (?,?,?,?,?,?,?,?)",
                                 (resolved, stat.st_size, stat.st_mtime_ns, float(finite.min()),
                                  float(finite.max()), platform, json.dumps(metadata), None))
        except Exception as exc:
            errors += 1
            database.execute("INSERT OR REPLACE INTO files VALUES (?,?,?,?,?,?,?,?)",
                             (resolved, stat.st_size, stat.st_mtime_ns, None, None, "", "{}", str(exc)))
        if count % 500 == 0:
            database.commit()
            print(f"Indexed {count} granules; new failures {errors}", flush=True)
    database.execute("INSERT INTO coverage VALUES (?,?)", (lower - padding, upper + padding))
    database.commit()
    unresolved = database.execute("SELECT COUNT(*) FROM files WHERE error IS NOT NULL").fetchone()[0]
    database.close()
    print(f"Index complete: {count} in requested period; unresolved index errors {unresolved}")
    return int(bool(unresolved))


def candidate_paths(index, start, end, padding):
    with sqlite3.connect(index) as database:
        coverage = database.execute("SELECT start,end FROM coverage ORDER BY start").fetchall()
        covered_until = start - padding
        for lower, upper in coverage:
            if lower <= covered_until:
                covered_until = max(covered_until, upper)
        if covered_until < end + padding:
            raise ValueError("ATMS index does not cover this scene/window; rerun index for these dates")
        if database.execute("SELECT COUNT(*) FROM files WHERE error IS NOT NULL").fetchone()[0]:
            raise ValueError("ATMS index has unresolved errors; fix inputs and rerun index")
        return sorted([Path(row[0]) for row in database.execute(
            "SELECT path FROM files WHERE start<=? AND end>=?", (end + padding, start - padding))],
            key=lambda path: (path.name, str(path)))


def read_cpr(path):
    with netCDF4.Dataset(path) as dataset:
        science = dataset.groups["ScienceData"]
        result = {n: decoded(science[n]) for n in ("latitude", "longitude")}
        result["time"] = seconds(science["time"])
    with h5py.File(path) as dataset:
        metadata = frame_metadata(dataset)
    return result, metadata


def align_ac_tc(acm_path, tc_path):
    cpr, meta = read_cpr(acm_path)
    other, tc_meta = read_cpr(tc_path)
    if any(str(meta[k]) != str(tc_meta[k]) for k in ("orbitNumber", "frameID")):
        raise ValueError("ACM-CAP and AC-TC orbit/frame identities differ")
    with netCDF4.Dataset(acm_path) as a, netCDF4.Dataset(tc_path) as b:
        acm, tc = a.groups["ScienceData"], b.groups["ScienceData"]
        at, ct = decoded(acm["time"]), decoded(tc["time"])
        if getattr(acm["time"], "units", None) == getattr(tc["time"], "units", None):
            if getattr(acm["time"], "calendar", "standard") != getattr(tc["time"], "calendar", "standard"):
                raise ValueError("AC-TC time calendars differ")
        else:
            at, ct = cpr["time"], other["time"]
        if not np.isfinite(at).all() or not np.isfinite(ct).all():
            raise ValueError("invalid times prevent exact AC-TC alignment")
        if len(np.unique(at)) != len(at) or len(np.unique(ct)) != len(ct):
            raise ValueError("duplicate profile times prevent exact AC-TC alignment")
        _, ai, ci = np.intersect1d(at, ct, return_indices=True)
        if not np.array_equal(np.sort(ai), np.arange(len(at))):
            raise ValueError("AC-TC does not cover every ACM-CAP profile")
        ci=ci[np.argsort(ai)]
        for name in ("latitude", "longitude", "height"):
            left, right = decoded(acm[name]), decoded(tc[name])[ci]
            if left.shape != right.shape or not np.allclose(left, right, atol=1e-6, rtol=0, equal_nan=True):
                raise ValueError(f"AC-TC {name} does not align with ACM-CAP")
        variable = tc["synergetic_target_classification"]
        definitions = parse_definition(getattr(variable, "definition", None))
        if not definitions:
            raise ValueError("AC-TC classification lacks parseable file definitions")
        observed = np.unique(decoded(variable)).tolist()
        unresolved = [int(code) for code in observed if np.isfinite(code) and int(code) not in definitions]
        audit = dict(definitions=definitions, unresolved_codes=unresolved,
                     code_17=definitions.get(17, "unresolved"), additional_tc_profiles=len(ct)-len(at),
                     alignment="exact times; orbit/frame, geolocation and heights checked",
                     metadata=json_value(tc_meta))
    return ci, audit


def read_atms(paths):
    arrays = {name: [] for name in ("latitude", "longitude", "time", "scan", "pixel", "source")}
    for source, path in enumerate(paths):
        with netCDF4.Dataset(path) as dataset:
            lat, lon = decoded(dataset["Latitude"]), decoded(dataset["Longitude"])
            if dataset["SFR"].dimensions != ("Scanline", "Field_of_view") or lon.shape != lat.shape:
                raise ValueError(f"unrecognized ATMS swath schema: {path.name}")
            time = seconds(dataset["BeamTime"])
            if time.shape == (lat.shape[0],):
                time = np.broadcast_to(time[:, None], lat.shape)
            elif time.shape != lat.shape:
                raise ValueError("ATMS time is neither scan-level nor pixel-level")
            nscan, npixel = lat.shape
            values = dict(latitude=lat.ravel(), longitude=lon.ravel(), time=time.ravel(),
                          scan=np.repeat(np.arange(nscan), npixel), pixel=np.tile(np.arange(npixel), nscan),
                          source=np.full(lat.size, source))
            for name in arrays:
                arrays[name].append(values[name])
    return {name: np.concatenate(values) if values else np.array([], dtype=int if name in (
        "scan", "pixel", "source") else float) for name, values in arrays.items()}


def attrs_copy(source, target):
    for name in source.ncattrs():
        if name not in ("_FillValue", "_NCProperties", "DIMENSION_LIST", "REFERENCE_LIST", "NAME", "_Netcdf4Coordinates", "_Netcdf4Dimid"):
            target.setncattr(name, source.getncattr(name))


def create_like(group, name, variable, dimensions, compression):
    options = {}
    if "_FillValue" in variable.ncattrs():
        options["fill_value"] = variable.getncattr("_FillValue")
    if variable.dtype != str and np.dtype(variable.dtype).kind in "iuf" and dimensions:
        options.update(zlib=compression > 0, complevel=compression)
        options["chunksizes"] = tuple(min(len(group.dimensions[d]), 256 if d in ("profile", "scan") else 242)
                                        for d in dimensions)
    target = group.createVariable(name, variable.datatype, dimensions, **options)
    attrs_copy(variable, target)
    target.set_auto_maskandscale(False)
    variable.set_auto_maskandscale(False)
    return target


def equal(left, right):
    if np.asarray(left).dtype.kind == "f":
        return np.array_equal(left, right, equal_nan=True)
    return np.array_equal(left, right)


def copy_science(path, group, compression, indices=None):
    with netCDF4.Dataset(path) as dataset:
        source = dataset.groups["ScienceData"]
        attrs_copy(source, group)
        group.source_filename = path.name
        group.native_variable_names = json.dumps(list(source.variables))
        remap = {"along_track": "profile", "JSG_height": "bin"}
        for name, dim in source.dimensions.items():
            group.createDimension(remap.get(name, name), len(indices) if indices is not None and name == "along_track" else len(dim))
        for name, variable in source.variables.items():
            dims = tuple(remap.get(d, d) for d in variable.dimensions)
            target = create_like(group, name, variable, dims, compression)
            if "along_track" in variable.dimensions:
                axis = variable.dimensions.index("along_track")
                count = len(group.dimensions["profile"])
                for start in range(0, count, 256):
                    stop = min(start + 256, count)
                    selection = [slice(None)] * variable.ndim
                    selection[axis] = slice(start, stop) if indices is None else indices[start:stop]
                    values = variable[tuple(selection)]
                    selection[axis] = slice(start, stop)
                    target[tuple(selection)] = values
                    if not equal(target[tuple(selection)], values):
                        raise ValueError(f"native variable round-trip failed: {name}")
            else:
                target[...] = variable[...]
                if not equal(target[...], variable[...]):
                    raise ValueError(f"native variable round-trip failed: {name}")
        index = group.createVariable("original_along_track_index", "i8", ("profile",))
        index[:] = np.arange(len(group.dimensions["profile"])) if indices is None else indices
        group.vertical_order = "native order retained; no vertical regridding"
        group.height_reference_status = "native metadata preserved; no verified terrain-relative transformation applied"
        if "height" in group.variables:
            heights=decoded(group["height"])
            differences=np.diff(heights,axis=-1)
            finite=differences[np.isfinite(differences)]
            group.native_height_order=("descending" if len(finite) and np.all(finite<=0)
                                       else "ascending" if len(finite) and np.all(finite>=0) else "mixed_or_missing")
            if heights.ndim==2:
                group.height_varies_between_profiles=int(not np.allclose(heights,heights[0],equal_nan=True))


def add_variable(group, name, values, dimensions, **attrs):
    values = np.asarray(values)
    dtype = str if values.dtype.kind in "UO" else values.dtype
    options = {"fill_value": np.nan} if values.dtype.kind == "f" else {}
    variable = group.createVariable(name, dtype, dimensions, **options)
    variable.setncatts(attrs)
    variable[:] = values
    return variable


def copy_atms(paths, atms, selected, matched_group, context, config):
    valid = selected >= 0
    assigned_source = np.full(len(selected),-1)
    assigned_source[valid] = atms["source"][selected[valid]]
    schema = None
    obs_ids = np.full(len(selected), "", dtype=object)
    for source, path in enumerate(paths):
        rows = np.flatnonzero(valid & (assigned_source == source))
        if not len(rows) and (valid.any() or schema is not None):
            continue
        indices = selected[rows]
        scans, pixels = atms["scan"][indices].astype(int), atms["pixel"][indices].astype(int)
        with netCDF4.Dataset(path) as dataset:
            usable = {n: v for n, v in dataset.variables.items() if v.dimensions and
                      v.dimensions[0] == "Scanline"}
            current = {n: (v.dimensions, str(v.dtype), {a: json_value(v.getncattr(a)) for a in
                        ("units", "scale_factor", "add_offset", "_FillValue", "definition", "long_name") if a in v.ncattrs()})
                       for n, v in usable.items()}
            if schema is not None and current != schema:
                raise ValueError("matched ATMS schemas differ; process incompatible products separately")
            if schema is None:
                schema = current
                matched_group.native_variable_names = json.dumps(list(usable))
                for name, variable in usable.items():
                    dims = ("profile",) + variable.dimensions[2:] if "Field_of_view" in variable.dimensions else ("profile",) + variable.dimensions[1:]
                    for d in dims[1:]:
                        if d not in matched_group.dimensions:
                            matched_group.createDimension(d, len(dataset.dimensions[d]))
                    target = create_like(matched_group, name, variable, dims, config["compression"])
                    target.source_dimensions = " ".join(variable.dimensions)
            if not len(rows):
                continue
            for name, variable in usable.items():
                variable.set_auto_maskandscale(False)
                values = variable[:]
                chosen = values[scans, pixels] if "Field_of_view" in variable.dimensions else values[scans]
                matched_group[name][rows] = chosen
                if not equal(matched_group[name][rows], chosen):
                    raise ValueError(f"ATMS round-trip failed: {name}")
            if getattr(dataset["SFR"], "units", "") != "mm/hr":
                raise ValueError("unrecognized ATMS SFR units")
            if "SFR_decoded" not in matched_group.variables:
                add_variable(matched_group, "SFR_decoded", np.full(len(selected), np.nan),
                             ("profile",), units="mm h-1", definition="packing and explicit fills decoded; native valid_range not applied because it masks valid zeros and outliers; raw SFR retained")
            matched_group["SFR_decoded"][rows] = decoded(dataset["SFR"])[scans, pixels]
            if "SD" in dataset.variables:
                if "SD_code" not in matched_group.variables:
                    add_variable(matched_group, "SD_code", np.full(len(selected), np.nan),
                                 ("profile",), units="1", definition="native SD code with explicit fills/packing decoded, ignoring valid_range; unresolved codes such as -17 retained; raw SD and definition retained")
                matched_group["SD_code"][rows] = decoded(dataset["SD"])[scans,pixels]
            cross, along = _neighbor_spacing(decoded(dataset["Latitude"]), decoded(dataset["Longitude"]))
            for name, values in (("cross_track_center_spacing_km", cross), ("along_track_center_spacing_km", along)):
                if name not in matched_group.variables:
                    add_variable(matched_group, name, np.full(len(selected), np.nan), ("profile",),
                                 units="km", definition="neighbor center spacing, NOT footprint diameter")
                matched_group[name][rows] = values[scans, pixels]
            source_id = hashlib.sha256(path.name.encode()).hexdigest()
            obs_ids[rows] = [f"{source_id}:{s}:{p}" for s, p in zip(scans, pixels)]
            if context is not None:
                subgroup = context.createGroup(f"source_{source:04d}")
                attrs_copy(dataset, subgroup)
                subgroup.source_filename = path.name
                subgroup.source_id = source_id
                subgroup.native_variable_names = json.dumps(list(dataset.variables))
                first = max(0, int(scans.min()) - config["context_scans"])
                last = min(len(dataset.dimensions["Scanline"]), int(scans.max()) + config["context_scans"] + 1)
                for name, dim in dataset.dimensions.items():
                    subgroup.createDimension(name, last - first if name == "Scanline" else len(dim))
                for name, variable in dataset.variables.items():
                    target = create_like(subgroup, name, variable, variable.dimensions, config["compression"])
                    selection = tuple(slice(first, last) if d == "Scanline" else slice(None) for d in variable.dimensions)
                    values = variable[selection] if variable.ndim else variable[...]
                    target[...] = values
                    if not equal(target[...], values):
                        raise ValueError(f"context round-trip failed: {name}")
                add_variable(subgroup, "original_scan_index", np.arange(first, last), ("Scanline",))
                subgroup.context_only = "not additional collocation records; margin clipped to this source granule"
    add_variable(matched_group, "observation_id", obs_ids, ("profile",),
                 definition="SHA256(source filename):original scan:original pixel; repeated IDs intentional")
    if "SFR_decoded" not in matched_group.variables:
        add_variable(matched_group,"SFR_decoded",np.full(len(selected),np.nan),("profile",),units="mm h-1")


def header_json(path):
    fields = {}
    with h5py.File(path) as dataset:
        def visit(name, node):
            if isinstance(node, h5py.Dataset):
                fields[name] = json_value(node[()])
        dataset["HeaderData"].visititems(visit)
    return json.dumps(fields)


def bounds(lat, lon):
    good = np.isfinite(lat) & np.isfinite(lon) & (np.abs(lat) <= 90) & (np.abs(lon) <= 180)
    if not good.any():
        return {}
    circle = np.sort(lon[good] % 360)
    gaps = np.diff(np.r_[circle, circle[0] + 360])
    gap = int(np.argmax(gaps))
    west, east = circle[(gap + 1) % len(circle)], circle[gap]
    west, east = (west + 180) % 360 - 180, (east + 180) % 360 - 180
    return dict(south=float(lat[good].min()), north=float(lat[good].max()),
                west=float(west), east=float(east), crosses_dateline=bool(west > east))


def verify_output(path, expected_digest, dataset=None):
    with (nullcontext(dataset) if dataset is not None else netCDF4.Dataset(path)) as dataset:
        if dataset.getncattr("complete") != 1 or dataset.processing_digest != expected_digest or dataset.schema_version != SCHEMA:
            raise ValueError("output completion/configuration/version mismatch")
        n = len(dataset.groups["MATCH"].dimensions["profile"])
        for name in ("ACM_CAP_2B", "AC__TC__2B", "ATMS", "MATCH"):
            if len(dataset.groups[name].dimensions["profile"]) != n:
                raise ValueError("output profile counts differ")
            group=dataset.groups[name]
            if "native_variable_names" in group.ncattrs() and not set(json.loads(group.native_variable_names)) <= set(group.variables):
                raise ValueError(f"output is missing native variables in {name}")
        match = dataset.groups["MATCH"]
        status = match["status"][:]
        valid = status == 0
        delta, distance = match["signed_time_difference_seconds"][:], match["distance_km"][:]
        configuration = json.loads(dataset.processing_configuration)
        if configuration.get('analysis_period_utc'):
            lo,hi=[datetime.fromisoformat(value.replace('Z','+00:00')).timestamp()
                   for value in configuration['analysis_period_utc']]
            reference=decoded(match['earthcare_time'])
            np.testing.assert_array_equal(match['in_analysis_period'][:],
                                          (np.isfinite(reference)&(reference>=lo)&(reference<hi)).astype('i1'))
        if 'fixed_height' in configuration:
            from earthcare_snowfall.earthcare_fixed_height import verify_group
            verify_group(dataset)
        if configuration.get('era5_dir'):
            from earthcare_snowfall.earthcare_era5 import verify_group as verify_era5
            verify_era5(dataset)
        if (np.abs(delta[valid]) > configuration["max_abs_time_difference_minutes"] * 60).any() or (
            distance[valid] > configuration["max_distance_km"]).any():
            raise ValueError("output matches violate configured thresholds")
        if int(valid.sum()) != dataset.matched_profiles:
            raise ValueError("output matched count inconsistent")
        if not np.allclose(delta[valid], match["earthcare_time"][:][valid] - match["atms_time"][:][valid], atol=1e-6, rtol=0):
            raise ValueError("output time-difference sign/values incorrect")
        if not np.ma.getmaskarray(match["atms_time"][:])[~valid].all():
            raise ValueError("unmatched records have nonmissing ATMS time")
        if configuration["store_context"]:
            context=dataset.groups["ATMS_CONTEXT"]
            sources=match["atms_source_index"][:]
            scans=match["atms_scan_index"][:]
            for source in np.unique(sources[valid]):
                group=context.groups[f"source_{int(source):04d}"]
                if not set(json.loads(group.native_variable_names))<=set(group.variables):
                    raise ValueError("context is missing native variables")
                if not np.isin(scans[valid & (sources==source)],group["original_scan_index"][:]).all():
                    raise ValueError("context does not cover selected native scans")
        return json.loads(dataset.manifest_record)


def process_scene(acm_path, config):
    path = Path(acm_path)
    cpr, meta = read_cpr(path)
    valid_times = cpr["time"][np.isfinite(cpr["time"])]
    if not len(valid_times):
        raise ValueError("scene has no valid CPR observation times")
    start, end = float(valid_times.min()), float(valid_times.max())
    frame = path.stem.rsplit("_", 1)[-1]
    tc_paths = ([Path(config['_ac_tc_path'])] if config.get('_ac_tc_path') else
                sorted(Path(config["ac_tc_dir"]).rglob(f"*_{frame}.h5")))
    baseline = path.name.split("_")[1][-2:]
    tc_paths = [tc for tc in tc_paths if tc.name.split("_")[1][-2:] == baseline]
    if len(tc_paths) != 1:
        raise ValueError(f"need exactly one matching baseline AC-TC file for {frame}; found {len(tc_paths)}")
    tc_path = tc_paths[0]
    ci, classification = align_ac_tc(path, tc_path)
    paths = candidate_paths(config["index"], start, end, config["max_abs_time_difference_minutes"] * 60)
    if len({source.name for source in paths})!=len(paths):
        raise ValueError("ambiguous ATMS source filename copies; index one authoritative input directory")
    with sqlite3.connect(config["index"]) as index:
        provenance = []
        for source in paths:
            stored = index.execute("SELECT bytes,mtime,platform,metadata FROM files WHERE path=?", (str(source),)).fetchone()
            fp = fingerprint(source)
            if (fp["bytes"], fp["mtime_ns"]) != tuple(stored[:2]):
                raise ValueError("ATMS input changed since indexing; rerun index")
            provenance.append(dict(**fp, source_id=hashlib.sha256(source.name.encode()).hexdigest(),
                                   platform=stored[2], product_metadata=json.loads(stored[3])))
    platforms = sorted({entry["platform"] for entry in provenance})
    science_config = {k: v for k, v in config.items() if not k.startswith('_') and k not in ("workers", "output_dir", "quicklooks", "index", "noaa_dir", "ac_tc_dir")}
    from earthcare_snowfall.earthcare_classification import default_mapping, validate_mapping
    mapping=validate_mapping(json.loads(Path(config['classification_mapping']).read_text())
                             if config.get('classification_mapping') else default_mapping())
    science_config['classification_mapping']=mapping
    era5_sources = None
    if config.get('era5_dir'):
        from earthcare_snowfall.earthcare_era5 import required_sources
        valid = valid_geo(cpr['latitude'], cpr['longitude'], cpr['time'])
        era5_sources = required_sources(cpr['time'][valid], config['era5_dir'])
    software = hashlib.sha256(b"".join(Path(__file__).with_name(name).read_bytes() for name in (
        "earthcare_atms_pipeline.py", "collocate_earthcare_noaa.py", "inspect_ac_tc.py",
        "earthcare_classification.py", "earthcare_classification_io.py",
        "earthcare_fixed_height.py", "earthcare_era5.py", "collocate_era5_snowfall.py",
        "scene_naming.py"))).hexdigest()
    process_digest = digest(dict(schema=SCHEMA, software=software, configuration=science_config,
                                 acm=fingerprint(path), ac_tc=fingerprint(tc_path), atms=provenance,
                                 era5=era5_sources))
    from earthcare_snowfall.scene_naming import versioned_path
    kind='earthcare_atms_era5' if config.get('era5_dir') else 'earthcare_atms'
    target=versioned_path(config['output_dir'],f'{frame}_{kind}',process_digest)
    if target.exists():
        try:
            record = verify_output(target, process_digest)
            from earthcare_snowfall.earthcare_classification_io import verify_extension
            verify_extension(target,process_digest)
            record["processing_status"] = "skipped_verified"
            return record
        except (OSError,ValueError,RuntimeError,KeyError,AttributeError):
            # Replace a bad generated output only after a rebuilt .part verifies.
            pass
    atms = read_atms(paths)
    selected, status, distance, delta = match_profiles(cpr, atms, config["max_distance_km"],
                                                      config["max_abs_time_difference_minutes"], bool(paths))
    good = selected >= 0
    n = len(selected)
    selected_time = np.full(n, np.nan)
    source_indices = np.full(n, -1, dtype=np.int32)
    scans, pixels = np.full(n, -1, dtype=np.int32), np.full(n, -1, dtype=np.int32)
    selected_time[good] = atms["time"][selected[good]]
    for output, name in ((source_indices, "source"), (scans, "scan"), (pixels, "pixel")):
        output[good] = atms[name][selected[good]]
    record = dict(output_filename=str(target), processing_status="completed",
                  source_acm=path.name, source_ac_tc=tc_path.name,
                  source_atms=[source.name for source in paths], platforms=platforms,
                  orbit=json_value(meta["orbitNumber"]), frame=frame, baseline=baseline,
                  start_utc=utc(start), end_utc=utc(end), geographic_bounds=bounds(cpr["latitude"], cpr["longitude"]),
                  total_profiles=n, matched_profiles=int(good.sum()), unmatched_profiles=int((~good).sum()),
                  status_counts={STATUSES[int(k)]: int(v) for k, v in Counter(status).items()},
                  distance_km_max=float(distance[good].max()) if good.any() else None,
                  absolute_time_minutes_max=float(np.abs(delta[good]).max()/60) if good.any() else None,
                  time_subset_counts={str(limit): int((good & (np.abs(delta) <= limit * 60)).sum()) for limit in (15, 30, 60)},
                  processing_digest=process_digest, error=None)
    record["distance_km_summary"]={name: float(function(distance[good])) if good.any() else None
                                  for name,function in (("min",np.min),("median",np.median),("max",np.max))}
    record["absolute_time_minutes_summary"]={name: float(function(np.abs(delta[good]))/60) if good.any() else None
                                             for name,function in (("min",np.min),("median",np.median),("max",np.max))}
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_suffix(".nc.part")
    with netCDF4.Dataset(partial, "w", format="NETCDF4") as out:
        out.schema_version = SCHEMA
        out.software_sha256 = software
        out.library_versions = json.dumps({name: importlib.metadata.version(name) for name in (
            "numpy", "netCDF4", "h5py", "scipy", "pyproj")})
        out.processing_digest = process_digest
        out.processing_configuration = json.dumps(science_config, sort_keys=True)
        out.creation_time_utc = datetime.now(timezone.utc).isoformat()
        out.manifest_record = json.dumps(record)
        out.total_profiles, out.matched_profiles = n, int(good.sum())
        out.scene_definition = "one complete ACM-CAP granule including native margins; all profiles retained; overlapping granules are separate scenes with stable profile keys"
        out.algorithm = "nearest WGS84 center among time/distance-eligible ATMS samples; no quality/snow filtering or averaging"
        out.time_difference_convention = "EarthCARE minus ATMS; seconds"
        out.tie_breaking = "distance, absolute time difference, lexicographic source filename, scan index, pixel index"
        out.conventions_note = "CF-style units and flags where applicable; full CF compliance not certified"
        out.scientific_assumptions = "Time and distance thresholds are provisional; no footprint containment; fixed-height AGL estimates require explicit AC-TC datum definitions and exact coordinate agreement; not surface snowfall"
        out.optional_inputs = "AT brightness temperatures retained; channel-specific geolocation, footprint polygons, channel spectral metadata and ERA5 vertical fields unavailable/not inferred"
        metadata = out.createGroup("metadata")
        metadata.acm_header_json = header_json(path)
        metadata.ac_tc_header_json = header_json(tc_path)
        metadata.classification_audit = json.dumps(classification)
        metadata.atms_sources_json = json.dumps(json_value(provenance),allow_nan=False)
        acm, tc = out.createGroup("ACM_CAP_2B"), out.createGroup("AC__TC__2B")
        copy_science(path, acm, config["compression"])
        copy_science(tc_path, tc, config["compression"], ci)
        flux = acm["ice_mass_flux"]
        if getattr(flux, "units", "") != "kg m-2 s-1":
            raise ValueError("ice mass flux units do not support the requested snowfall conversion")
        snowfall = acm.createVariable("snowfall_rate", "f4", ("profile", "bin"), fill_value=np.nan,
                                     zlib=True, complevel=config["compression"], chunksizes=(min(n,256),len(acm.dimensions["bin"])))
        snowfall.units = "mm h-1"
        snowfall.long_name = "Vertical liquid-equivalent ice mass flux expressed as snowfall rate; not surface snowfall"
        snowfall.conversion = "ice_mass_flux * 3600; original retained; ice_mass_flux_error unchanged in ln-space"
        for first in range(0, n, 256):
            snowfall[first:first+256] = decoded(flux, slice(first, first+256)) * 3600
        match = out.createGroup("MATCH")
        match.createDimension("profile", n)
        add_variable(match, "earthcare_time", cpr["time"], ("profile",), units=TIME_UNITS, calendar="proleptic_gregorian")
        if config.get('analysis_period_utc'):
            lo,hi=[datetime.fromisoformat(value.replace('Z','+00:00')).timestamp()
                   for value in config['analysis_period_utc']]
            membership=np.isfinite(cpr['time'])&(cpr['time']>=lo)&(cpr['time']<hi)
            add_variable(match,'in_analysis_period',membership.astype('i1'),('profile',),
                         flag_values=np.array([0,1],dtype='i1'),flag_meanings='outside inside')
        add_variable(match, "atms_time", selected_time, ("profile",), units=TIME_UNITS, calendar="proleptic_gregorian", time_resolution="scan-level in current ATMS inputs")
        add_variable(match, "signed_time_difference_seconds", delta, ("profile",), units="s", convention="EarthCARE minus ATMS")
        add_variable(match, "absolute_time_difference_seconds", np.abs(delta), ("profile",), units="s")
        add_variable(match, "distance_km", distance, ("profile",), units="km", method="pyproj.Geod WGS84 center distance")
        add_variable(match, "status", status, ("profile",), flag_values=np.array(list(STATUSES),dtype=np.int8), flag_meanings=" ".join(STATUSES.values()))
        add_variable(match, "atms_source_index", source_indices, ("profile",), unmatched_value=-1)
        add_variable(match, "atms_scan_index", scans, ("profile",), unmatched_value=-1)
        add_variable(match, "atms_pixel_index", pixels, ("profile",), unmatched_value=-1)
        for limit in (15, 30, 60):
            add_variable(match, f"within_{limit}_minutes", (good & (np.abs(delta) <= limit*60)).astype("i1"), ("profile",), flag_values=np.array([0,1],dtype=np.int8), flag_meanings="false true")
        keys = [digest(dict(time=float(t), latitude=float(lat), longitude=float(lon)))
                for t, lat, lon in zip(cpr["time"], cpr["latitude"], cpr["longitude"])]
        add_variable(match, "earthcare_profile_key", np.array(keys,dtype=object), ("profile",), definition="SHA256(UTC seconds, native latitude, native longitude); identifies repeated profiles across frame margins")
        matched = out.createGroup("ATMS")
        matched.createDimension("profile", n)
        matched.description = "native ATMS variables attached to individual CPR profiles; repeated assignments intentional; unmatched rows fill-valued"
        context = out.createGroup("ATMS_CONTEXT") if config["store_context"] else None
        if paths:
            copy_atms(paths, atms, selected, matched, context, config)
        else:
            add_variable(matched, "observation_id", np.full(n,"",dtype=object), ("profile",))
            add_variable(matched,"SFR_decoded",np.full(n,np.nan),("profile",),units="mm h-1")
        from earthcare_snowfall.earthcare_classification import add_analysis_group
        add_analysis_group(out,mapping,classification)
        from earthcare_snowfall.earthcare_fixed_height import extract, write_group
        fixed_fields, fixed_audit = extract(out, config.get('fixed_height'))
        write_group(out, fixed_fields, fixed_audit)
        if config.get('era5_dir'):
            from earthcare_snowfall.earthcare_era5 import add_group as add_era5
            add_era5(out, config['era5_dir'], era5_sources)
        out.analysis_classification_complete=1
        out.classification_extension_version='001'
        out.classification_extension_digest=process_digest
        out.classification_extension_software_sha256=software
        out.classification_extension_complete=1
        out.complete = 1
    verify_output(partial, process_digest)
    from earthcare_snowfall.earthcare_classification_io import verify_extension
    verify_extension(partial,process_digest)
    partial.replace(target)
    return record


def write_manifest(path, records):
    previous = {}
    if path.exists():
        previous = {row.get("output_filename", row["scene_input"]): row for row in json.loads(path.read_text())}
    previous.update({row.get("output_filename", row["scene_input"]): row for row in records})
    temporary = path.with_suffix(".json.part")
    temporary.write_text(json.dumps(list(previous.values()), indent=2) + "\n")
    temporary.replace(path)


def run_scene(path, config):
    try:
        record = process_scene(path, config)
        record["scene_input"] = str(path)
        return record
    except Exception as exc:
        return dict(scene_input=str(path), processing_status="failed", error=f"{type(exc).__name__}: {exc}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    parser.add_argument("stage", choices=("index", "run"))
    parser.add_argument("files", nargs="*", type=Path)
    parser.add_argument("--start")
    parser.add_argument("--end")
    parser.add_argument("--input-dir", type=Path)
    for name in ("noaa-dir", "ac-tc-dir", "index", "output-dir", "era5-dir"):
        parser.add_argument(f"--{name}", type=Path)
    parser.add_argument("--max-abs-time-difference-minutes", type=float)
    parser.add_argument("--max-distance-km", type=float)
    parser.add_argument("--context-scans", type=int)
    parser.add_argument("--workers", type=int)
    parser.add_argument("--compression", type=int)
    parser.add_argument("--classification-mapping", type=Path)
    parser.add_argument("--store-context", action=argparse.BooleanOptionalAction, default=None)
    parser.add_argument("--quicklooks", action=argparse.BooleanOptionalAction, default=None)
    args = parser.parse_args()
    if args.quicklooks:
        parser.error('Plotting is separate: use plot_saved_earthcare_scene.py after saving NetCDF files')
    config = dict(DEFAULTS)
    if args.config:
        supplied = json.loads(args.config.read_text())
        if set(supplied) - set(DEFAULTS):
            parser.error("unknown configuration fields")
        config.update(supplied)
    for name in DEFAULTS:
        value = getattr(args, name, None)
        if value is not None:
            config[name] = str(value) if isinstance(value,Path) else value
    if (not 1 <= config["workers"] <= 24 or not 0 <= config["compression"] <= 9
            or config["context_scans"] < 0 or not np.isfinite(config["max_distance_km"])
            or not 0 < config["max_distance_km"] <= 20000
            or not np.isfinite(config["max_abs_time_difference_minutes"])
            or config["max_abs_time_difference_minutes"] < 0):
        parser.error("invalid worker count, compression, context margin or matching thresholds")
    if args.stage == "index":
        if not args.start or not args.end or args.end < args.start:
            parser.error("index needs an inclusive --start/--end UTC date range")
        return index_atms(config, args.start, args.end)
    paths = sorted(set(args.files + (list(args.input_dir.rglob("*.h5")) if args.input_dir else [])))
    if not paths or any(not path.is_file() or path.suffix != ".h5" for path in paths):
        parser.error("supply completed ACM-CAP files or --input-dir")
    identifiers = [path.name for path in paths]
    if len(set(identifiers)) != len(identifiers):
        parser.error("duplicate input granules; select one source copy")
    output = Path(config["output_dir"])
    output.mkdir(parents=True, exist_ok=True)
    records = []
    with (output / ".pipeline.lock").open("a") as lock:
        import fcntl
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error("another pipeline is using this output directory")
        with ProcessPoolExecutor(max_workers=config["workers"]) as pool:
            jobs = {pool.submit(run_scene, path, config): path for path in paths}
            for future in as_completed(jobs):
                record = future.result()
                records.append(record)
                write_manifest(output / "scene_manifest.json", records)
                print(f"[{len(records)}/{len(paths)}] {jobs[future].name}: {record['processing_status']}"
                      + (f"; {record['error']}" if record.get('error') else ""), flush=True)
    return int(any(row["processing_status"] == "failed" for row in records))


if __name__ == "__main__":
    raise SystemExit(main())
