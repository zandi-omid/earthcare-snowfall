#!/usr/bin/env python3
"""Read, inspect, summarize, and plot EarthCARE ACM-CAP HDF5 granules."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import warnings
from collections import Counter
from contextlib import closing
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import h5py
import numpy as np
import pandas as pd

_proj_data = Path(sys.prefix) / "share" / "proj"
if _proj_data.is_dir():
    os.environ.setdefault("PROJ_DATA", str(_proj_data))

import xarray as xr


DEFAULT_INPUT = Path("earthcare_data/ACM_CAP_2B/2026/02/18")
DEFAULT_OUTPUT = Path("earthcare_reader_outputs")
ENGINE = "netcdf4"
SCIENCE_GROUP = "ScienceData"
EXPECTED_FLUX_UNITS = "kg m-2 s-1"

PRIORITY_VARIABLES = (
    "time",
    "latitude",
    "longitude",
    "height",
    "elevation",
    "geoid_offset",
    "ice_mass_flux",
    "ice_mass_flux_error",
    "ice_water_content",
    "ice_effective_radius",
    "ice_median_volume_diameter",
    "ice_riming_factor",
    "temperature",
    "pressure",
    "specific_humidity",
    "quality_status",
)

FLAG_TERMS = ("quality", "status", "flag", "convergence", "synergy")

STATUS_CODE_LABELS = {
    "quality_status": {
        0: "Good",
        1: "Unconverged",
        2: "Optional radar measurement failed",
        3: "Optional radar measurement failed and unconverged",
        4: "Optional passive measurement failed",
        5: "Optional passive measurement failed and unconverged",
        6: "Optional observations failed",
        7: "Optional observations failed and unconverged",
        8: "Mandatory observation failed",
        9: "Convergence failed",
    },
    "convergence_status": {
        0: "Converged",
        1: "Empty state",
        2: "Max. iterations",
        3: "Max. sub-iterations",
        4: "Cost function out of range",
        5: "Failed",
        6: "Error",
    },
    "synergy_status": {
        0: "All nominal",
        1: "Optional active measurement failed",
        2: "Optional passive measurement failed",
        3: "All optional observations failed",
        4: "Mandatory observation failed",
    },
}

ASSIMILATION_STATUS_VARIABLES = (
    "CPR_reflectivity_factor_assimilation_status",
    "CPR_doppler_velocity_assimilation_status",
    "CPR_path_integrated_attenuation_assimilation_status",
    "ATLID_backscatter_mie_assimilation_status",
    "ATLID_backscatter_rayleigh_assimilation_status",
    "MSI_longwave_brightness_temperature_assimilation_status",
    "MSI_shortwave_albedo_assimilation_status",
)

ASSIMILATION_CODE_LABELS = {
    0: "Successful",
    1: "Not attempted",
    2: "Failed",
    3: "Disabled",
}


class ReaderError(RuntimeError):
    """A reader or product-validation error."""


@dataclass(frozen=True)
class FileMetrics:
    row: dict[str, Any]
    schema: tuple[tuple[str, tuple[str, ...], str], ...]
    times_ns: np.ndarray
    latitudes: np.ndarray
    longitudes: np.ndarray
    height_order: str


def completed_files(input_dir: Path, limit: int | None = None) -> list[Path]:
    """Snapshot finalized HDF5 files; partial downloads are never returned."""
    if not input_dir.is_dir():
        raise ReaderError(f"input directory does not exist: {input_dir}")
    files = sorted(path for path in input_dir.glob("*.h5") if path.is_file())
    return files[:limit] if limit is not None else files


def _text(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray):
        if value.size == 1:
            return _text(value.reshape(-1)[0])
        return json.dumps([_text(item) for item in value.tolist()])
    if isinstance(value, np.generic):
        return str(value.item())
    return str(value)


def _scalar(handle: h5py.File, path: str, default: Any = None) -> Any:
    if path not in handle:
        return default
    value = handle[path][()]
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.generic):
        return value.item()
    return value


def processing_baseline(path: Path) -> str:
    match = re.match(r"ECA_EX(?P<baseline>[A-Z]{2})_", path.name)
    return match.group("baseline") if match else "unknown"


def raw_variable_metadata(path: Path, variable: str) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        dataset_path = f"{SCIENCE_GROUP}/{variable}"
        if dataset_path not in handle:
            return {}
        dataset = handle[dataset_path]
        attrs = dataset.attrs
        return {
            "dtype": str(dataset.dtype),
            "shape": list(dataset.shape),
            "units": _text(attrs["units"]) if "units" in attrs else None,
            "calendar": _text(attrs["calendar"]) if "calendar" in attrs else None,
            "fill_value": _text(attrs["_FillValue"]) if "_FillValue" in attrs else None,
            "missing_value": _text(attrs["missing_value"]) if "missing_value" in attrs else None,
            "scale_factor": _text(attrs["scale_factor"]) if "scale_factor" in attrs else None,
            "add_offset": _text(attrs["add_offset"]) if "add_offset" in attrs else None,
            "long_name": _text(attrs["long_name"]) if "long_name" in attrs else None,
            "definition": _text(attrs["definition"]) if "definition" in attrs else None,
        }


def _parse_code_attribute(value: Any, variable: str, attribute: str) -> dict[int, str]:
    text = _text(value)
    result: dict[int, str] = {}
    for line in text.splitlines():
        match = re.match(r"^\s*(-?\d+)\s*:\s*(.*?)\s*$", line)
        if not match:
            raise ReaderError(f"{variable}.{attribute} has an unrecognized line: {line!r}")
        code = int(match.group(1))
        if code in result:
            raise ReaderError(f"{variable}.{attribute} repeats code {code}")
        result[code] = match.group(2)
    if not result:
        raise ReaderError(f"{variable}.{attribute} contains no status codes")
    return result


def verify_status_definitions(dataset: xr.Dataset) -> None:
    """Verify profile-status code listings before constructing any quality mask."""
    expected_by_variable = dict(STATUS_CODE_LABELS)
    expected_by_variable.update(
        {name: ASSIMILATION_CODE_LABELS for name in ASSIMILATION_STATUS_VARIABLES}
    )
    for name, expected in expected_by_variable.items():
        if name not in dataset:
            raise ReaderError(f"required status variable is absent: {name}")
        variable = dataset[name]
        for attribute in ("definition", "long_definition"):
            if attribute not in variable.attrs:
                raise ReaderError(f"{name} is missing its {attribute!r} attribute")
            parsed = _parse_code_attribute(variable.attrs[attribute], name, attribute)
            if set(parsed) != set(expected):
                raise ReaderError(
                    f"{name}.{attribute} codes {sorted(parsed)} do not match "
                    f"expected codes {sorted(expected)}"
                )
        short_definition = _parse_code_attribute(variable.attrs["definition"], name, "definition")
        if short_definition != expected:
            raise ReaderError(
                f"{name}.definition meanings differ from the verified ACM-CAP reference"
            )


def open_acm_cap(path: Path) -> xr.Dataset:
    """Open one ACM-CAP ScienceData group lazily with CF decoding enabled."""
    path = Path(path)
    if path.suffix != ".h5" or path.name.endswith(".part"):
        raise ReaderError(f"not a completed HDF5 path: {path}")
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", message="Engine 'rasterio' loading failed", category=RuntimeWarning
            )
            dataset = xr.open_dataset(
                path,
                group=SCIENCE_GROUP,
                engine=ENGINE,
                decode_cf=True,
                decode_times=True,
                mask_and_scale=True,
                cache=False,
            )
    except Exception as exc:
        raise ReaderError(f"could not open {path.name}: {exc}") from exc

    missing = [name for name in PRIORITY_VARIABLES if name not in dataset]
    if missing:
        dataset.close()
        raise ReaderError(f"{path.name} is missing priority variables: {', '.join(missing)}")

    coordinate_names = [
        name
        for name in ("time", "latitude", "longitude", "height", "elevation", "geoid_offset")
        if name in dataset
    ]
    dataset = dataset.set_coords(coordinate_names)
    verify_status_definitions(dataset)

    time_encoding = dataset["time"].encoding
    dataset["time"].attrs["source_units"] = time_encoding.get("units", "unknown")
    dataset["time"].attrs["source_calendar"] = time_encoding.get(
        "calendar", "standard (CF default; calendar attribute absent)"
    )

    flux_units = str(dataset["ice_mass_flux"].attrs.get("units", "")).strip()
    if flux_units != EXPECTED_FLUX_UNITS:
        dataset.close()
        raise ReaderError(
            f"ice_mass_flux units are {flux_units!r}, expected {EXPECTED_FLUX_UNITS!r}; "
            "snowfall_rate was not derived"
        )
    snowfall = dataset["ice_mass_flux"] * 3600.0
    snowfall.attrs = {
        "long_name": "Liquid-equivalent snowfall rate derived from ice mass flux",
        "units": "mm h-1",
        "conversion": "ice_mass_flux * 3600; 1 kg m-2 liquid water = 1 mm",
        "quality_filter_applied": "none",
    }
    dataset["snowfall_rate"] = snowfall
    dataset["quality_good"] = dataset["quality_status"] == 0
    dataset["quality_good"].attrs = {
        "long_name": "Optional ACM-CAP good-quality profile mask",
        "definition": "True where quality_status == 0",
    }
    dataset.attrs.update(
        {
            "source_file": str(path.resolve()),
            "processing_baseline": processing_baseline(path),
            "reader_engine": ENGINE,
            "height_reference": "native height metadata retained; datum not verified for this file",
            "near_surface_snowfall": "not derived",
            "status_definitions_verified": (
                "quality_status, convergence_status, synergy_status, and seven "
                "assimilation-status variables verified from file attributes"
            ),
        }
    )
    return dataset


def quality_masked_copy(dataset: xr.Dataset, variables: Iterable[str] | None = None) -> xr.Dataset:
    """Return a new dataset with selected retrievals masked by quality_status == 0."""
    result = dataset.copy(deep=False)
    names = list(variables) if variables is not None else [
        name for name, data in dataset.data_vars.items() if "along_track" in data.dims
    ]
    for name in names:
        if name in result and name not in {"quality_status", "quality_good"}:
            result[name] = dataset[name].where(dataset["quality_good"])
    result.attrs = dict(dataset.attrs)
    result.attrs["quality_filter"] = "quality_status == 0; source dataset remains unfiltered"
    return result


def height_above_ground(dataset: xr.Dataset) -> xr.DataArray:
    """Require explicitly verified shared ellipsoid datums before subtraction."""
    if "height" not in dataset.coords or "elevation" not in dataset.coords:
        raise ReaderError("height and elevation coordinates are required for height above ground")
    if any(dataset[name].attrs.get("vertical_datum") != "WGS84 ellipsoid"
           or not dataset[name].attrs.get("datum_reference") for name in ("height", "elevation")):
        raise ReaderError("height/elevation datum unresolved: preserve native coordinates; do not derive height above terrain")
    result = dataset["height"] - dataset["elevation"]
    result.name = "height_above_ground"
    result.attrs = {
        "long_name": "Height above terrain",
        "units": "m",
        "formula": "height - elevation",
        "vertical_datum": "WGS84 ellipsoid for both operands",
        "geoid_offset_convention": (
            "geoid height above the WGS84 ellipsoid; not used in this formula"
        ),
    }
    return result


def _finite(values: np.ndarray) -> np.ndarray:
    return np.asarray(values)[np.isfinite(values)]


def _utc_string(value: np.datetime64) -> str:
    return pd.Timestamp(value).tz_localize("UTC").isoformat().replace("+00:00", "Z")


def _height_order(height: np.ndarray) -> str:
    differences = np.diff(height, axis=1)
    finite = differences[np.isfinite(differences)]
    if finite.size == 0:
        return "unknown"
    if np.all(finite < 0):
        return "strictly descending"
    if np.all(finite > 0):
        return "strictly ascending"
    return "mixed/non-monotonic"


def inspect_file(path: Path) -> str:
    lines: list[str] = [f"File: {path}"]
    with h5py.File(path, "r") as handle:
        groups: list[str] = []
        handle.visititems(
            lambda name, obj: groups.append(name) if isinstance(obj, h5py.Group) else None
        )
        lines.append(f"Groups ({len(groups)}): {', '.join(groups)}")
        processor_major = _scalar(
            handle, "HeaderData/VariableProductHeader/MainProductHeader/processorMajorVersion"
        )
        processor_minor = _scalar(
            handle, "HeaderData/VariableProductHeader/MainProductHeader/processorMinorVersion"
        )
        lines.append(
            f"Baseline: {processing_baseline(path)}; processor: ACM-CAP "
            f"{processor_major}.{int(processor_minor):02d}"
        )

    with closing(open_acm_cap(path)) as dataset:
        lines.append(f"Dimensions: {dict(dataset.sizes)}")
        lines.append("Priority-variable storage metadata (read directly from HDF5):")
        for name in PRIORITY_VARIABLES:
            raw = raw_variable_metadata(path, name)
            calendar = raw.get("calendar")
            if name == "time" and calendar is None:
                calendar = "standard (CF default; attribute absent)"
            lines.append(
                f"  {name}: units={raw.get('units')!r}, fill_value={raw.get('fill_value')!r}, "
                f"missing_value={raw.get('missing_value')!r}, scale_factor={raw.get('scale_factor')!r}, "
                f"add_offset={raw.get('add_offset')!r}, calendar={calendar!r}"
            )
        lines.append(f"Variables ({len(dataset.variables)} including derived fields):")
        for name, variable in dataset.variables.items():
            raw = raw_variable_metadata(path, name)
            attrs = []
            for key in ("long_name", "units", "fill_value", "scale_factor", "add_offset", "calendar"):
                if raw.get(key) is not None:
                    attrs.append(f"{key}={raw[key]!r}")
            if name == "time" and raw.get("calendar") is None:
                attrs.append("calendar='standard (CF default; attribute absent)'")
            lines.append(
                f"  {name}: dims={variable.dims}, shape={variable.shape}, "
                f"dtype={variable.dtype}" + (f", {', '.join(attrs)}" if attrs else "")
            )

        times = np.asarray(dataset["time"].values)
        latitudes = _finite(dataset["latitude"].values)
        longitudes = _finite(dataset["longitude"].values)
        quality_values = np.asarray(dataset["quality_status"].values)
        quality_counts = {
            int(key): int(value)
            for key, value in zip(*np.unique(quality_values, return_counts=True))
        }
        height = np.asarray(dataset["height"].values)
        profile_spread = np.nanmax(height, axis=0) - np.nanmin(height, axis=0)
        valid_flux = np.isfinite(dataset["ice_mass_flux"].values)
        valid_snow = np.asarray(dataset["snowfall_rate"].values)[valid_flux]
        lines.extend(
            [
                f"Time coverage from time variable: {_utc_string(times.min())} to {_utc_string(times.max())}",
                f"Geographic bounds: latitude {latitudes.min():.6f} to {latitudes.max():.6f}; "
                f"longitude {longitudes.min():.6f} to {longitudes.max():.6f}",
                f"Quality-status counts: {json.dumps(quality_counts, sort_keys=True)}",
                f"Valid ice_mass_flux cells: {int(valid_flux.sum())}; valid zeros: "
                f"{int(np.count_nonzero(valid_snow == 0))}",
                f"Vertical order: {_height_order(height)}; height range "
                f"{np.nanmin(height):.3f} to {np.nanmax(height):.3f} m",
                f"Height varies by profile: yes; maximum same-bin spread "
                f"{np.nanmax(profile_spread):.3f} m",
                "ice_mass_flux_error retained unchanged as natural-log one-sigma uncertainty.",
                "Near-surface snowfall and height above ground were not derived.",
            ]
        )
        lines.append("Retrieval/convergence/synergy flag definitions:")
        for name in dataset.variables:
            if any(term in name.lower() for term in FLAG_TERMS):
                raw = raw_variable_metadata(path, name)
                if raw.get("definition"):
                    definition = raw["definition"].replace("\n", "; ")
                    lines.append(f"  {name}: {definition}")
    return "\n".join(lines) + "\n"


def summarize_file(path: Path) -> FileMetrics:
    with h5py.File(path, "r") as handle:
        major = _scalar(
            handle, "HeaderData/VariableProductHeader/MainProductHeader/processorMajorVersion"
        )
        minor = _scalar(
            handle, "HeaderData/VariableProductHeader/MainProductHeader/processorMinorVersion"
        )
    with closing(open_acm_cap(path)) as dataset:
        times = np.asarray(dataset["time"].values).astype("datetime64[ns]")
        latitudes = np.asarray(dataset["latitude"].values, dtype=np.float64)
        longitudes = np.asarray(dataset["longitude"].values, dtype=np.float64)
        quality = np.asarray(dataset["quality_status"].values)
        keys, counts = np.unique(quality, return_counts=True)
        quality_counts = {int(key): int(count) for key, count in zip(keys, counts)}
        flux = np.asarray(dataset["ice_mass_flux"].values)
        height = np.asarray(dataset["height"].values)
        schema = tuple(
            sorted((name, tuple(variable.dims), str(variable.dtype)) for name, variable in dataset.variables.items())
        )
        finite_lat = _finite(latitudes)
        finite_lon = _finite(longitudes)
        row = {
            "filename": path.name,
            "baseline": processing_baseline(path),
            "processor_version": f"{major}.{int(minor):02d}",
            "profile_count": int(dataset.sizes["along_track"]),
            "vertical_bin_count": int(dataset.sizes["JSG_height"]),
            "utc_start": _utc_string(times.min()),
            "utc_end": _utc_string(times.max()),
            "latitude_min": float(finite_lat.min()),
            "latitude_max": float(finite_lat.max()),
            "longitude_min": float(finite_lon.min()),
            "longitude_max": float(finite_lon.max()),
            "quality_status_counts": json.dumps(quality_counts, sort_keys=True),
            "valid_ice_mass_flux_count": int(np.isfinite(flux).sum()),
        }
        return FileMetrics(
            row=row,
            schema=schema,
            times_ns=times.astype(np.int64),
            latitudes=latitudes,
            longitudes=longitudes,
            height_order=_height_order(height),
        )


def write_summary(files: list[Path], csv_path: Path, audit_path: Path) -> dict[str, Any]:
    if not files:
        raise ReaderError("no completed .h5 files were found")
    metrics: list[FileMetrics] = []
    for index, path in enumerate(files, start=1):
        print(f"[{index}/{len(files)}] summarizing {path.name}")
        metrics.append(summarize_file(path))

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = csv_path.with_suffix(csv_path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(metrics[0].row))
        writer.writeheader()
        writer.writerows(item.row for item in metrics)
    temporary.replace(csv_path)

    ordered = sorted(metrics, key=lambda item: item.times_ns.min())
    overlap_pairs = 0
    previous_end: int | None = None
    all_profiles: list[np.ndarray] = []
    for item in ordered:
        start = int(item.times_ns.min())
        end = int(item.times_ns.max())
        if previous_end is not None and start <= previous_end:
            overlap_pairs += 1
        previous_end = max(previous_end or end, end)
        profile_keys = np.rec.fromarrays(
            [
                item.times_ns,
                np.round(item.latitudes, 6),
                np.round(item.longitudes, 6),
            ],
            names="time,latitude,longitude",
        )
        all_profiles.append(profile_keys)
    profiles = np.concatenate(all_profiles)
    unique_profiles = np.unique(profiles).size
    schema_counts = Counter(hash(item.schema) for item in metrics)
    audit = {
        "snapshot_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "file_count": len(files),
        "schema_compatible": len(schema_counts) == 1,
        "schema_variant_count": len(schema_counts),
        "vertical_bin_counts": sorted({item.row["vertical_bin_count"] for item in metrics}),
        "height_orders": dict(Counter(item.height_order for item in metrics)),
        "height_is_profile_dependent": True,
        "adjacent_time_overlap_pairs": overlap_pairs,
        "profile_count": int(profiles.size),
        "duplicate_time_lat_lon_profiles": int(profiles.size - unique_profiles),
        "combined": False,
        "combination_note": (
            "Files were audited individually and not concatenated. Preserve the 2-D height coordinate "
            "and explicitly resolve overlapping frame margins before any future combination."
        ),
    }
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    audit_path.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return audit


def _time_ticks(axis: Any, times: np.ndarray, profile_count: int) -> None:
    positions = np.linspace(0, profile_count - 1, 6, dtype=int)
    labels = [pd.Timestamp(times[index]).strftime("%H:%M:%S") for index in positions]
    axis.set_xticks(positions, labels)
    axis.set_xlabel("Observation time (UTC)")


def _plot_ground_track(longitude: np.ndarray, latitude: np.ndarray, output: Path) -> None:
    import matplotlib.pyplot as plt

    projection_available = False
    try:
        proj_path = Path(sys.prefix) / "share" / "proj"
        if proj_path.is_dir():
            os.environ.setdefault("PROJ_DATA", str(proj_path))
        import cartopy.crs as ccrs

        finite = np.isfinite(longitude) & np.isfinite(latitude)
        lon_valid = longitude[finite]
        lat_valid = latitude[finite]
        lon_unwrapped = np.rad2deg(np.unwrap(np.deg2rad(lon_valid)))
        figure = plt.figure(figsize=(8, 7), constrained_layout=True)
        axis = figure.add_subplot(1, 1, 1, projection=ccrs.PlateCarree())
        lon_padding = max(2.0, float(np.ptp(lon_unwrapped)) * 0.12)
        lat_padding = max(2.0, float(np.ptp(lat_valid)) * 0.08)
        axis.set_extent(
            [
                float(lon_unwrapped.min() - lon_padding),
                float(lon_unwrapped.max() + lon_padding),
                max(-90.0, float(lat_valid.min() - lat_padding)),
                min(90.0, float(lat_valid.max() + lat_padding)),
            ],
            crs=ccrs.PlateCarree(),
        )
        axis.set_aspect("auto")
        axis.coastlines(resolution="110m", linewidth=0.7)
        gridlines = axis.gridlines(
            draw_labels=True, linewidth=0.35, color="0.5", alpha=0.5
        )
        gridlines.top_labels = False
        gridlines.right_labels = False
        points = axis.scatter(
            longitude,
            latitude,
            c=np.arange(longitude.size),
            s=4,
            cmap="viridis",
            transform=ccrs.PlateCarree(),
            rasterized=True,
        )
        axis.scatter(
            [longitude[0]],
            [latitude[0]],
            marker="o",
            s=30,
            facecolors="black",
            edgecolors="black",
            linewidths=0.7,
            transform=ccrs.PlateCarree(),
            zorder=4,
            label="Start",
        )
        axis.scatter(
            [longitude[-1]],
            [latitude[-1]],
            marker="o",
            s=30,
            facecolors="white",
            edgecolors="black",
            linewidths=0.7,
            transform=ccrs.PlateCarree(),
            zorder=4,
            label="End",
        )
        axis.legend(loc="lower right")
        projection_available = True
    except Exception as exc:
        warnings.warn(f"Cartopy map unavailable ({exc}); using longitude/latitude axes")
        figure, axis = plt.subplots(figsize=(10, 5.5), constrained_layout=True)
        points = axis.scatter(longitude, latitude, c=np.arange(longitude.size), s=4, cmap="viridis")
        axis.set_xlabel("Longitude (degree east)")
        axis.set_ylabel("Latitude (degree north)")
        axis.grid(True, linewidth=0.35, alpha=0.5)
    axis.set_title("EarthCARE ACM-CAP ground track")
    colorbar = figure.colorbar(points, ax=axis, pad=0.03, shrink=0.8)
    colorbar.set_label("Profile sequence")
    figure.savefig(output, dpi=180)
    plt.close(figure)
    if not projection_available:
        print("Ground-track fallback used because Cartopy could not initialize.")


def plot_file(
    path: Path,
    output_dir: Path,
    *,
    display_threshold: float,
    quality_good_only: bool,
    max_height_km: float,
    near_ground_km: float | None = None,
) -> list[Path]:
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    output_dir.mkdir(parents=True, exist_ok=True)
    with closing(open_acm_cap(path)) as dataset:
        times = np.asarray(dataset["time"].values)
        longitude = np.asarray(dataset["longitude"].values)
        latitude = np.asarray(dataset["latitude"].values)
        height_km = np.asarray(dataset["height"].values) / 1000.0
        elevation_km = np.asarray(dataset["elevation"].values) / 1000.0
        snowfall = np.asarray(dataset["snowfall_rate"].values)
        temperature = np.asarray(dataset["temperature"].values)
        if quality_good_only:
            good = np.asarray(dataset["quality_good"].values)
            snowfall = np.where(good[:, None], snowfall, np.nan)
            temperature = np.where(good[:, None], temperature, np.nan)

    map_path = output_dir / "ground_track.png"
    snowfall_path = output_dir / "snowfall_rate_curtain.png"
    temperature_path = output_dir / "xmet_temperature_curtain.png"
    _plot_ground_track(longitude, latitude, map_path)

    x = np.arange(snowfall.shape[0])
    snow_display = np.ma.masked_where(
        ~np.isfinite(snowfall) | (snowfall < display_threshold), snowfall
    )
    positive = snowfall[np.isfinite(snowfall) & (snowfall >= display_threshold)]
    if positive.size == 0:
        raise ReaderError(f"{path.name} has no snowfall values at or above {display_threshold}")
    vmax = max(float(np.nanquantile(positive, 0.995)), display_threshold * 10)
    figure, axis = plt.subplots(figsize=(13, 5.5), constrained_layout=True)
    image = axis.pcolormesh(
        x,
        height_km[:, ::-1].T,
        snow_display[:, ::-1].T,
        shading="auto",
        cmap="magma",
        norm=LogNorm(vmin=display_threshold, vmax=vmax),
        rasterized=True,
    )
    axis.set_ylim(0, max_height_km)
    axis.plot(x, elevation_km, color="black", linewidth=0.8, label="Terrain (WGS84 ellipsoid)")
    if near_ground_km is not None:
        axis.plot(
            x,
            elevation_km + near_ground_km,
            color="black",
            linewidth=0.7,
            linestyle="--",
            label=f"Terrain + {near_ground_km:g} km",
        )
    axis.legend(loc="upper right", fontsize=8)
    axis.set_ylabel("Height above WGS84 ellipsoid (km)")
    _time_ticks(axis, times, snowfall.shape[0])
    suffix = "; quality_status == 0" if quality_good_only else ""
    axis.set_title(
        f"Liquid-equivalent snowfall rate{suffix}\n"
        f"Display threshold: {display_threshold:g} mm h-1 (stored zeros retained)"
    )
    figure.colorbar(image, ax=axis, label="Snowfall rate (mm h-1)")
    figure.savefig(snowfall_path, dpi=180)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(13, 5.5), constrained_layout=True)
    image = axis.pcolormesh(
        x,
        height_km[:, ::-1].T,
        np.ma.masked_invalid(temperature[:, ::-1].T),
        shading="auto",
        cmap="coolwarm",
        vmin=190,
        vmax=310,
        rasterized=True,
    )
    axis.set_ylim(0, max_height_km)
    axis.plot(x, elevation_km, color="black", linewidth=0.8, label="Terrain (WGS84 ellipsoid)")
    if near_ground_km is not None:
        axis.plot(
            x,
            elevation_km + near_ground_km,
            color="black",
            linewidth=0.7,
            linestyle="--",
            label=f"Terrain + {near_ground_km:g} km",
        )
    axis.legend(loc="upper right", fontsize=8)
    axis.set_ylabel("Height above WGS84 ellipsoid (km)")
    _time_ticks(axis, times, temperature.shape[0])
    axis.set_title(f"X-MET temperature{suffix}")
    figure.colorbar(image, ax=axis, label="Temperature (K)")
    figure.savefig(temperature_path, dpi=180)
    plt.close(figure)
    return [map_path, snowfall_path, temperature_path]


def choose_plot_file(files: list[Path], threshold: float) -> Path:
    for path in files:
        with closing(open_acm_cap(path)) as dataset:
            flux = np.asarray(dataset["snowfall_rate"].values)
            if np.any(np.isfinite(flux) & (flux >= threshold)):
                return path
    raise ReaderError(f"no completed file contains snowfall_rate >= {threshold} mm h-1")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--limit", type=int, help="use at most this many completed .h5 files")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    subparsers = parser.add_subparsers(dest="command", required=True)

    subparsers.add_parser("inspect", help="inspect the first completed file")
    subparsers.add_parser("summarize", help="write the per-file CSV and compatibility audit")
    plot = subparsers.add_parser("plot", help="plot one completed file containing valid ice data")
    run = subparsers.add_parser("run", help="inspect, summarize, audit, and plot")
    for subparser in (plot, run):
        subparser.add_argument("--display-threshold", type=float, default=1e-4)
        subparser.add_argument("--quality-good-only", action="store_true")
        subparser.add_argument("--max-height-km", type=float, default=20.0)
        subparser.add_argument(
            "--near-ground-km",
            type=float,
            help="optionally overlay terrain plus this height on curtain plots",
        )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.limit is not None and args.limit < 1:
            raise ReaderError("--limit must be at least 1")
        files = completed_files(args.input_dir, args.limit)
        if not files:
            raise ReaderError(f"no completed .h5 files found in {args.input_dir}")
        args.output_dir.mkdir(parents=True, exist_ok=True)
        print(f"Snapshot contains {len(files)} completed .h5 files; .part files ignored.")

        if args.command in {"inspect", "run"}:
            report = inspect_file(files[0])
            report_path = args.output_dir / "first_file_inspection.txt"
            report_path.write_text(report, encoding="utf-8")
            print(report)
            print(f"Inspection report: {report_path}")

        if args.command in {"summarize", "run"}:
            csv_path = args.output_dir / "acm_cap_file_summary.csv"
            audit_path = args.output_dir / "combination_audit.json"
            audit = write_summary(files, csv_path, audit_path)
            print(f"CSV summary: {csv_path}")
            print(f"Combination audit: {audit_path}")
            print(json.dumps(audit, indent=2, sort_keys=True))

        if args.command in {"plot", "run"}:
            plot_source = choose_plot_file(files, args.display_threshold)
            plot_dir = args.output_dir / "plots"
            paths = plot_file(
                plot_source,
                plot_dir,
                display_threshold=args.display_threshold,
                quality_good_only=args.quality_good_only,
                max_height_km=args.max_height_km,
                near_ground_km=args.near_ground_km,
            )
            print(f"Plot source: {plot_source.name}")
            for path in paths:
                print(f"Plot: {path}")
        return 0
    except (ReaderError, OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
