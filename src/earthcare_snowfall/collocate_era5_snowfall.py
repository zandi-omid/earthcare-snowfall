#!/usr/bin/env python3
"""Sample hourly ERA5 snowfall along saved, matched EarthCARE profiles."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import netCDF4
import numpy as np
import pandas as pd
from pyproj import Geod
from scipy.spatial import cKDTree

from earthcare_snowfall.collocation_plot_style import add_font_argument, apply_plot_fonts


FIELDS = {"sf": 144, "csf": 239, "lsf": 240}
REFERENCE = "https://confluence.ecmwf.int/pages/viewpage.action?pageId=85415489"
GEOD = Geod(ellps="WGS84")
KEYS = ["noaa_file", "noaa_scanline", "noaa_fov"]


def unit_vectors(lat, lon):
    lat, lon = np.deg2rad(lat), np.deg2rad(lon)
    return np.column_stack((np.cos(lat) * np.cos(lon),
                            np.cos(lat) * np.sin(lon), np.sin(lat)))


def interval_ends(times):
    # Right-closed hours: an observation exactly at 10:00 uses (09:00, 10:00].
    return pd.to_datetime(times).dt.ceil("h")


def read_hour(dataset, name, index):
    variable = dataset[name]
    if variable.dimensions != ("valid_time", "latitude", "longitude"):
        raise ValueError(f"unexpected dimensions for ERA5 {name}")
    if (getattr(variable, "units", "") != "m of water equivalent"
            or getattr(variable, "GRIB_stepType", "") != "accum"
            or getattr(variable, "GRIB_stepUnits", None) != 1
            or getattr(variable, "GRIB_paramId", None) != FIELDS[name]):
        raise ValueError(f"unverified units/accumulation metadata for ERA5 {name}")
    values = np.ma.asarray(variable[index, :, :], dtype=float).filled(np.nan)
    missing = getattr(variable, "GRIB_missingValue", None)
    if missing is not None:
        values[values == missing] = np.nan
    return values


def sample_profiles(table, era5_dir, matched_only=True):
    if table.earthcare_profile.duplicated().any():
        raise ValueError("duplicate EarthCARE profiles in input table")
    if table.earthcare_file.nunique() != 1:
        raise ValueError("input table must represent exactly one EarthCARE frame")
    result = (table.loc[table.matched.astype(str).str.lower().eq("true")].copy()
              if matched_only else table.copy())
    if result.empty:
        raise ValueError("no NOAA-matched profiles to sample")
    result["earthcare_time"] = pd.to_datetime(result.earthcare_time)
    if result.earthcare_time.isna().any() or not np.isfinite(
        result[["earthcare_latitude", "earthcare_longitude"]].to_numpy()
    ).all() or (result.earthcare_latitude.abs() > 90).any():
        raise ValueError("invalid EarthCARE time or geolocation")
    result["era5_interval_end_utc"] = interval_ends(result.earthcare_time)
    result["era5_interval_start_utc"] = result.era5_interval_end_utc - pd.Timedelta(hours=1)
    result["era5_interval_duration_hours"] = 1.0
    midpoint = result.era5_interval_start_utc + pd.Timedelta(minutes=30)
    result["era5_midpoint_minus_earthcare_minutes"] = (
        midpoint - result.earthcare_time).dt.total_seconds() / 60
    result["era5_end_minus_earthcare_minutes"] = (
        result.era5_interval_end_utc - result.earthcare_time).dt.total_seconds() / 60
    for day, group in result.groupby(result.era5_interval_end_utc.dt.strftime("%Y/%m/%d")):
        directory = era5_dir / day
        paths = sorted(directory.glob("era5_combined_*.nc"))
        if len(paths) != 1:
            raise ValueError(f"expected one combined ERA5 file in {directory}, found {len(paths)}")
        with netCDF4.Dataset(paths[0]) as dataset:
            time = dataset["valid_time"]
            dates = netCDF4.num2date(time[:], time.units, calendar=getattr(time, "calendar", "standard"),
                                    only_use_cftime_datetimes=False)
            times = pd.DatetimeIndex([pd.Timestamp(value.isoformat()) for value in dates])
            if times.has_duplicates or not times.is_monotonic_increasing or (
                len(times) > 1 and not np.all(np.diff(times.values) == np.timedelta64(1, "h"))
            ):
                raise ValueError("ERA5 validity times must be unique, consecutive hourly values")
            lat, lon = dataset["latitude"][:], dataset["longitude"][:]
            if (dataset["latitude"].units != "degrees_north"
                    or dataset["longitude"].units != "degrees_east"
                    or np.ma.getmaskarray(lat).any() or np.ma.getmaskarray(lon).any()
                    or not np.isfinite(lat).all() or not np.isfinite(lon).all()):
                raise ValueError("invalid ERA5 geographic coordinates")
            grid_lon, grid_lat = np.meshgrid(lon, lat)
            tree = cKDTree(unit_vectors(grid_lat.ravel(), grid_lon.ravel()))
            _, nearest = tree.query(unit_vectors(group.earthcare_latitude, group.earthcare_longitude))
            iy, ix = np.unravel_index(nearest, grid_lat.shape)
            selected_lat, selected_lon = np.asarray(lat)[iy], (np.asarray(lon)[ix] + 180) % 360 - 180
            _, _, distances = GEOD.inv(group.earthcare_longitude.to_numpy(),
                                        group.earthcare_latitude.to_numpy(), selected_lon, selected_lat)
            result.loc[group.index, "era5_latitude"] = selected_lat
            result.loc[group.index, "era5_longitude"] = selected_lon
            result.loc[group.index, "era5_distance_km"] = distances / 1000
            result.loc[group.index, "era5_latitude_index"] = iy
            result.loc[group.index, "era5_longitude_index"] = ix
            result.loc[group.index, "era5_file"] = str(paths[0])
            for endpoint, hour_group in group.groupby("era5_interval_end_utc"):
                index = times.get_indexer([endpoint])[0]
                if index < 0:
                    raise ValueError(f"missing ERA5 hour ending {endpoint}")
                result.loc[hour_group.index, "era5_time_index"] = index
                if "bounds" in time.ncattrs():
                    bounds = dataset[time.bounds][index]
                    decoded = netCDF4.num2date(bounds, time.units,
                                               calendar=getattr(time, "calendar", "standard"),
                                               only_use_cftime_datetimes=False)
                    actual = [pd.Timestamp(value.isoformat()) for value in decoded]
                    if actual != [endpoint - pd.Timedelta(hours=1), endpoint]:
                        raise ValueError("ERA5 time bounds disagree with the documented hourly interval")
                positions = group.index.get_indexer(hour_group.index)
                for name in FIELDS:
                    values = read_hour(dataset, name, index)[iy[positions], ix[positions]]
                    result.loc[hour_group.index, f"era5_{name}_accumulation_m"] = values
                    result.loc[hour_group.index, f"era5_{name}_negative"] = values < 0
                    result.loc[hour_group.index, f"era5_{name}_mm_hr"] = np.where(values >= 0, values * 1000, np.nan)
                    version_name = getattr(dataset[name], "source_expver", "expver")
                    if version_name in dataset.variables:
                        version = dataset[version_name]
                        if version.dimensions not in ((), ("valid_time",)):
                            raise ValueError(f"unexpected version indicator dimensions: {version_name}")
                        result.loc[hour_group.index, f"era5_{name}_expver"] = str(
                            version[index] if version.ndim else np.asarray(version[...]).item())
    result["era5_csf_plus_lsf_mm_hr"] = result.era5_csf_mm_hr + result.era5_lsf_mm_hr
    result["era5_sf_minus_components_mm_hr"] = result.era5_sf_mm_hr - result.era5_csf_plus_lsf_mm_hr
    return result.sort_values("earthcare_time", kind="stable")


def fov_means(profiles):
    columns = [f"era5_{name}_mm_hr" for name in FIELDS] + [
        "era5_csf_plus_lsf_mm_hr", "era5_sf_minus_components_mm_hr"]
    groups = profiles.groupby(KEYS, sort=False)
    means = groups[columns].mean()
    means["earthcare_mean_latitude"] = groups.earthcare_latitude.mean()
    means["matched_profile_count"] = groups.size()
    for name in FIELDS:
        count = groups[f"era5_{name}_mm_hr"].count()
        means[f"era5_{name}_valid_profile_count"] = count
        means[f"era5_{name}_valid_fraction"] = count / groups.size()
    return means.reset_index().sort_values("earthcare_mean_latitude", kind="stable")


def run(args):
    table = pd.read_csv(args.profiles)
    profiles = sample_profiles(table, args.era5_dir)
    frame = Path(profiles.earthcare_file.iloc[0]).stem.rsplit("_", 1)[-1]
    grouped = fov_means(profiles)
    if args.surface_fovs:
        surface = pd.read_csv(args.surface_fovs)
        comparison = grouped.merge(surface.drop(columns=["earthcare_mean_latitude", "matched_profile_count"]),
                                   on=KEYS, how="left", validate="one_to_one", indicator=True)
        if (comparison["_merge"] != "both").any():
            raise ValueError("surface comparison does not cover all matched NOAA FOVs")
        grouped = comparison.drop(columns="_merge")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    profile_path = args.output_dir / f"{frame}_era5_profiles.csv"
    fov_path = args.output_dir / f"{frame}_era5_fov_means.csv"
    profiles.to_csv(profile_path, index=False)
    grouped.to_csv(fov_path, index=False)
    difference = profiles.era5_sf_minus_components_mm_hr.dropna()
    summary = {
        "frame": frame, "matched_profiles": len(profiles), "noaa_fovs": len(grouped),
        "spatial_method": "nearest great-circle ERA5 grid center; WGS84 offset recorded; no interpolation",
        "temporal_method": "hour containing observation: (interval start, interval end]",
        "conversion": "m water equivalent * 1000 / 1 hour = mm/hr; not instantaneous snowfall",
        "timing_reference": REFERENCE,
        "max_distance_km": float(profiles.era5_distance_km.max()),
        "valid_counts": {name: int(profiles[f"era5_{name}_mm_hr"].notna().sum()) for name in FIELDS},
        "negative_counts": {name: int(profiles[f"era5_{name}_negative"].sum()) for name in FIELDS},
        "sf_vs_components_valid_count": len(difference),
        "sf_minus_components_max_abs_mm_hr": float(difference.abs().max()) if len(difference) else None,
        "sf_vs_components_close_count": int(np.isclose(
            profiles.era5_sf_mm_hr, profiles.era5_csf_plus_lsf_mm_hr, rtol=1e-4, atol=1e-6).sum()),
        "aggregation": "ERA5 mean over all NOAA-matched EarthCARE profiles per assigned FOV; valid zeros retained; independent of CPR quality mask",
    }
    summary_path = args.output_dir / f"{frame}_era5_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    figure, axis = plt.subplots(figsize=(11, 5), constrained_layout=True)
    lines = [("era5_sf_mm_hr", "ERA5 total", "#228b22", "-"),
             ("era5_csf_mm_hr", "ERA5 convective", "#c77700", "--"),
             ("era5_lsf_mm_hr", "ERA5 large-scale", "#8055a5", ":")]
    if args.surface_fovs:
        lines = [("acm_cap_mean_near_surface_sfr_mm_hr", "CPR", "#176bb0", "-"),
                 ("noaa_sfr_good_mm_hr", "SFR", "#d62728", "-")] + lines
    for column, label, color, style in lines:
        values = grouped[column].to_numpy()
        markers = {"marker": ".", "markersize": 4} if label in ("CPR", "SFR") else {}
        axis.plot(grouped.earthcare_mean_latitude,
                  np.where(values >= args.display_min_sfr, values, np.nan),
                  label=label, color=color, linestyle=style, linewidth=1.2, **markers)
    axis.set_yscale("log")
    axis.set_ylim(bottom=args.display_min_sfr)
    if grouped.earthcare_mean_latitude.nunique() > 1:
        axis.set_xlim(grouped.earthcare_mean_latitude.min(), grouped.earthcare_mean_latitude.max())
    axis.set_xlabel("Mean EarthCARE latitude within matched NOAA FOV (degrees north)")
    axis.set_ylabel("Liquid-equivalent SFR (mm/hr)")
    if not args.no_title:
        axis.set_title(f"{frame} | ERA5 hourly-mean snowfall along the EarthCARE track")
    axis.legend(ncol=2)
    axis.grid(which="major", alpha=0.2)
    plot_path = args.output_dir / f"{frame}_era5_snowfall_comparison.png"
    figure.savefig(plot_path, dpi=250)
    plt.close(figure)
    print(json.dumps(summary, indent=2))
    for path in (profile_path, fov_path, summary_path, plot_path):
        print(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", type=Path, required=True)
    parser.add_argument("--era5-dir", type=Path, default=Path("era5_data"))
    parser.add_argument("--surface-fovs", type=Path,
                        help="optional existing CPR/NOAA surface-FOV table for comparison")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--display-min-sfr", type=float, default=0.01)
    parser.add_argument("--no-title", action="store_true")
    add_font_argument(parser)
    args = parser.parse_args()
    if not np.isfinite(args.display_min_sfr) or args.display_min_sfr <= 0:
        parser.error("display threshold must be finite and positive")
    apply_plot_fonts(args.font_size)
    try:
        run(args)
    except (OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
