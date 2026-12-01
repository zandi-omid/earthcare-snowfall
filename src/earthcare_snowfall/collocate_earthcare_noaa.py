#!/usr/bin/env python3
"""Collocate NOAA SFR footprint centers onto one EarthCARE ACM-CAP frame."""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
from pyproj import Geod
from scipy.spatial import cKDTree

from earthcare_snowfall.earthcare_acm_reader import ReaderError, open_acm_cap
from earthcare_snowfall.collocation_plot_style import add_font_argument, apply_plot_fonts


_proj_data = Path(sys.prefix) / "share" / "proj"
if _proj_data.exists():
    os.environ.setdefault("PROJ_DATA", str(_proj_data))
    os.environ.setdefault("PROJ_LIB", str(_proj_data))


EARTH_RADIUS_KM = 6371.0088
NOAA_EPOCH = np.datetime64("1958-01-01T00:00:00", "ns")
FILENAME_TIMES = re.compile(r"_s(?P<start>\d{14,20})_e(?P<end>\d{14,20})_")
GEOD = Geod(ellps="WGS84")


class CollocationError(RuntimeError):
    """Raised when inputs cannot be collocated without guessing."""


def _filename_time(value: str) -> np.datetime64:
    base = datetime.strptime(value[:14], "%Y%m%d%H%M%S").replace(tzinfo=timezone.utc)
    result = np.datetime64(base.replace(tzinfo=None), "ns")
    fraction = value[14:]
    if fraction:
        result += np.timedelta64(int(fraction.ljust(9, "0")[:9]), "ns")
    return result


def filename_interval(path: Path) -> tuple[np.datetime64, np.datetime64] | None:
    match = FILENAME_TIMES.search(path.name)
    if not match:
        return None
    return _filename_time(match["start"]), _filename_time(match["end"])


def candidate_noaa_files(
    directory: Path,
    start: np.datetime64,
    end: np.datetime64,
) -> list[Path]:
    files: list[Path] = []
    for path in directory.glob("*.nc"):
        interval = filename_interval(path)
        if interval is not None and interval[1] >= start and interval[0] <= end:
            files.append(path)
    return sorted(files)


def _filled(variable: netCDF4.Variable, dtype: object = float) -> np.ndarray:
    values = variable[:]
    if np.ma.isMaskedArray(values):
        if np.issubdtype(np.dtype(dtype), np.floating):
            values = values.astype(dtype).filled(np.nan)
        else:
            values = values.filled(0)
    return np.asarray(values, dtype=dtype)


def _raw_codes(variable: netCDF4.Variable) -> np.ndarray:
    """Read categorical codes without masking values outside declared valid_range."""
    variable.set_auto_maskandscale(False)
    values = np.asarray(variable[:], dtype=float)
    fill = getattr(variable, "_FillValue", None)
    if fill is not None:
        values[values == float(fill)] = np.nan
    return values


def _neighbor_spacing(latitude: np.ndarray, longitude: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return representative cross-track and along-track center spacing in km."""
    rows, columns = latitude.shape
    _, _, cross_edges = GEOD.inv(
        longitude[:, :-1], latitude[:, :-1], longitude[:, 1:], latitude[:, 1:]
    )
    cross = np.empty((rows, columns), dtype=np.float32)
    cross[:, 0] = cross_edges[:, 0] / 1000.0
    cross[:, -1] = cross_edges[:, -1] / 1000.0
    cross[:, 1:-1] = (cross_edges[:, :-1] + cross_edges[:, 1:]) / 2000.0

    _, _, along_edges = GEOD.inv(
        longitude[:-1], latitude[:-1], longitude[1:], latitude[1:]
    )
    along = np.empty((rows, columns), dtype=np.float32)
    along[0] = along_edges[0] / 1000.0
    along[-1] = along_edges[-1] / 1000.0
    along[1:-1] = (along_edges[:-1] + along_edges[1:]) / 2000.0
    return cross, along


def read_noaa_candidates(files: list[Path]) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for path in files:
        with netCDF4.Dataset(path, mode="r") as dataset:
            required = (
                "BeamTime", "Latitude", "Longitude", "SFR", "SD", "dqf",
                "FLAGS", "PROB", "Sfc_type",
            )
            missing = [name for name in required if name not in dataset.variables]
            if missing:
                raise CollocationError(f"{path.name} lacks {', '.join(missing)}")
            sd_definition = str(getattr(dataset["SD"], "long_name", ""))
            dqf_definition = str(getattr(dataset["dqf"], "long_name", ""))
            if "0-no_snow" not in sd_definition or "1-snow" not in sd_definition:
                raise CollocationError(f"unrecognized SD definition in {path.name}")
            if not all(term in dqf_definition for term in ("0-good", "1-bad", "2-undetermined")):
                raise CollocationError(f"unrecognized dqf definition in {path.name}")

            latitude = _filled(dataset["Latitude"])
            longitude = _filled(dataset["Longitude"])
            beam_time = _filled(dataset["BeamTime"])
            if latitude.ndim != 2 or beam_time.shape != (latitude.shape[0],):
                raise CollocationError(f"unexpected swath shape in {path.name}")
            scan_time = NOAA_EPOCH + np.rint(beam_time * 1e9).astype("timedelta64[ns]")
            cross, along = _neighbor_spacing(latitude, longitude)
            rows, columns = latitude.shape
            frames.append(
                pd.DataFrame(
                    {
                        "noaa_file": path.name,
                        "noaa_orbit": int(getattr(dataset, "start_orbit_number", -1)),
                        "noaa_scanline": np.repeat(np.arange(rows), columns),
                        "noaa_fov": np.tile(np.arange(columns), rows),
                        "noaa_time": np.repeat(scan_time, columns),
                        "noaa_latitude": latitude.ravel(),
                        "noaa_longitude": longitude.ravel(),
                        "noaa_sfr": _filled(dataset["SFR"]).ravel(),
                        "noaa_sd": _raw_codes(dataset["SD"]).ravel(),
                        "noaa_dqf": _raw_codes(dataset["dqf"]).ravel(),
                        "noaa_flags": _raw_codes(dataset["FLAGS"]).ravel(),
                        "noaa_probability": _filled(dataset["PROB"]).ravel(),
                        "noaa_surface_type": _raw_codes(dataset["Sfc_type"]).ravel(),
                        "noaa_cross_spacing_km": cross.ravel(),
                        "noaa_along_spacing_km": along.ravel(),
                    }
                )
            )
    if not frames:
        raise CollocationError("no NOAA granules overlap the expanded EarthCARE time interval")
    return pd.concat(frames, ignore_index=True)


def _unit_vectors(latitude: np.ndarray, longitude: np.ndarray) -> np.ndarray:
    phi = np.deg2rad(latitude)
    lam = np.deg2rad(longitude)
    cos_phi = np.cos(phi)
    return np.column_stack(
        (cos_phi * np.cos(lam), cos_phi * np.sin(lam), np.sin(phi))
    )


def collocate(
    earthcare: pd.DataFrame,
    noaa: pd.DataFrame,
    max_distance_km: float,
    max_time_minutes: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    finite_noaa = np.isfinite(noaa["noaa_latitude"]) & np.isfinite(noaa["noaa_longitude"])
    noaa_valid = noaa.loc[finite_noaa].reset_index(drop=True)
    tree = cKDTree(
        _unit_vectors(noaa_valid["noaa_latitude"].to_numpy(), noaa_valid["noaa_longitude"].to_numpy())
    )
    chord_radius = 2.0 * np.sin(max_distance_km / (2.0 * EARTH_RADIUS_KM))
    neighborhoods = tree.query_ball_point(
        _unit_vectors(earthcare["earthcare_latitude"].to_numpy(), earthcare["earthcare_longitude"].to_numpy()),
        chord_radius,
    )

    rows: list[dict[str, object]] = []
    time_limit_seconds = max_time_minutes * 60.0
    for profile, indices in enumerate(neighborhoods):
        if not indices:
            continue
        candidates = noaa_valid.iloc[np.asarray(indices, dtype=int)]
        earthcare_time = np.datetime64(earthcare.at[profile, "earthcare_time"], "ns")
        signed_seconds = (
            candidates["noaa_time"].to_numpy(dtype="datetime64[ns]")
            - earthcare_time
        ) / np.timedelta64(1, "s")
        time_ok = np.abs(signed_seconds) <= time_limit_seconds
        if not np.any(time_ok):
            continue
        candidates = candidates.loc[time_ok].copy()
        signed_seconds = signed_seconds[time_ok]
        _, _, distance_m = GEOD.inv(
            np.full(len(candidates), earthcare.at[profile, "earthcare_longitude"]),
            np.full(len(candidates), earthcare.at[profile, "earthcare_latitude"]),
            candidates["noaa_longitude"].to_numpy(),
            candidates["noaa_latitude"].to_numpy(),
        )
        distance_ok = distance_m <= max_distance_km * 1000.0
        candidates = candidates.loc[distance_ok]
        signed_seconds = signed_seconds[distance_ok]
        distance_m = distance_m[distance_ok]
        for position, (_, candidate) in enumerate(candidates.iterrows()):
            local_radius = 0.5 * np.hypot(
                candidate["noaa_cross_spacing_km"], candidate["noaa_along_spacing_km"]
            )
            row = earthcare.iloc[profile].to_dict()
            row.update(candidate.to_dict())
            row.update(
                {
                    "distance_km": float(distance_m[position] / 1000.0),
                    "signed_time_difference_seconds": float(signed_seconds[position]),
                    "absolute_time_difference_minutes": float(abs(signed_seconds[position]) / 60.0),
                    "noaa_local_sampling_radius_km": float(local_radius),
                    "within_local_sampling_cell": bool(distance_m[position] / 1000.0 <= local_radius),
                }
            )
            rows.append(row)

    candidate_columns = list(dict.fromkeys([
        *earthcare.columns, *noaa.columns,
        "distance_km", "signed_time_difference_seconds",
        "absolute_time_difference_minutes", "noaa_local_sampling_radius_km",
        "within_local_sampling_cell",
    ]))
    candidates = pd.DataFrame(rows, columns=candidate_columns)
    if candidates.empty:
        candidates = candidates.astype({
            **earthcare.dtypes.to_dict(), **noaa.dtypes.to_dict(),
            "distance_km": float, "signed_time_difference_seconds": float,
            "absolute_time_difference_minutes": float,
            "noaa_local_sampling_radius_km": float,
            "within_local_sampling_cell": bool,
        })

    candidates = candidates.sort_values(
        [
            "earthcare_profile", "distance_km", "absolute_time_difference_minutes",
            "noaa_file", "noaa_scanline", "noaa_fov",
        ],
        kind="stable",
    ).reset_index(drop=True)
    choice_columns = [column for column in candidates if not column.startswith("earthcare_")]
    selected = candidates.drop_duplicates("earthcare_profile", keep="first")
    best = earthcare.merge(
        selected[["earthcare_profile", *choice_columns]],
        on="earthcare_profile",
        how="left",
        validate="one_to_one",
    )
    best["matched"] = best["distance_km"].notna()
    return candidates, best


def earthcare_frame(path: Path) -> pd.DataFrame:
    with closing(open_acm_cap(path)) as dataset:
        return pd.DataFrame(
            {
                "earthcare_file": path.name,
                "earthcare_profile": np.arange(dataset.sizes["along_track"]),
                "earthcare_time": np.asarray(dataset["time"].values).astype("datetime64[ns]"),
                "earthcare_latitude": np.asarray(dataset["latitude"].values),
                "earthcare_longitude": np.asarray(dataset["longitude"].values),
                "earthcare_quality_status": np.asarray(dataset["quality_status"].values),
                "earthcare_convergence_status": np.asarray(dataset["convergence_status"].values),
                "earthcare_synergy_status": np.asarray(dataset["synergy_status"].values),
            }
        )


def _counts(series: pd.Series) -> str:
    return json.dumps(
        {str(key): int(value) for key, value in series.value_counts(dropna=False).sort_index().items()}
    )


def scene_sfr_metrics(best: pd.DataFrame) -> dict[str, float | int]:
    """Summarize unique good NOAA footprints, with SD=0 represented as valid zero."""
    matched = best[best["matched"]].drop_duplicates(
        ["noaa_file", "noaa_scanline", "noaa_fov"]
    )
    good = matched[matched["noaa_dqf"] == 0].copy()
    represented = good[
        (good["noaa_sd"] == 0)
        | ((good["noaa_sd"] == 1) & np.isfinite(good["noaa_sfr"]))
    ].copy()
    values = np.where(
        represented["noaa_sd"].to_numpy() == 0,
        0.0,
        represented["noaa_sfr"].to_numpy(dtype=float),
    )
    return {
        "unique_matched_footprints": int(len(matched)),
        "represented_good_footprints": int(len(represented)),
        "positive_snow_footprints": int(np.count_nonzero(values > 0)),
        "mean_sfr_mm_h": float(np.mean(values)) if values.size else float("nan"),
        "max_sfr_mm_h": float(np.max(values)) if values.size else float("nan"),
        "positive_fraction": float(np.mean(values > 0)) if values.size else float("nan"),
    }


def summary_text(
    earthcare: pd.DataFrame,
    noaa: pd.DataFrame,
    candidates: pd.DataFrame,
    best: pd.DataFrame,
    max_distance_km: float,
    max_time_minutes: float,
    min_scene_mean_sfr: float,
) -> str:
    matched = best[best["matched"]]
    scene = scene_sfr_metrics(best)
    accepted = (
        np.isfinite(scene["mean_sfr_mm_h"])
        and scene["mean_sfr_mm_h"] >= min_scene_mean_sfr
    )
    lines = [
        f"EarthCARE file: {earthcare.at[0, 'earthcare_file']}",
        f"EarthCARE profiles: {len(earthcare)}",
        f"EarthCARE time: {earthcare.earthcare_time.min()} to {earthcare.earthcare_time.max()}",
        f"NOAA candidate granules: {noaa.noaa_file.nunique()}",
        f"NOAA candidate footprints loaded: {len(noaa)}",
        f"Thresholds: distance <= {max_distance_km:g} km; absolute time <= {max_time_minutes:g} minutes",
        f"Accepted candidate pairs: {len(candidates)}",
        f"Matched EarthCARE profiles: {len(matched)}",
        f"Unmatched EarthCARE profiles: {len(best) - len(matched)}",
        "Selection: minimum WGS84 center distance; absolute time difference is the first tie-breaker.",
        "No snow or quality filter was applied during geometric matching.",
        "Scene SFR uses unique matched NOAA footprints: good SD=0 is zero; good SD=1 uses SFR; unresolved/poor-quality values are excluded.",
        f"Unique-footprint scene mean SFR: {scene['mean_sfr_mm_h']:.6f} mm/hr",
        f"Unique-footprint scene maximum SFR: {scene['max_sfr_mm_h']:.6f} mm/hr",
        f"Represented good NOAA footprints: {scene['represented_good_footprints']}",
        f"Positive NOAA snow footprints: {scene['positive_snow_footprints']}",
        f"Positive NOAA footprint fraction: {scene['positive_fraction']:.6f}",
        f"Scene threshold: mean SFR >= {min_scene_mean_sfr:g} mm/hr",
        f"Scene accepted for plotting: {accepted}",
    ]
    if not matched.empty:
        lines.extend(
            [
                f"Best-match distance km (min/median/max): {matched.distance_km.min():.3f} / "
                f"{matched.distance_km.median():.3f} / {matched.distance_km.max():.3f}",
                f"Best-match absolute time minutes (min/median/max): "
                f"{matched.absolute_time_difference_minutes.min():.3f} / "
                f"{matched.absolute_time_difference_minutes.median():.3f} / "
                f"{matched.absolute_time_difference_minutes.max():.3f}",
                f"Best-match NOAA SD counts: {_counts(matched.noaa_sd)}",
                f"Best-match NOAA dqf counts: {_counts(matched.noaa_dqf)}",
                f"Matched EarthCARE quality_status counts: {_counts(matched.earthcare_quality_status)}",
                f"Unique matched NOAA footprints: "
                f"{matched[['noaa_file', 'noaa_scanline', 'noaa_fov']].drop_duplicates().shape[0]}",
            ]
        )
    return "\n".join(lines) + "\n"


def _sfr_colormap():
    from matplotlib.colors import LinearSegmentedColormap

    colors = [
        (0.00, "#b9f3f3"), (0.10, "#20a9c5"), (0.22, "#1547a7"),
        (0.34, "#13a84b"), (0.46, "#dcf51a"), (0.56, "#ffd51a"),
        (0.68, "#ff2600"), (0.80, "#a00000"), (0.90, "#6b176f"),
        (1.00, "#ed8de4"),
    ]
    return LinearSegmentedColormap.from_list("sfr", colors)


def location_extent(best: pd.DataFrame) -> tuple[float, float, float, float]:
    """Return the shared zoom-map and world-locator bounds in WGS84 degrees."""
    matched = best[best["matched"].astype(str).str.lower().eq("true")]
    if matched.empty:
        raise CollocationError("cannot plot a location because the frame has no matches")
    lon_min = min(matched.earthcare_longitude.min(), matched.noaa_longitude.min()) - 4.0
    lon_max = max(matched.earthcare_longitude.max(), matched.noaa_longitude.max()) + 4.0
    lat_min = max(-90, min(matched.earthcare_latitude.min(), matched.noaa_latitude.min()) - 0.75)
    lat_max = min(90, max(matched.earthcare_latitude.max(), matched.noaa_latitude.max()) + 0.75)
    if lon_max - lon_min > 180 or lon_min < -180 or lon_max > 180:
        raise CollocationError("automatic plotting extent crosses the antimeridian; select a different frame")
    return float(lon_min), float(lon_max), float(lat_min), float(lat_max)


def plot_location(
    earthcare: pd.DataFrame,
    noaa: pd.DataFrame,
    candidates: pd.DataFrame,
    best: pd.DataFrame,
    output: Path,
    sfr_threshold: float,
    sfr_color_cap: float = 10.0,
    no_title: bool = False,
) -> None:
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FuncFormatter

    matched = best[best["matched"]]
    if matched.empty:
        raise CollocationError("cannot plot a location because the frame has no matches")

    matched_files = candidates["noaa_file"].drop_duplicates()
    swath = noaa[noaa["noaa_file"].isin(matched_files)].copy()
    lon_min, lon_max, lat_min, lat_max = location_extent(best)
    local_noaa = swath[
        swath.noaa_longitude.between(lon_min, lon_max)
        & swath.noaa_latitude.between(lat_min, lat_max)
    ]
    local_earthcare = best[
        best.earthcare_longitude.between(lon_min, lon_max)
        & best.earthcare_latitude.between(lat_min, lat_max)
    ]
    local_matched = local_earthcare[local_earthcare.matched]
    snow = (
        np.isfinite(local_noaa.noaa_sfr)
        & (local_noaa.noaa_sfr >= sfr_threshold)
        & (local_noaa.noaa_sd == 1)
        & (local_noaa.noaa_dqf == 0)
    )

    data_crs = ccrs.PlateCarree()
    figure = plt.figure(figsize=(11.5, 7.5), constrained_layout=True)
    axis = figure.add_subplot(1, 1, 1, projection=data_crs)
    axis.set_extent([lon_min, lon_max, lat_min, lat_max], crs=data_crs)
    axis.set_facecolor("#f7f8fa")
    axis.coastlines(resolution="50m", color="#50555d", linewidth=0.75)
    grid = axis.gridlines(
        draw_labels=True, linewidth=0.35, color="#858b94", alpha=0.55, linestyle=":"
    )
    grid.top_labels = False
    grid.right_labels = False
    grid.xlabel_style = {"size": plt.rcParams["xtick.labelsize"]}
    grid.ylabel_style = {"size": plt.rcParams["ytick.labelsize"]}

    axis.scatter(
        local_noaa.noaa_longitude,
        local_noaa.noaa_latitude,
        marker="s",
        s=8,
        c="#cbd1d8",
        alpha=0.52,
        linewidths=0,
        rasterized=True,
        transform=data_crs,
        zorder=2,
    )
    color_points = None
    if snow.any():
        scene_max = float(local_noaa.loc[snow, "noaa_sfr"].max())
        vmax = min(scene_max, sfr_color_cap)
        if vmax > 0:
            color_points = axis.scatter(
                local_noaa.loc[snow, "noaa_longitude"],
                local_noaa.loc[snow, "noaa_latitude"],
                marker="s",
                s=12,
                c=local_noaa.loc[snow, "noaa_sfr"],
                cmap=_sfr_colormap(),
                norm=Normalize(vmin=0, vmax=vmax),
                linewidths=0,
                rasterized=True,
                transform=data_crs,
                zorder=3,
            )
            ticks = np.linspace(0, vmax, 6)
            colorbar = figure.colorbar(
                color_points, ax=axis, pad=0.025, shrink=0.80, ticks=ticks,
                extend="max" if scene_max > sfr_color_cap else "neither",
            )
            colorbar.set_label("NOAA SFR (mm/hr)")
            colorbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.1f}"))
            colorbar.ax.minorticks_off()

    axis.scatter(
        local_earthcare.earthcare_longitude,
        local_earthcare.earthcare_latitude,
        marker="o",
        s=0.4,
        c="#111111",
        linewidths=0,
        transform=data_crs,
        zorder=5,
    )

    start = pd.Timestamp(local_matched.earthcare_time.min()).strftime("%Y-%m-%d %H:%M:%S")
    end = pd.Timestamp(local_matched.earthcare_time.max()).strftime("%H:%M:%S")
    axis.set_title(
        f"EarthCARE–NOAA SFR collocation | {start}–{end} UTC\n"
        f"{len(local_matched)} matched EarthCARE profiles; "
        f"|Δt| {local_matched.absolute_time_difference_minutes.min():.1f}–"
        f"{local_matched.absolute_time_difference_minutes.max():.1f} min",
    )
    if no_title:
        axis.set_title("")
    legend = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor="#ffd51a",
               markeredgecolor="none", markersize=7, label="NOAA SFR"),
        Line2D([0], [0], marker="o", color="#111111", linestyle="none",
               markeredgewidth=0, markersize=3, label="CPR"),
    ]
    axis.legend(handles=legend, loc="upper right", ncol=1, frameon=True, framealpha=0.94)
    if color_points is None:
        axis.text(
            0.02, 0.02,
            f"No NOAA SD=1, dqf=0 SFR ≥ {sfr_threshold:g} mm/hr in this collocation",
            transform=axis.transAxes,
            bbox={"facecolor": "white", "edgecolor": "#777777", "alpha": 0.92},
            zorder=7,
        )
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=250, bbox_inches="tight")
    plt.close(figure)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("earthcare_file", type=Path)
    parser.add_argument("--noaa-dir", type=Path, default=Path("box_data"))
    parser.add_argument("--max-distance-km", type=float, default=25.0)
    parser.add_argument("--max-time-minutes", type=float, default=30.0)
    parser.add_argument("--sfr-threshold", type=float, default=0.01)
    parser.add_argument(
        "--sfr-color-cap", type=float, default=10.0,
        help="upper color limit in mm/hr; use the scene maximum if lower (default: 10)",
    )
    parser.add_argument(
        "--min-scene-mean-sfr", type=float, default=0.1,
        help="minimum unique-footprint scene mean required for a plot (default: 0.1 mm/hr)",
    )
    parser.add_argument(
        "--plot", action=argparse.BooleanOptionalAction, default=True,
        help="write a zoomed footprint map (default: enabled)",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("collocation_outputs"))
    parser.add_argument("--no-title", action="store_true", help="omit the figure title")
    add_font_argument(parser)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    apply_plot_fonts(args.font_size)
    try:
        if (
            args.max_distance_km <= 0
            or args.max_time_minutes < 0
            or args.min_scene_mean_sfr < 0
        ):
            raise CollocationError("thresholds must be positive")
        if not np.isfinite(args.sfr_color_cap) or args.sfr_color_cap <= 0:
            raise CollocationError("--sfr-color-cap must be finite and positive")
        earthcare = earthcare_frame(args.earthcare_file)
        tolerance = np.timedelta64(int(round(args.max_time_minutes * 60e9)), "ns")
        files = candidate_noaa_files(
            args.noaa_dir,
            earthcare.earthcare_time.min().to_datetime64() - tolerance,
            earthcare.earthcare_time.max().to_datetime64() + tolerance,
        )
        print(f"Reading {len(files)} temporally overlapping NOAA granules...")
        noaa = read_noaa_candidates(files)
        candidates, best = collocate(
            earthcare, noaa, args.max_distance_km, args.max_time_minutes
        )
        frame_id = args.earthcare_file.stem.rsplit("_", 1)[-1]
        args.output_dir.mkdir(parents=True, exist_ok=True)
        candidate_path = args.output_dir / f"{frame_id}_all_candidates.csv"
        best_path = args.output_dir / f"{frame_id}_earthcare_profiles.csv"
        report_path = args.output_dir / f"{frame_id}_summary.txt"
        plot_path = args.output_dir / f"{frame_id}_location.png"
        candidates.to_csv(candidate_path, index=False)
        best.to_csv(best_path, index=False)
        report = summary_text(
            earthcare, noaa, candidates, best,
            args.max_distance_km, args.max_time_minutes, args.min_scene_mean_sfr,
        )
        report_path.write_text(report, encoding="utf-8")
        scene = scene_sfr_metrics(best)
        accepted = (
            np.isfinite(scene["mean_sfr_mm_h"])
            and scene["mean_sfr_mm_h"] >= args.min_scene_mean_sfr
        )
        if args.plot and (not best["matched"].any() or not accepted):
            plot_path.unlink(missing_ok=True)
            print(
                "No location plot written: scene mean "
                f"{scene['mean_sfr_mm_h']:.6f} mm/hr is below "
                f"{args.min_scene_mean_sfr:g} mm/hr or no matches exist."
            )
        elif args.plot and accepted:
            if args.sfr_threshold <= 0:
                raise CollocationError("--sfr-threshold must be positive")
            plot_location(
                earthcare, noaa, candidates, best, plot_path, args.sfr_threshold,
                args.sfr_color_cap,
                args.no_title,
            )
        print(report)
        print(f"All candidates: {candidate_path}")
        print(f"EarthCARE profile table: {best_path}")
        print(f"Summary: {report_path}")
        if args.plot and best["matched"].any() and accepted:
            print(f"Location map: {plot_path}")
        return 0
    except (OSError, ValueError, KeyError, ReaderError, CollocationError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
