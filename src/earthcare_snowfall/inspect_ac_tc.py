#!/usr/bin/env python3
"""Inspect AC-TC categorical fields and compare one frame with ACM-CAP."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from netCDF4 import num2date


SCIENCE_GROUP = "ScienceData"
FIELD_TERMS = ("classification", "detection", "confidence", "status", "quality", "flag")
ATTRIBUTE_NAMES = (
    "_FillValue",
    "definition",
    "long_definition",
    "flag_values",
    "flag_masks",
    "flag_meanings",
)
HEADER_FLAG_PATHS = (
    "HeaderData/VariableProductHeader/MainProductHeader/degradedProductQualityFlag",
)


def text(value: Any) -> str | None:
    if value is None:
        return None
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray):
        return json.dumps(value.tolist())
    if isinstance(value, np.generic):
        return str(value.item())
    return str(value)


def parse_definition(value: Any) -> dict[int, str]:
    if value is None:
        return {}
    parsed: dict[int, str] = {}
    source = text(value) or ""
    pattern = re.compile(
        r"(?:^|[\n,])\s*(-?\d+)\s*:\s*(.*?)\s*(?=(?:[\n,]\s*-?\d+\s*:)|$)",
        re.DOTALL,
    )
    for match in pattern.finditer(source):
        parsed[int(match.group(1))] = match.group(2)
    return parsed


def dimensions(dataset: h5py.Dataset, along_track: int, vertical: int) -> tuple[str, ...]:
    if dataset.shape == ():
        return ()
    if dataset.shape == (along_track,):
        return ("along_track",)
    if dataset.shape == (vertical,):
        return ("JSG_height",)
    if dataset.shape == (along_track, vertical):
        return ("along_track", "JSG_height")
    return tuple(f"dim_{index}" for index in range(dataset.ndim))


def field_kind(dataset: h5py.Dataset) -> str:
    if "flag_masks" in dataset.attrs:
        return "bitmask"
    if parse_definition(dataset.attrs.get("definition")) or "flag_values" in dataset.attrs:
        return "categorical"
    return "unresolved"


def counts(dataset: h5py.Dataset) -> dict[int, int]:
    values, value_counts = np.unique(dataset[:], return_counts=True)
    return {int(value): int(count) for value, count in zip(values, value_counts)}


def utc_range(handle: h5py.File) -> tuple[str, str]:
    variable = handle[f"{SCIENCE_GROUP}/time"]
    units = text(variable.attrs["units"]) or ""
    calendar = text(variable.attrs.get("calendar")) or "standard"
    values = variable[:]
    decoded = num2date(
        [float(values.min()), float(values.max())],
        units=units,
        calendar=calendar,
        only_use_cftime_datetimes=False,
        only_use_python_datetimes=True,
    )
    return tuple(value.isoformat() + "Z" for value in decoded)  # type: ignore[return-value]


def scalar(handle: h5py.File, path: str) -> Any:
    value = handle[path][()]
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.generic):
        return value.item()
    return value


def frame_metadata(handle: h5py.File) -> dict[str, Any]:
    base = "HeaderData/VariableProductHeader/MainProductHeader"
    names = (
        "orbitNumber",
        "frameID",
        "frameStartTime",
        "frameStopTime",
        "sensingStartTime",
        "sensingStopTime",
        "processingStartTime",
        "processorName",
        "processorMajorVersion",
        "processorMinorVersion",
        "degradedProductQualityFlag",
    )
    return {name: scalar(handle, f"{base}/{name}") for name in names}


def compare_frames(ac_path: Path, acm_path: Path) -> list[str]:
    lines = ["AC-TC / ACM-CAP frame and coordinate comparison:"]
    with h5py.File(ac_path, "r") as ac, h5py.File(acm_path, "r") as acm:
        ac_meta = frame_metadata(ac)
        acm_meta = frame_metadata(acm)
        lines.append(
            f"  identity: AC-TC orbit/frame {ac_meta['orbitNumber']}{ac_meta['frameID']}; "
            f"ACM-CAP {acm_meta['orbitNumber']}{acm_meta['frameID']}"
        )
        ac_science = ac[SCIENCE_GROUP]
        acm_science = acm[SCIENCE_GROUP]
        ac_time = ac_science["time"][:]
        acm_time = acm_science["time"][:]
        ac_units = text(ac_science["time"].attrs["units"])
        acm_units = text(acm_science["time"].attrs["units"])
        if ac_units != acm_units:
            lines.append(f"  time units differ: AC-TC={ac_units!r}; ACM-CAP={acm_units!r}")
            return lines

        common, ac_index, acm_index = np.intersect1d(
            ac_time, acm_time, assume_unique=False, return_indices=True
        )
        lat_equal = np.array_equal(
            ac_science["latitude"][:][ac_index], acm_science["latitude"][:][acm_index]
        )
        lon_equal = np.array_equal(
            ac_science["longitude"][:][ac_index], acm_science["longitude"][:][acm_index]
        )
        height_equal = np.array_equal(
            ac_science["height"][:][ac_index], acm_science["height"][:][acm_index]
        )
        lines.extend(
            [
                f"  AC-TC shape: {ac_science['height'].shape}; ACM-CAP shape: "
                f"{acm_science['height'].shape}",
                f"  exact common profile times: {common.size}",
                f"  ACM-CAP profiles represented in AC-TC: {common.size}/{acm_time.size}",
                f"  AC-TC additional margin profiles: {ac_time.size - common.size}",
                f"  coordinates at common times: latitude_equal={lat_equal}, "
                f"longitude_equal={lon_equal}, height_equal={height_equal}",
                "  join rule: match exact decoded time (and verify latitude/longitude); "
                "never join by array index.",
            ]
        )
    return lines


def inspect(ac_path: Path, report_path: Path, table_path: Path, acm_path: Path | None) -> None:
    report: list[str] = [f"File: {ac_path}"]
    rows: list[dict[str, Any]] = []

    with h5py.File(ac_path, "r") as handle:
        science = handle[SCIENCE_GROUP]
        along_track = science["time"].shape[0]
        vertical = science["JSG_height"].shape[0]
        metadata = frame_metadata(handle)
        start, end = utc_range(handle)
        report.extend(
            [
                f"Processor: {metadata['processorName']} "
                f"{metadata['processorMajorVersion']}.{int(metadata['processorMinorVersion']):02d}",
                f"Orbit/frame: {metadata['orbitNumber']}{metadata['frameID']}",
                f"ScienceData time coverage: {start} to {end}",
                f"Dimensions: along_track={along_track}, JSG_height={vertical}",
                "",
                "ScienceData variables:",
            ]
        )
        for name, dataset in science.items():
            report.append(
                f"  {name}: dimensions={dimensions(dataset, along_track, vertical)}, "
                f"shape={dataset.shape}, dtype={dataset.dtype}"
            )

        relevant_names = [
            name for name in science if any(term in name.lower() for term in FIELD_TERMS)
        ]
        report.extend(["", "Detailed categorical/status fields:"])
        for name in relevant_names:
            dataset = science[name]
            kind = field_kind(dataset)
            observed = counts(dataset)
            definitions = parse_definition(dataset.attrs.get("definition"))
            long_definitions = parse_definition(dataset.attrs.get("long_definition"))
            report.extend(
                [
                    "",
                    f"  {name}:",
                    f"    dimensions: {dimensions(dataset, along_track, vertical)}",
                    f"    dtype: {dataset.dtype}",
                    f"    interpretation: {kind}",
                ]
            )
            for attribute in ATTRIBUTE_NAMES:
                report.append(f"    {attribute}: {text(dataset.attrs.get(attribute))!r}")
            report.append(
                "    observed counts: "
                + ", ".join(f"{code}={count}" for code, count in observed.items())
            )

            for code in sorted(set(definitions) | set(long_definitions) | set(observed)):
                meaning = definitions.get(code)
                long_meaning = long_definitions.get(code)
                resolved = meaning is not None or long_meaning is not None
                rows.append(
                    {
                        "source": SCIENCE_GROUP,
                        "field": name,
                        "dimensions": " ".join(dimensions(dataset, along_track, vertical)),
                        "dtype": str(dataset.dtype),
                        "field_type": kind,
                        "code": code,
                        "observed_count": observed.get(code, 0),
                        "definition": meaning or "",
                        "long_definition": long_meaning or "",
                        "resolved": resolved,
                        "fill_value": text(dataset.attrs.get("_FillValue")) or "",
                        "flag_values": text(dataset.attrs.get("flag_values")) or "",
                        "flag_masks": text(dataset.attrs.get("flag_masks")) or "",
                        "flag_meanings": text(dataset.attrs.get("flag_meanings")) or "",
                    }
                )
                if not resolved and observed.get(code, 0):
                    report.append(
                        f"    UNRESOLVED observed code: {code} ({observed[code]} cells)"
                    )

        report.extend(["", "Relevant header flags:"])
        for path in HEADER_FLAG_PATHS:
            dataset = handle[path]
            report.extend(
                [
                    f"  {path}:",
                    f"    value: {text(dataset[()])}",
                    f"    dimensions: {dataset.shape}",
                    f"    dtype: {dataset.dtype}",
                    "    interpretation: unresolved (no code definition in file)",
                ]
            )
            for attribute in ATTRIBUTE_NAMES:
                report.append(f"    {attribute}: {text(dataset.attrs.get(attribute))!r}")

    report.extend(
        [
            "",
            "Snow/clear/missing category preservation (from file definitions):",
            "  synergetic_target_classification direct snow classes: "
            "12 melting snow; 13 snow (possible liquid); 14 snow (no liquid); "
            "15 rimed snow (possible liquid); 16 rimed snow and supercooled liquid; "
            "17 snow and supercooled liquid",
            "  synergetic_target_classification inferred/obscured snow: "
            "3 possible snow (clutter)",
            "  synergetic_target_classification unknown=-1, ground=0, clear=1",
            "  CPR_target_classification direct snow classes: "
            "6 melting snow; 7 rimed snow; 8 snow",
            "  CPR_target_classification inferred/obscured snow: "
            "17 removed clutter, snow likely",
            "  CPR_target_classification no-data=-1, ground/subsurface=0, clear=1, "
            "uncertain=20",
            "  These classes remain categorical. They must not be averaged, interpolated, "
            "or converted to zero.",
        ]
    )
    if acm_path is not None:
        report.extend(["", *compare_frames(ac_path, acm_path)])

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(report) + "\n", encoding="utf-8")
    table_path.parent.mkdir(parents=True, exist_ok=True)
    with table_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print("\n".join(report))
    print(f"\nReport: {report_path}")
    print(f"Code table: {table_path}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="one completed AC__TC__2B file")
    parser.add_argument("--acm-file", type=Path, help="matching ACM_CAP_2B frame")
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("earthcare_reader_outputs/ac_tc_09806C_flag_report.txt"),
    )
    parser.add_argument(
        "--code-table",
        type=Path,
        default=Path("earthcare_reader_outputs/ac_tc_09806C_code_table.csv"),
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    try:
        inspect(args.file, args.report, args.code_table, args.acm_file)
        return 0
    except (OSError, KeyError, ValueError) as exc:
        print(f"ERROR: {exc}")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
