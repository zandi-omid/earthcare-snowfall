#!/usr/bin/env python3
"""Rename generated scene outputs only; keep NetCDF contents byte-for-byte."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import re

import h5py

from scene_naming import ALIASES,header_attribute


SUFFIXES = {
    '_sfr_comparison.png': 'sfr_comparison.png',
    '_ac_tc_generalized.png': 'ac_tc_generalized.png',
    '_ac_tc_detailed.png': 'ac_tc_detailed.png',
    '_ac_tc_snow_focused.png': 'ac_tc_snow_focused.png',
    '_atms_sfr.png': 'sfr_comparison.png',
    '_map.png': 'map.png', '_vertical_sfr.png': 'vertical_sfr.png',
    '_overview_classification.png': 'ac_tc_generalized.png',
    '_detailed_classification.png': 'ac_tc_detailed.png',
    '_snow-focused_classification.png': 'ac_tc_snow_focused.png',
    '_ac_tc_confidence.png': 'ac_tc_confidence.png',
    '_sfr_vertical_means.csv': 'sfr_vertical_means.csv',
    '_sfr_vertical_means.json': 'sfr_vertical_means.json',
    '_sfr_display_status.csv': 'sfr_display_status.csv',
}


def migration_plan(root):
    root = Path(root)
    moves, reserved = {}, set()
    def reserve(directory, prefix, suffix):
        version = 1
        while True:
            candidate = directory / f'{prefix}_v{version:03d}{suffix}'
            if not candidate.exists() and candidate not in reserved:
                reserved.add(candidate)
                return candidate
            version += 1
    paths = list((root / 'collocation_datasets').rglob('*.nc'))
    paths += list((root / 'collocation_outputs/fixed_height').rglob('*.nc'))
    for path in sorted(paths, key=lambda p:(p.stat().st_mtime_ns,str(p))):
        with h5py.File(path,'r') as dataset:
            if header_attribute(dataset,'complete',0) != 1:
                continue
            record = json.loads(header_attribute(dataset,'manifest_record',
                                header_attribute(dataset,'source_manifest_record','{}')))
            frame = record.get('frame')
            if not frame or not re.fullmatch(r'\d{5}[A-H]', frame):
                continue
            kind = ('earthcare_atms_era5' if 'ERA5' in dataset else
                    'earthcare_atms' if 'ACM_CAP_2B' in dataset else 'fixed_height')
        prefix = f'{frame}_{kind}'
        if re.fullmatch(re.escape(prefix) + r'_v\d+\.nc', path.name):
            continue
        target = reserve(path.parent, prefix, '.nc')
        moves[path] = target
        for suffix in ('.validation.json', '.era5_profiles.csv', '.csv', '.json'):
            companion = path.with_suffix(suffix)
            if companion.exists():
                moves[companion] = target.with_suffix(suffix)
    figures = defaultdict(list)
    for path in (root / 'scene_figures').rglob('*'):
        if not path.is_file() or 'archive' in path.relative_to(root / 'scene_figures').parts:
            continue
        match = re.search(r'(?:^|_)(\d{5}[A-H])(?:_|\.)', path.name)
        if not match:
            continue
        for ending, short in SUFFIXES.items():
            if path.name.endswith(ending):
                figures[path.parent / (match[1] + '_' + short)].append(path)
                break
    for target, sources in figures.items():
        sources = sorted(sources, key=lambda p:(p.stat().st_mtime_ns,str(p)), reverse=True)
        for i, path in enumerate(sources):
            if i == 0:
                if path != target:
                    moves[path] = target
            else:
                moves[path] = reserve(target.parent / 'archive', target.stem, target.suffix)
    return moves


def migrate(root, apply=False):
    root = Path(root).resolve()
    moves = migration_plan(root)
    print(f'{len(moves)} generated files to rename; raw data and credentials are untouched', flush=True)
    if not apply:
        return moves
    aliases = json.loads(ALIASES.read_text()) if ALIASES.exists() else dict(schema_version=1, old_to_new={})
    aliases['notes'] = 'NetCDF contents unchanged; historical embedded paths resolve through this registry. Older plots preserved in archive.'
    # Move archived collisions first, before promoting the latest figure.
    ordered = sorted(moves.items(), key=lambda pair:('archive' not in pair[1].parts,str(pair[0])))
    for source, target in ordered:
        if target.exists():
            raise ValueError(f'will not overwrite existing generated output: {target}')
        target.parent.mkdir(parents=True, exist_ok=True)
        aliases['old_to_new'][str(source.resolve())] = str(target.resolve())
        partial = ALIASES.with_suffix('.json.part')
        partial.write_text(json.dumps(aliases, indent=2) + '\n')
        partial.replace(ALIASES)
        source.rename(target)
    def rewrite(value):
        if isinstance(value, dict):
            return {key:rewrite(item) for key,item in value.items()}
        if isinstance(value, list):
            return [rewrite(item) for item in value]
        if isinstance(value, str) and (value.startswith('/') or value.startswith(('collocation_','scene_figures/'))):
            candidate = str((root / value).resolve())
            return aliases['old_to_new'].get(candidate, value)
        return value
    reports = list((root / 'collocation_datasets').rglob('*.json'))
    reports += list((root / 'scene_figures').rglob('*.json'))
    reports += list((root / 'collocation_outputs/fixed_height').rglob('*.json'))
    for report in reports:
        original = json.loads(report.read_text())
        updated = rewrite(original)
        if original != updated:
            partial = report.with_suffix('.json.part')
            partial.write_text(json.dumps(updated, indent=2) + '\n')
            partial.replace(report)
    return moves


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).parent)
    parser.add_argument('--apply', action='store_true')
    args = parser.parse_args()
    migrate(args.root, args.apply)
