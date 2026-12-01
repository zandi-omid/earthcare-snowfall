#!/usr/bin/env python3
"""Extract fixed-height diagnostics from one completed saved collocation scene."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_fixed_height import extract, write_group
from earthcare_snowfall.scene_naming import frame_id, versioned_path, resolve_scene_path


def code_list(value):
    return None if value.lower() == 'all' else [int(code) for code in value.split(',')]


def export_scene(path, directory, configuration=None):
    path=resolve_scene_path(path)
    with netCDF4.Dataset(path) as source:
        if getattr(source, 'complete', 0) != 1:
            raise ValueError('input is not a completed collocation scene')
        fields, audit = extract(source, configuration)
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        software=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name('earthcare_fixed_height.py').read_bytes()).hexdigest()
        identity=hashlib.sha256(json.dumps(dict(source=getattr(source,'processing_digest','unavailable'),
                   configuration=audit['configuration'],software=software),sort_keys=True).encode()).hexdigest()
        target=versioned_path(directory,frame_id(source)+'_fixed_height',identity,'fixed_height_digest')
        if target.resolve() == Path(path).resolve():
            raise ValueError('cannot overwrite source dataset')
        partial = target.with_suffix('.nc.part')
        with netCDF4.Dataset(partial, 'w') as output:
            output.software_sha256 = software
            output.fixed_height_digest = identity
            output.source_filename = str(Path(path).resolve())
            output.source_processing_digest = getattr(source, 'processing_digest', 'unavailable')
            output.source_manifest_record = getattr(source, 'manifest_record', '{}')
            write_group(output, fields, audit)
            output.complete = 1
        with netCDF4.Dataset(partial) as check:
            group = check.groups['ANALYSIS_FIXED_HEIGHT']
            for name, values in fields.items():
                actual = group[name][:]
                if values.dtype != object:
                    actual = np.ma.asarray(actual, dtype=float).filled(np.nan)
                np.testing.assert_array_equal(actual, values)
        partial.replace(target)
    csv_path = target.with_suffix('.csv')
    partial = csv_path.with_suffix('.csv.part')
    with partial.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['profile_index', 'target_height_agl_m', *fields])
        for profile in range(len(fields['selected_bin_index'])):
            for t, height in enumerate(audit['configuration']['target_heights_m']):
                values = [field[profile, t] for field in fields.values()]
                writer.writerow([profile, height, *[
                    '' if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v for v in values]])
    partial.replace(csv_path)
    audit_path = target.with_suffix('.json')
    partial = audit_path.with_suffix('.json.part')
    partial.write_text(json.dumps(audit, indent=2, sort_keys=True) + '\n')
    partial.replace(audit_path)
    return (target, csv_path, audit_path), audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument('--scene', type=Path)
    selection.add_argument('--frame')
    parser.add_argument('--input-dir', type=Path, default=Path('collocation_datasets'))
    parser.add_argument('--output-dir', type=Path, default=Path('collocation_outputs/fixed_height'))
    parser.add_argument('--target-heights-m', type=float, nargs='+', default=[500, 1000])
    parser.add_argument('--height-tolerance-m', type=float, default=60)
    parser.add_argument('--acm-quality-codes', type=code_list, default=[0], help='comma-separated codes or all')
    parser.add_argument('--ac-tc-quality-codes', type=code_list, default=None, help='comma-separated codes or all')
    parser.add_argument('--classification-codes', type=code_list, default=None, help='optional comma-separated codes or all')
    args = parser.parse_args()
    try:
        if args.frame:
            from earthcare_snowfall.plot_saved_earthcare_scene import select_scene
            frame, path = select_scene(args.input_dir, args.frame)
        else:
            path, frame = args.scene, args.scene.stem
        outputs, audit = export_scene(path, args.output_dir / frame, dict(
            target_heights_m=args.target_heights_m, tolerance_m=args.height_tolerance_m,
            acm_quality_codes=args.acm_quality_codes, ac_tc_quality_codes=args.ac_tc_quality_codes,
            classification_codes=args.classification_codes))
        print('Datum:', audit['datum']['reason'])
        print(json.dumps(audit['counts'], indent=2))
        for output in outputs:
            print(output)
    except (OSError, ValueError, KeyError, AssertionError) as error:
        parser.exit(1, f'ERROR: {error}\n')


if __name__ == '__main__':
    main()
