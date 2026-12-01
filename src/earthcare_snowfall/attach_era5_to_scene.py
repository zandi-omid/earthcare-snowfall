#!/usr/bin/env python3
"""Attach/validate ERA5 in a new saved-scene copy without rematching ATMS."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import digest, fingerprint
from earthcare_snowfall.earthcare_era5 import add_group, required_sources, verify_group
from earthcare_snowfall.scene_naming import resolve_scene_path, versioned_path, frame_id


def sha256(path):
    hasher = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            hasher.update(chunk)
    return hasher.hexdigest()


def assert_preserved(source, output):
    def compare(a, b):
        for name in a.ncattrs():
            np.testing.assert_array_equal(a.getncattr(name), b.getncattr(name))
        for name, dim in a.dimensions.items():
            if len(dim) != len(b.dimensions[name]):
                raise ValueError('source dimension changed')
        for name, variable in a.variables.items():
            other = b[name]
            if variable.dimensions != other.dimensions or variable.dtype != other.dtype:
                raise ValueError(f'source schema changed: {name}')
            for attribute in variable.ncattrs():
                np.testing.assert_array_equal(variable.getncattr(attribute), other.getncattr(attribute))
            variable.set_auto_maskandscale(False)
            other.set_auto_maskandscale(False)
            np.testing.assert_array_equal(variable[:], other[:])
        for name, child in a.groups.items():
            compare(child, b.groups[name])
    with netCDF4.Dataset(source) as a, netCDF4.Dataset(output) as b:
        compare(a, b)


def attach(path, directory, output):
    from earthcare_snowfall.earthcare_atms_pipeline import seconds, decoded, valid_geo
    path = resolve_scene_path(path)
    with netCDF4.Dataset(path) as source:
        parent = getattr(source, 'era5_parent_scene', None)
    if parent is not None:
        path = resolve_scene_path(parent)
    before = sha256(path)
    with netCDF4.Dataset(path) as source:
        if getattr(source, 'complete', 0) != 1:
            raise ValueError('source scene is not complete')
        if 'ERA5' in source.groups:
            return path, verify_group(source, direct_source_checks=True)
        acm = source.groups['ACM_CAP_2B']
        times = seconds(acm['time'])
        valid = valid_geo(decoded(acm['latitude']), decoded(acm['longitude']), times)
        inputs = required_sources(times[valid], directory)
        frame=frame_id(source)
    software = hashlib.sha256(b''.join(Path(__file__).with_name(name).read_bytes() for name in (
        'attach_era5_to_scene.py', 'earthcare_era5.py', 'collocate_era5_snowfall.py', 'scene_naming.py'))).hexdigest()
    identity = digest(dict(parent_sha256=before, era5=inputs, software=software))
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    target = versioned_path(output,f'{frame}_earthcare_atms_era5',identity,'era5_extension_digest')
    if not target.exists():
        partial = target.with_suffix('.nc.part')
        shutil.copyfile(path, partial)
        with netCDF4.Dataset(partial, 'a') as dataset:
            add_group(dataset, directory, inputs)
            dataset.era5_parent_scene = str(path)
            dataset.era5_parent_sha256 = before
            dataset.era5_extension_digest = identity
            dataset.era5_extension_software_sha256 = software
            dataset.era5_extension_complete = 1
        with netCDF4.Dataset(partial) as dataset:
            verify_group(dataset, direct_source_checks=True)
        assert_preserved(path, partial)
        if sha256(path) != before:
            raise ValueError('original source file changed during attachment')
        partial.replace(target)
    with netCDF4.Dataset(target) as dataset:
        if dataset.era5_extension_digest != identity or dataset.era5_extension_complete != 1:
            raise ValueError('invalid ERA5 attachment provenance')
        report = verify_group(dataset, direct_source_checks=True)
    assert_preserved(path, target)
    report.update(source_scene=str(path), output=str(target),
                  original_sha256=before, original_unchanged=sha256(path) == before,
                  all_original_variables_and_attributes_unchanged=True,
                  era5_sources=inputs)
    if not report['original_unchanged']:
        raise ValueError('original source file changed')
    report_path = target.with_suffix('.validation.json')
    partial = report_path.with_suffix('.json.part')
    partial.write_text(json.dumps(report, indent=2) + '\n')
    partial.replace(report_path)
    csv_path = target.with_suffix('.era5_profiles.csv')
    partial = csv_path.with_suffix('.csv.part')
    from earthcare_snowfall.earthcare_atms_pipeline import decoded
    with netCDF4.Dataset(target) as dataset, partial.open('w', newline='') as stream:
        group = dataset.groups['ERA5']
        fields = {name: variable[:] if variable.dtype == str else decoded(variable)
                  for name, variable in group.variables.items()}
        status = dataset.groups['MATCH']['status'][:]
        writer = csv.writer(stream)
        writer.writerow(['profile_index', 'match_status', *fields])
        for i in range(len(status)):
            writer.writerow([i, int(status[i]), *[
                '' if isinstance(values[i], (float, np.floating)) and not np.isfinite(values[i]) else values[i]
                for values in fields.values()]])
    partial.replace(csv_path)
    return target, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument('--frames', nargs='+')
    selection.add_argument('--scene', type=Path)
    parser.add_argument('--input-dir', type=Path, default=Path('collocation_datasets'))
    parser.add_argument('--output-dir', type=Path, default=Path('collocation_datasets/era5'))
    parser.add_argument('--era5-dir', type=Path, default=Path('era5_data'))
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    from earthcare_snowfall.plot_saved_earthcare_scene import select_scene
    scenes = [select_scene(args.input_dir, frame)[1] for frame in args.frames] if args.frames else [args.scene]
    failures = 0
    for path in scenes:
        try:
            target, report = attach(path, args.era5_dir, args.output_dir)
            print(json.dumps(report), flush=True)
            if args.plot:
                from earthcare_snowfall.plot_earthcare_atms_scene import plot_sfr_comparison
                with netCDF4.Dataset(target) as dataset:
                    frame = json.loads(dataset.manifest_record)['frame']
                    print(plot_sfr_comparison(dataset, target, Path('scene_figures') / frame), flush=True)
        except (OSError, ValueError, RuntimeError, KeyError, AssertionError) as error:
            failures += 1
            print(f'FAILED {path.name}: {type(error).__name__}: {error}', flush=True)
    return int(failures > 0)


if __name__ == '__main__':
    raise SystemExit(main())
