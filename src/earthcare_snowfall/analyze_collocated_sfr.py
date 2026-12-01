"""Collect profile-level snowfall comparisons without loading a month into RAM."""
import os

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_name] = '1'

import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from datetime import date, datetime, timedelta, timezone
import gzip
import hashlib
import json
import multiprocessing
from pathlib import Path
import sqlite3
import time

import h5py
import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.earthcare_atms_pipeline import decoded, seconds
from earthcare_snowfall.earthcare_fixed_height import extract
from earthcare_snowfall.scene_naming import header_attribute


def divide(a, b):
    return float(a / b) if b else np.nan


class Scores:
    """Mergeable centered moments; O(1) memory for pooled profile metrics."""

    def __init__(self, threshold):
        self.threshold = threshold
        self.n = 0
        self.mx = self.my = self.xx = self.yy = self.xy = 0.0
        self.sse = self.sae = 0.0
        self.h = self.m = self.f = self.c = 0

    def update(self, reference, estimate):
        x, y = np.asarray(reference, float), np.asarray(estimate, float)
        good = np.isfinite(x) & np.isfinite(y) & (x >= 0) & (y >= 0)
        x, y = x[good], y[good]
        n = len(x)
        if not n:
            return
        mx, my = x.mean(), y.mean()
        dx, dy = mx - self.mx, my - self.my
        weight = self.n * n / (self.n + n)
        self.xx += float(np.sum((x - mx)**2)) + dx * dx * weight
        self.yy += float(np.sum((y - my)**2)) + dy * dy * weight
        self.xy += float(np.sum((x - mx) * (y - my))) + dx * dy * weight
        self.mx += dx * n / (self.n + n)
        self.my += dy * n / (self.n + n)
        self.n += n
        self.sse += float(np.sum((y - x)**2))
        self.sae += float(np.sum(np.abs(y - x)))
        obs, pred = x >= self.threshold, y >= self.threshold
        self.h += int(np.sum(obs & pred))
        self.m += int(np.sum(obs & ~pred))
        self.f += int(np.sum(~obs & pred))
        self.c += int(np.sum(~obs & ~pred))

    def result(self):
        cc = divide(self.xy, np.sqrt(self.xx * self.yy))
        alpha = np.sqrt(divide(self.yy, self.xx))
        beta = divide(self.my, self.mx) if self.n else np.nan
        kge = 1 - np.sqrt((cc - 1)**2 + (alpha - 1)**2 + (beta - 1)**2)
        h, m, f, c, n = self.h, self.m, self.f, self.c, self.n
        random_hits = divide((h + m) * (h + f), n)
        reasons = []
        if n < 2:
            reasons.append('fewer_than_two_pairs')
        if self.xx == 0:
            reasons.append('constant_reference')
        if self.yy == 0:
            reasons.append('constant_estimate')
        if not self.mx:
            reasons.append('zero_reference_mean')
        return dict(n=n, cc=cc, kge_2009=kge, kge_alpha=alpha, kge_beta=beta,
                    rmse_mm_h=np.sqrt(divide(self.sse, n)), mae_mm_h=divide(self.sae, n),
                    bias_mm_h=self.my-self.mx if n else np.nan,
                    reference_mean_mm_h=self.mx if n else np.nan,
                    estimate_mean_mm_h=self.my if n else np.nan,
                    hits=h, misses=m, false_alarms=f, correct_negatives=c,
                    pod=divide(h, h+m), far=divide(f, h+f),
                    csi=divide(h, h+m+f), frequency_bias=divide(h+f, h+m),
                    accuracy=divide(h+c, n), specificity=divide(c, c+f),
                    f1=divide(2*h, 2*h+m+f), ets=divide(h-random_hits, h+m+f-random_hits),
                    hss=divide(2*(h*c-m*f), (h+m)*(m+c)+(h+f)*(f+c)),
                    undefined_continuous_reason=';'.join(reasons))


def discover(directory):
    """One completed processing version per frame/baseline/platform combination."""
    selected, inventory = {}, []
    for path in sorted(Path(directory).rglob('*.nc')):
        with h5py.File(path, 'r') as handle:
            if 'MATCH' not in handle:
                continue
            if int(header_attribute(handle, 'complete', 0)) != 1:
                inventory.append(dict(path=str(path), status='incomplete_ignored'))
                continue
            record = json.loads(header_attribute(handle, 'manifest_record'))
            key = (record['frame'], record['baseline'], tuple(record.get('platforms', [])))
            rank = (str(header_attribute(handle, 'creation_time_utc', '')), path.name)
        old = selected.get(key)
        if old is None or rank > old[0]:
            if old:
                inventory.append(dict(path=str(old[1]), status='superseded'))
            selected[key] = (rank, path)
        else:
            inventory.append(dict(path=str(path), status='superseded'))
    return sorted(value[1] for value in selected.values()), inventory


def profile_table(path, noaa_dqf_codes=(0,), noaa_sd_codes=(0, 1)):
    """Read a single scene; use stored screening, or the shared extractor for old scenes."""
    with netCDF4.Dataset(path) as dataset:
        record = json.loads(dataset.manifest_record)
        match, acm, atms, era5 = [dataset.groups[name] for name in
                                  ('MATCH', 'ACM_CAP_2B', 'ATMS', 'ERA5')]
        if 'ANALYSIS_FIXED_HEIGHT' in dataset.groups:
            group = dataset.groups['ANALYSIS_FIXED_HEIGHT']
            targets = decoded(group['target_height_agl_m'])
            fields = {name: (np.asarray(variable[:], dtype=str) if variable.dtype == str
                             else decoded(variable)) for name, variable in group.variables.items()
                      if name != 'target_height_agl_m'}
            audit = json.loads(group.audit_json)
            if group['snowfall_rate'].units != 'mm h-1':
                raise ValueError('unrecognized CPR rate units')
        else:
            fields, audit = extract(dataset)
            targets = np.asarray(audit['configuration']['target_heights_m'])
        target = np.flatnonzero(np.isclose(targets, 1000, atol=1e-6, rtol=0))
        if len(target) != 1:
            raise ValueError('exactly one 1000 m target is required')
        t = int(target[0])
        n = len(match['status'])
        def field(name, default=np.nan):
            return fields[name][:, t] if name in fields else np.full(n, default)
        def values(group, name, default=np.nan):
            return decoded(group[name]) if name in group.variables else np.full(n, default)
        for group, name in ((atms, 'SFR_decoded'), (era5, 'sf_mm_hr'),
                            (era5, 'csf_mm_hr'), (era5, 'lsf_mm_hr')):
            if group[name].units != 'mm h-1':
                raise ValueError(f'unrecognized rate units: {group.path}/{name}')
        table = pd.DataFrame(dict(
            profile_key=np.asarray(match['earthcare_profile_key'][:], dtype=str),
            source_scene=str(path.resolve()), frame=record['frame'], baseline=record['baseline'],
            processing_digest=dataset.processing_digest, source_profile=np.arange(n),
            earthcare_time_seconds=seconds(match['earthcare_time']),
            latitude=decoded(acm['latitude']), longitude=decoded(acm['longitude']),
            match_status=decoded(match['status']),
            in_analysis_period=values(match, 'in_analysis_period', 1),
            signed_dt_seconds=decoded(match['signed_time_difference_seconds']),
            absolute_dt_seconds=decoded(match['absolute_time_difference_seconds']),
            distance_km=decoded(match['distance_km']),
            atms_observation_id=np.asarray(atms['observation_id'][:], dtype=str),
            noaa_sfr_mm_h=decoded(atms['SFR_decoded']), noaa_dqf=values(atms, 'dqf'),
            noaa_sd=values(atms, 'SD_code'),
            cpr_1000m_sfr_mm_h=field('snowfall_rate'),
            cpr_1000m_native_sfr_mm_h=field('native_snowfall_rate'),
            selected_bin_index=field('selected_bin_index'),
            selected_height_agl_m=field('selected_height_agl_m'),
            height_difference_m=field('height_difference_m'),
            ice_mass_flux=field('ice_mass_flux'),
            ice_mass_flux_error_ln=field('ice_mass_flux_error'),
            acm_quality_code=field('acm_quality_code'),
            ac_tc_classification=field('ac_tc_classification'),
            ac_tc_quality_code=field('ac_tc_quality_code'),
            geometry_valid=field('geometry_valid'), retrieval_valid=field('retrieval_valid'),
            classification_valid=field('classification_valid'),
            validity_status=field('validity_status'), validity_reason=field('validity_reason', 'unavailable'),
            era5_sf_mm_h=decoded(era5['sf_mm_hr']),
            era5_csf_mm_h=decoded(era5['csf_mm_hr']),
            era5_lsf_mm_h=decoded(era5['lsf_mm_hr']),
            era5_sampling_status=decoded(era5['sampling_status']),
            era5_interval_start_seconds=seconds(era5['interval_start_utc']),
            era5_interval_end_seconds=seconds(era5['interval_end_utc']),
            era5_grid_distance_km=decoded(era5['grid_distance_km'])))
        table['earthcare_time_utc'] = pd.to_datetime(
            table.earthcare_time_seconds, unit='s', utc=True).astype(str)
        table['noaa_quality_eligible'] = np.isin(table.noaa_dqf, noaa_dqf_codes) & np.isin(
            table.noaa_sd, noaa_sd_codes)
        table['conflict'] = 0
        return table, dict(fixed_height=audit, noaa_flag_attributes={name: {
            key: str(atms[name].getncattr(key)) for key in atms[name].ncattrs()}
            for name in ('SD', 'dqf') if name in atms.variables}, processing_configuration=json.loads(
            dataset.processing_configuration), processing_digest=dataset.processing_digest)


def store(connection, table, conflicts):
    """Deduplicate identical margins, but quarantine conflicting repeated profiles."""
    ignored = {'source_scene', 'source_profile', 'frame', 'processing_digest',
               'earthcare_time_utc', 'conflict'}
    signature_columns = sorted(set(table.columns) - ignored)
    def signature(row):
        values = [None if pd.isna(row[k]) else round(float(row[k]), 8)
                  if isinstance(row[k], (float, np.floating)) else row[k] for k in signature_columns]
        return hashlib.sha256(json.dumps(values, default=int).encode()).hexdigest()
    table = table.copy()
    table['signature'] = [signature(row) for row in table.to_dict('records')]
    connection.execute('CREATE TABLE IF NOT EXISTS identities (profile_key TEXT PRIMARY KEY, signature TEXT, source_scene TEXT)')
    if connection.execute("SELECT 1 FROM sqlite_master WHERE name='samples'").fetchone() is None:
        table.head(0).to_sql('samples', connection, index=False)
        connection.execute('CREATE UNIQUE INDEX samples_profile_key ON samples(profile_key)')
    keep, duplicates, quarantine = [], 0, set()
    for i, row in enumerate(table.itertuples(index=False)):
        old = connection.execute('SELECT signature, source_scene FROM identities WHERE profile_key=?',
                                 (row.profile_key,)).fetchone()
        if old is None:
            connection.execute('INSERT INTO identities VALUES (?,?,?)',
                               (row.profile_key, row.signature, row.source_scene))
            keep.append(i)
        elif old[0] == row.signature:
            duplicates += 1
        else:
            conflicts.append(dict(profile_key=row.profile_key, first_scene=old[1],
                                  conflicting_scene=row.source_scene))
            quarantine.add(row.profile_key)
            # Both measurements are excluded from metrics, not resolved by file order.
            connection.execute('UPDATE samples SET conflict=1 WHERE profile_key=?', (row.profile_key,))
    if keep:
        chosen = table.iloc[keep].copy()
        chosen.loc[chosen.profile_key.isin(quarantine), 'conflict'] = 1
        chosen.to_sql('samples', connection, if_exists='append', index=False)
    connection.commit()
    return duplicates


def compute_metrics(connection, args, output):
    accumulators = {}
    for chunk in pd.read_sql_query('SELECT * FROM samples', connection, chunksize=getattr(args, 'chunk_rows', 1000000)):
        reference = chunk.cpr_1000m_sfr_mm_h.to_numpy(float)
        cpr_ok = (chunk.validity_status == 1).to_numpy() & np.isfinite(reference) & (reference >= 0)
        noaa = chunk.noaa_sfr_mm_h.to_numpy(float)
        noaa_ok = chunk.noaa_quality_eligible.to_numpy(bool) & np.isfinite(noaa) & (noaa >= 0)
        fields = {'NOAA': (noaa, noaa_ok)}
        for key in ('sf', 'csf', 'lsf'):
            values = chunk[f'era5_{key}_mm_h'].to_numpy(float)
            fields['ERA5_' + key] = (values, (chunk.era5_sampling_status == 0).to_numpy()
                                     & np.isfinite(values) & (values >= 0))
        common = cpr_ok & noaa_ok & fields['ERA5_sf'][1]
        for window in args.time_windows:
            eligible = ((chunk.match_status == 0) & (chunk.in_analysis_period == 1)
                        & (chunk.conflict == 0) & (chunk.absolute_dt_seconds <= window*60)
                        & (chunk.distance_km <= args.max_distance_km)).to_numpy()
            for product, (estimate, valid) in fields.items():
                for sample in ('pairwise', 'common_total'):
                    mask = eligible & cpr_ok & valid
                    if sample == 'common_total':
                        mask &= common
                    for subset in ('all_valid', 'cpr_snow'):
                        selected = mask & ((reference >= args.snow_threshold) if subset == 'cpr_snow' else True)
                        key = (product, window, sample, subset)
                        scores = accumulators.setdefault(key, Scores(args.snow_threshold))
                        scores.update(reference[selected], estimate[selected])
    records = [dict(product=k[0], max_abs_time_minutes=k[1], sample=k[2], subset=k[3],
                    snow_threshold_mm_h=args.snow_threshold, **score.result())
               for k, score in sorted(accumulators.items())]
    pd.DataFrame(records).to_csv(output/'metrics.csv', index=False)


def read_scene_result(path, dqf_codes, sd_codes):
    try:
        table, audit = profile_table(path, dqf_codes, sd_codes)
        return path, table, audit, None
    except Exception as error:
        return path, None, None, f'{type(error).__name__}: {error}'


def scene_results(sources, args):
    """Bounded process reads, consumed in source order for deterministic deduplication."""
    if args.workers == 1:
        for path in sources:
            yield read_scene_result(path, args.noaa_dqf_codes, args.noaa_sd_codes)
        return
    # Spawn avoids inheriting live HDF5/SQLite state into child processes.
    with ProcessPoolExecutor(max_workers=args.workers,
                             mp_context=multiprocessing.get_context('spawn')) as pool:
        pending = deque()
        paths = iter(sources)
        for path in paths:
            pending.append((path, pool.submit(read_scene_result, path,
                                             args.noaa_dqf_codes, args.noaa_sd_codes)))
            if len(pending) == args.workers:
                break
        while pending:
            path, future = pending.popleft()
            try:
                result = future.result()
            except Exception as error:
                result = (path, None, None, f'{type(error).__name__}: {error}')
            yield result
            path = next(paths, None)
            if path is not None:
                pending.append((path, pool.submit(read_scene_result, path,
                                                 args.noaa_dqf_codes, args.noaa_sd_codes)))


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir', type=Path, default=Path('collocation_datasets/2026/01'))
    p.add_argument('--output-dir', type=Path, default=Path('statistics_outputs/2026/01'))
    p.add_argument('--start', type=date.fromisoformat, required=True)
    p.add_argument('--end', type=date.fromisoformat, required=True, help='inclusive UTC date')
    p.add_argument('--time-windows', type=float, nargs='+', default=[15, 30, 60])
    p.add_argument('--max-distance-km', type=float, default=25)
    p.add_argument('--snow-threshold', type=float, default=.01)
    p.add_argument('--noaa-dqf-codes', type=int, nargs='+', default=[0])
    p.add_argument('--noaa-sd-codes', type=int, nargs='+', default=[0, 1])
    p.add_argument('--limit-files', type=int, help='explicit smoke-test limit; not a month result')
    p.add_argument('--workers', type=int, default=1, choices=range(1, 25),
                   metavar='1..24', help='parallel scene readers; deduplication/output remain single-writer')
    p.add_argument('--chunk-rows', type=int, default=1000000,
                   help='rows per CSV-export/metric chunk (default 1000000; not the scene-reading batch size)')
    return p


def run(args):
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    # Never overwrite a prior report or share a database between simultaneous runs.
    if any(output.iterdir()):
        raise ValueError('output directory must be empty; choose a new directory for each analysis')
    sources, inventory = discover(args.input_dir)
    if args.limit_files:
        sources = sources[:args.limit_files]
    if not sources:
        raise ValueError('no completed collocated scenes found')
    start = datetime.combine(args.start, datetime.min.time(), timezone.utc).timestamp()
    end = datetime.combine(args.end + timedelta(days=1), datetime.min.time(), timezone.utc).timestamp()
    provenance, conflicts, failures = [], [], []
    duplicates = rows = 0
    fixed_configuration = None
    began = time.monotonic()
    print(f'Reading {len(sources)} scenes with {args.workers} worker processes; '
          f'ordered single-writer deduplication/output; chunk rows={args.chunk_rows}.', flush=True)
    with sqlite3.connect(output/'profiles.sqlite') as connection:
        for i, (path, table, audit, error) in enumerate(scene_results(sources, args), 1):
            try:
                if error is not None:
                    raise ValueError(error)
                table = table[(table.earthcare_time_seconds >= start) & (table.earthcare_time_seconds < end)]
                if table.empty:
                    inventory.append(dict(path=str(path), status='outside_requested_period'))
                    continue
                configuration = audit['fixed_height']['configuration']
                if fixed_configuration is not None and configuration != fixed_configuration:
                    raise ValueError('mixed fixed-height screening configurations; analyze separately')
                fixed_configuration = configuration
                provenance.append(dict(path=str(path.resolve()), bytes=path.stat().st_size,
                                       mtime_ns=path.stat().st_mtime_ns, **audit))
                rows += len(table)
                duplicates += store(connection, table, conflicts)
                elapsed = time.monotonic() - began
                print(f'[{i}/{len(sources)} {i/len(sources):.1%}] {path.name}: {len(table)} profiles; '
                      f'elapsed={elapsed/60:.1f} min ETA={elapsed/i*(len(sources)-i)/60:.1f} min', flush=True)
            except Exception as error:
                failures.append(dict(path=str(path), error=f'{type(error).__name__}: {error}'))
                print(f'[{i}/{len(sources)}] FAILED {path.name}: {error}', flush=True)
        exists = connection.execute("SELECT 1 FROM sqlite_master WHERE name='samples'").fetchone()
        if exists:
            print('Exporting deduplicated profiles to profiles.csv.gz...', flush=True)
            connection.execute('CREATE INDEX IF NOT EXISTS samples_profile_key ON samples(profile_key)')
            connection.commit()
            with gzip.open(output/'profiles.csv.gz', 'wt', newline='') as stream:
                first = True
                for chunk in pd.read_sql_query('SELECT * FROM samples', connection, chunksize=args.chunk_rows):
                    chunk.drop(columns='signature').to_csv(stream, index=False, header=first)
                    first = False
            print('Computing pooled continuous/categorical metrics...', flush=True)
            compute_metrics(connection, args, output)
            unique = connection.execute('SELECT COUNT(*) FROM samples').fetchone()[0]
            quarantined = connection.execute('SELECT COUNT(*) FROM samples WHERE conflict=1').fetchone()[0]
            unique_fovs = connection.execute("SELECT COUNT(DISTINCT atms_observation_id) FROM samples WHERE match_status=0").fetchone()[0]
        else:
            unique = quarantined = unique_fovs = 0
    if conflicts:
        pd.DataFrame(conflicts).to_csv(output/'duplicate_conflicts.csv', index=False)
    report = dict(configuration={k: str(v) if isinstance(v, (Path, date)) else v
                                  for k, v in vars(args).items()},
                  created_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  files_selected=len(sources), rows_read=rows, unique_profiles=unique,
                  identical_duplicate_profiles=duplicates, conflicting_profiles=quarantined,
                  unique_assigned_atms_footprints=unique_fovs, failures=failures,
                  inventory=inventory, sources=provenance,
                  complete=not failures and not conflicts and unique > 0,
                  interpretation='CPR 1000 m AGL above-surface reference, not surface truth; '
                  'ERA5 hourly surface rate vs native profile-level CPR and repeated ATMS assignments; '
                  'metrics are profile-weighted, not independent FOVs; no uncertainty intervals; '
                  'no 10 mm/h cap, logarithmic transform, or positive-only screening for all_valid; '
                  'cpr_snow subset is conditional, not an unconditional detection evaluation')
    (output/'summary.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(f'Unique profiles: {unique}; duplicate margins: {duplicates}; conflicts: {quarantined}; '
          f'failed files: {len(failures)}; outputs: {output}', flush=True)
    return 0 if report['complete'] else 1


if __name__ == '__main__':
    args = parser().parse_args()
    if (args.end < args.start or not np.isfinite(args.snow_threshold) or args.snow_threshold <= 0
            or args.chunk_rows < 1
            or not np.isfinite(args.max_distance_km) or args.max_distance_km <= 0
            or any(not np.isfinite(v) or v < 0 for v in args.time_windows)
            or (args.limit_files is not None and args.limit_files < 1)):
        raise SystemExit('Invalid date range, threshold, spatial/time limit, or file limit')
    try:
        raise SystemExit(run(args))
    except (OSError, ValueError, KeyError) as error:
        raise SystemExit(f'ERROR: {error}')
