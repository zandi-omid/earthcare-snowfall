"""Average existing nearest-FOV CPR assignments, then evaluate each FOV/pass once."""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import gzip
import hashlib
from itertools import islice
import json
from pathlib import Path
import sqlite3
import multiprocessing
import time

import numpy as np
import pandas as pd

from earthcare_snowfall.analyze_collocated_sfr import Scores


def threshold_token(threshold):
    if not np.isfinite(threshold) or threshold<=0:
        raise ValueError('snow-fraction threshold must be finite and positive')
    return f'{threshold:g}'.replace('.','p').replace('-','m').replace('+','p')


def aggregation_sql(thresholds=(.01,.1)):
    valid = '(validity_status=1 AND cpr_1000m_sfr_mm_h IS NOT NULL AND cpr_1000m_sfr_mm_h>=0)'
    fields = [
        'atms_observation_id', 'baseline', 'SUBSTR(frame,1,5) AS cpr_orbit',
        'COUNT(*) AS assigned_profile_count',
        f'SUM(CASE WHEN {valid} THEN 1 ELSE 0 END) AS valid_profile_count',
        f'SUM(CASE WHEN {valid} AND cpr_1000m_sfr_mm_h=0 THEN 1 ELSE 0 END) AS valid_zero_profile_count',
        f'AVG(CASE WHEN {valid} THEN cpr_1000m_sfr_mm_h END) AS cpr_available_mean_mm_h',
        f'MIN(CASE WHEN {valid} THEN selected_height_agl_m END) AS selected_height_min_agl_m',
        f'MAX(CASE WHEN {valid} THEN selected_height_agl_m END) AS selected_height_max_agl_m',
        'MIN(earthcare_time_seconds) AS cpr_time_start_seconds',
        'MAX(earthcare_time_seconds) AS cpr_time_end_seconds',
        'MIN(earthcare_time_seconds-signed_dt_seconds) AS atms_time_seconds',
        'MIN(signed_dt_seconds) AS signed_dt_min_seconds',
        'MAX(signed_dt_seconds) AS signed_dt_max_seconds',
        'MAX(absolute_dt_seconds) AS absolute_dt_max_seconds',
        'MAX(distance_km) AS distance_max_km',
        'MIN(latitude) AS cpr_latitude_min', 'MAX(latitude) AS cpr_latitude_max',
        'MIN(longitude) AS cpr_longitude_min', 'MAX(longitude) AS cpr_longitude_max',
    ]
    for threshold in thresholds:
        token=threshold_token(threshold)
        fields.append(f'SUM(CASE WHEN {valid} AND cpr_1000m_sfr_mm_h>={float(threshold)!r} '
                      f'THEN 1 ELSE 0 END) AS snowy_profile_count_ge_{token}')
    for name in ('noaa_sfr_mm_h', 'noaa_sd', 'noaa_dqf', 'noaa_quality_eligible'):
        fields.extend([f'MIN({name}) AS {name}', f'MAX({name}) AS {name}_max',
                       f'COUNT({name}) AS {name}_nonmissing_count'])
    for name in ('sf', 'csf', 'lsf'):
        usable = f'({valid} AND era5_sampling_status=0 AND era5_{name}_mm_h IS NOT NULL AND era5_{name}_mm_h>=0)'
        fields.extend([f'AVG(CASE WHEN {usable} THEN era5_{name}_mm_h END) AS era5_{name}_available_mean_mm_h',
                       f'SUM(CASE WHEN {usable} THEN 1 ELSE 0 END) AS era5_{name}_profile_count'])
    return ('SELECT '+', '.join(fields)+' FROM samples WHERE match_status=0 '
            'AND in_analysis_period=1 AND conflict=0 AND atms_observation_id IS NOT NULL '
            "AND atms_observation_id!='' AND absolute_dt_seconds<=? AND distance_km<=? "
            'GROUP BY atms_observation_id,baseline,SUBSTR(frame,1,5)')


def screen_fovs(table, minimum_profiles=1, minimum_fraction=.5):
    table = table.copy()
    # All-NULL SQL aggregates arrive as object columns, unlike mixed numeric/NULL columns.
    for column in table.columns:
        if column not in ('atms_observation_id','baseline','cpr_orbit'):
            table[column]=pd.to_numeric(table[column],errors='raise')
    table['valid_profile_fraction'] = table.valid_profile_count/table.assigned_profile_count
    table['unavailable_profile_count'] = table.assigned_profile_count-table.valid_profile_count
    table['unavailable_profile_fraction'] = table.unavailable_profile_count/table.assigned_profile_count
    for column in list(table.columns):
        if column.startswith('snowy_profile_count_ge_'):
            token=column.removeprefix('snowy_profile_count_ge_')
            table['nonsnowy_profile_count_below_'+token] = table.valid_profile_count-table[column]
            denominator=table.valid_profile_count.replace(0,np.nan)
            table['snowy_profile_fraction_valid_ge_'+token] = table[column]/denominator
            table['nonsnowy_profile_fraction_valid_below_'+token] = (table.valid_profile_count-table[column])/denominator
    enough = ((table.valid_profile_count>=minimum_profiles)
              & (table.valid_profile_fraction>=minimum_fraction))
    invariant = np.ones(len(table), dtype=bool)
    for name in ('noaa_sfr_mm_h', 'noaa_sd', 'noaa_dqf', 'noaa_quality_eligible'):
        count = table[name+'_nonmissing_count']
        invariant &= ((count==0) | ((count==table.assigned_profile_count)
                                   & (table[name]==table[name+'_max']))).to_numpy()
    table['source_values_consistent'] = invariant
    table['cpr_mean_1000m_mm_h'] = table.cpr_available_mean_mm_h.where(enough & invariant)
    table['cpr_validity_reason'] = np.select(
        [~invariant, table.valid_profile_count==0, table.valid_profile_count<minimum_profiles,
         table.valid_profile_fraction<minimum_fraction],
        ['conflicting_atms_values', 'no_valid_cpr', 'too_few_valid_cpr', 'insufficient_valid_fraction'],
        default='valid')
    for name in ('sf', 'csf', 'lsf'):
        # ERA5 and CPR must average exactly the same profiles, not different valid subsets.
        complete = enough & invariant & (table['era5_'+name+'_profile_count']==table.valid_profile_count)
        table['era5_'+name+'_mean_mm_h'] = table['era5_'+name+'_available_mean_mm_h'].where(complete)
    return table


def update_scores(accumulators, table, window, thresholds):
    reference = table.cpr_mean_1000m_mm_h.to_numpy(float)
    fields = {'NOAA': table.noaa_sfr_mm_h.where(table.noaa_quality_eligible==1).to_numpy(float)}
    fields.update({'ERA5_'+name: table['era5_'+name+'_mean_mm_h'].to_numpy(float)
                   for name in ('sf', 'csf', 'lsf')})
    common = (np.isfinite(reference) & (reference>=0)
              & np.isfinite(fields['NOAA']) & (fields['NOAA']>=0)
              & np.isfinite(fields['ERA5_sf']) & (fields['ERA5_sf']>=0))
    for threshold in thresholds:
        for product, values in fields.items():
            for sample in ('pairwise', 'common_total'):
                for subset in ('all_valid', 'cpr_snow', 'both_snow'):
                    if subset=='both_snow' and sample!='pairwise':
                        continue
                    mask = np.ones(len(table), dtype=bool)
                    if sample=='common_total':
                        mask &= common
                    if subset=='cpr_snow':
                        mask &= reference>=threshold
                    if subset=='both_snow':
                        mask &= (reference>threshold)&(values>threshold)
                    key = (threshold, product, window, sample, subset)
                    score = accumulators.setdefault(key, Scores(threshold))
                    score.update(reference[mask], values[mask])


def aggregate_orbit(task):
    database,orbit,first,last,windows,distance,thresholds=task
    query=aggregation_sql(thresholds).replace(
        'GROUP BY', 'AND rowid BETWEEN ? AND ? AND SUBSTR(frame,1,5)=? GROUP BY')
    with sqlite3.connect(Path(database).resolve().as_uri()+'?mode=ro',uri=True) as connection:
        connection.execute('PRAGMA query_only=ON')
        connection.execute('PRAGMA cache_size=-32768')
        return [(window,pd.read_sql_query(query,connection,
                 params=(window*60,distance,first,last,orbit))) for window in windows]


def aggregated_tables(connection,args,source_db):
    workers=getattr(args,'workers',1)
    if workers==1:
        for window in args.time_windows:
            print(f'Aggregating existing nearest assignments: |dt| <= {window:g} min',flush=True)
            for table in pd.read_sql_query(aggregation_sql(args.snow_thresholds),connection,
                    params=(window*60,args.max_distance_km),chunksize=args.chunk_rows):
                yield window,table
        return
    print('Planning complete CPR-orbit partitions from the read-only profile database...',flush=True)
    # Rowid ranges accelerate reads without adding an index or modifying the source.
    # The explicit orbit predicate handles interleaved rows; no group crosses jobs.
    orbits=connection.execute('SELECT SUBSTR(frame,1,5),MIN(rowid),MAX(rowid) '
                             'FROM samples GROUP BY SUBSTR(frame,1,5)').fetchall()
    tasks=iter((str(source_db),orbit,first,last,args.time_windows,args.max_distance_km,
                args.snow_thresholds) for orbit,first,last in orbits)
    began=time.monotonic()
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn')) as pool:
        pending={pool.submit(aggregate_orbit,task) for task in islice(tasks,workers)}
        completed=0
        while pending:
            ready,pending=wait(pending,return_when=FIRST_COMPLETED)
            for future in ready:
                for window,table in future.result():
                    yield window,table
                completed+=1
                elapsed=time.monotonic()-began
                print(f'FOV [{completed}/{len(orbits)} {completed/len(orbits):.1%}] '
                      f'elapsed={elapsed/60:.1f} min ETA={elapsed/completed*(len(orbits)-completed)/60:.1f} min',flush=True)
                task=next(tasks,None)
                if task is not None:
                    pending.add(pool.submit(aggregate_orbit,task))


def run(args):
    summary_path = args.input_dir/'summary.json'
    source = json.loads(summary_path.read_text())
    if source.get('complete') is not True:
        raise ValueError('source profile evaluation must be complete and successful')
    config = source['configuration']
    source_time = max(config['time_windows'])
    if max(args.time_windows)>source_time or args.max_distance_km>config['max_distance_km']:
        raise ValueError('requested limits exceed stored nearest assignments; rerun matching to expand them')
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError('output directory must be empty; existing profile results are never overwritten')
    source_db = args.input_dir/'profiles.sqlite'
    accumulators, window_counts = {}, []
    counts={window:dict(count=0,valid=0,conflicts=0,fovs=set()) for window in args.time_windows}
    input_stat = source_db.stat()
    with sqlite3.connect(source_db.resolve().as_uri()+'?mode=ro', uri=True) as connection:
        connection.execute('PRAGMA query_only=ON')
        # Bounded cache; SQLite may spill GROUP BY sorting to temporary disk.
        connection.execute('PRAGMA cache_size=-262144')
        with gzip.open(output/'fov_samples.csv.gz', 'wt', newline='') as stream:
            first = True
            for window,table in aggregated_tables(connection,args,source_db):
                if table.empty:
                    continue
                table = screen_fovs(table, args.min_valid_profiles, args.min_valid_fraction)
                table['max_abs_time_minutes'] = window
                tally=counts[window]
                tally['count'] += len(table)
                tally['valid'] += int(np.isfinite(table.cpr_mean_1000m_mm_h).sum())
                tally['conflicts'] += int((~table.source_values_consistent).sum())
                tally['fovs'].update(table.atms_observation_id)
                update_scores(accumulators, table, window, args.snow_thresholds)
                table.to_csv(stream, index=False, header=first)
                first = False
            for window,tally in counts.items():
                result = dict(max_abs_time_minutes=window, fov_pass_records=tally['count'],
                              unique_atms_fovs=len(tally['fovs']), valid_cpr_fov_pass_records=tally['valid'],
                              repeated_fov_pass_records=tally['count']-len(tally['fovs']), conflicting_source_records=tally['conflicts'])
                window_counts.append(result)
                print(json.dumps(result), flush=True)
    changed = (input_stat.st_size, input_stat.st_mtime_ns)!=(source_db.stat().st_size, source_db.stat().st_mtime_ns)
    complete = not changed and any(r['fov_pass_records'] for r in window_counts) and not any(
        r['conflicting_source_records'] for r in window_counts)
    report = dict(complete=complete, configuration={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
                  statistical_unit='ATMS FOV / CPR-pass encounter',
                  source_profile_summary_sha256=hashlib.sha256(summary_path.read_bytes()).hexdigest(),
                  source_database=dict(path=str(source_db.resolve()),bytes=input_stat.st_size,mtime_ns=input_stat.st_mtime_ns),
                  source_changed_during_run=changed, windows=window_counts,
                  scientific_definition='Arithmetic mean of screened valid CPR 1000 m AGL rates, including zeros, '
                  'grouped by existing nearest ATMS observation ID + baseline + CPR absolute orbit across frames. '
                  'No new matches; different CPR passes remain separate. Missing profiles excluded, coverage retained. '
                  'ERA5 is averaged along the same valid CPR profiles, NOT sampled at the ATMS center. '
                  'Thresholds apply after FOV averaging; no positive-only averaging. Above-surface reference, not surface truth.',
                  profile_fraction_definition='Separate per-profile rate-based snow counts/fractions at each threshold: '
                  'snowy = screened CPR rate >= threshold; nonsnowy = valid 0 <= rate < threshold. '
                  'Fractions use valid profiles as denominator and are NaN when none are valid. '
                  'Unavailable profiles are reported separately against all assigned profiles. '
                  'These are along-track sampled profile fractions, not physical FOV area fractions or AC-TC class fractions. '
                  'They describe available profiles even if the FOV mean fails the minimum-coverage rule.',
                  limitations='Provisional 25 km nearest-center assignment, not footprint containment or antenna weighting. '
                  'Repeated ATMS FOV/CPR-pass encounters can remain correlated. '
                  'No uncertainty propagation: ln-space retrieval errors cannot be simply averaged as linear errors.',
                  scope='This stage changes sampling to FOV/pass weighting at 1000 m only. '
                  'Additional heights, layer/column means and wider matching windows require separate extensions.')
    (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    for threshold in args.snow_thresholds:
        scenario = output/('threshold_'+f'{threshold:g}'.replace('.','p'))
        scenario.mkdir()
        rows = [dict(product=key[1], max_abs_time_minutes=key[2], sample=key[3], subset=key[4],
                     snow_threshold_mm_h=threshold, **score.result())
                for key,score in sorted(accumulators.items()) if key[0]==threshold]
        pd.DataFrame(rows).to_csv(scenario/'metrics.csv',index=False)
        (scenario/'summary.json').write_text(json.dumps({**report, 'snow_threshold_mm_h':threshold},indent=2)+'\n')
    print(f'FOV-level results written to {output}; complete={complete}',flush=True)
    return 0 if complete else 1


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01'))
    p.add_argument('--output-dir',type=Path,default=Path('statistics_outputs/2026/01_fov'))
    p.add_argument('--time-windows',type=float,nargs='+',default=[15,30,60])
    p.add_argument('--max-distance-km',type=float,default=25)
    p.add_argument('--snow-thresholds',type=float,nargs='+',default=[.01,.1])
    p.add_argument('--min-valid-profiles',type=int,default=1)
    p.add_argument('--min-valid-fraction',type=float,default=.5,
                   help='provisional minimum valid CPR / assigned profiles per FOV/pass (default 0.5)')
    p.add_argument('--chunk-rows',type=int,default=100000)
    p.add_argument('--workers',type=int,default=1,choices=range(1,25),
                   help='read-only orbit aggregation processes (1-24); each orbit keeps all its frame members')
    return p


if __name__=='__main__':
    args = parser().parse_args()
    if (args.chunk_rows<1 or args.min_valid_profiles<1 or not np.isfinite(args.min_valid_fraction)
            or not 0<=args.min_valid_fraction<=1 or not np.isfinite(args.max_distance_km)
            or args.max_distance_km<=0 or any(not np.isfinite(t) or t<0 for t in args.time_windows)
            or any(not np.isfinite(t) or t<=0 for t in args.snow_thresholds)
            or len(set(args.time_windows))!=len(args.time_windows)
            or len(set(args.snow_thresholds))!=len(args.snow_thresholds)):
        raise SystemExit('ERROR: invalid or duplicated limits/thresholds')
    try:
        raise SystemExit(run(args))
    except (OSError,ValueError,KeyError,sqlite3.Error) as error:
        raise SystemExit(f'ERROR: {error}')
