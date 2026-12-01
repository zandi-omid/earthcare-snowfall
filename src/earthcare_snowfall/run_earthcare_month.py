#!/usr/bin/env python3
"""Plan, index and collocate a UTC period with auditable source version selection."""

import os
# Workers should not multiply BLAS/OpenMP threads on a shared server.
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
import fcntl
import json
from pathlib import Path
import re
import sqlite3
import time

import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import DEFAULTS, index_atms, read_cpr, run_scene, utc, write_manifest


def atomic_json(path, value):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    partial=path.with_suffix('.json.part')
    partial.write_text(json.dumps(value,indent=2)+'\n')
    partial.replace(path)


def date_bounds(start,end):
    lower=datetime.strptime(start,'%Y-%m-%d').replace(tzinfo=timezone.utc)
    upper=datetime.strptime(end,'%Y-%m-%d').replace(tzinfo=timezone.utc)+timedelta(days=1)
    if upper<=lower:
        raise ValueError('end date must not precede start date')
    return lower,upper


def processing_datetime(value):
    value=str(value)
    explicit_utc=value.startswith('UTC=')
    parsed=datetime.fromisoformat((value[4:] if explicit_utc else value).replace('Z','+00:00'))
    if parsed.tzinfo is None and explicit_utc:
        parsed=parsed.replace(tzinfo=timezone.utc)
    if parsed.tzinfo is None or (explicit_utc and parsed.utcoffset()!=timedelta(0)):
        raise ValueError('processing time lacks an unambiguous UTC reference')
    return parsed


def input_plan(input_dir,tc_dir,start,end,baseline='BC'):
    lower,upper=date_bounds(start,end)
    groups=defaultdict(list)
    for path in Path(input_dir).rglob('*.h5'):
        match=re.search(r'_ACM_CAP_2B_(\d{8})T',path.name)
        if not match:
            continue
        # Filename is a broad prefilter only; actual times below determine inclusion.
        day=datetime.strptime(match[1],'%Y%m%d').replace(tzinfo=timezone.utc)
        if day<lower-timedelta(days=1) or day>=upper+timedelta(days=1):
            continue
        key=(path.name.split('_')[1][-2:],path.stem.rsplit('_',1)[-1])
        if baseline and key[0]!=baseline:
            continue
        groups[key].append(path.resolve())
    tc_groups=defaultdict(list)
    for path in Path(tc_dir).rglob('*.h5'):
        tc_groups[(path.name.split('_')[1][-2:],path.stem.rsplit('_',1)[-1])].append(path.resolve())
    selected,errors,excluded=[],[],[]
    for number,((base,frame),paths) in enumerate(sorted(groups.items()),1):
        versions=[]
        failed=False
        for path in sorted(paths):
            try:
                cpr,header=read_cpr(path)
                if f"{int(header['orbitNumber']):05d}{header['frameID']}"!=frame:
                    raise ValueError('filename/header frame identity disagreement')
                times=cpr['time'][np.isfinite(cpr['time'])]
                if not len(times):
                    raise ValueError('no valid observation times')
                processing=processing_datetime(header['processingStartTime'])
                versions.append(dict(path=str(path),observation_start=float(times.min()),
                    observation_end=float(times.max()),processing_start_utc=processing.isoformat(),
                    processor_version=[int(header['processorMajorVersion']),int(header['processorMinorVersion'])]))
            except Exception as error:
                errors.append(dict(frame=frame,baseline=base,path=str(path),error=f'{type(error).__name__}: {error}'))
                failed=True
        # Do not silently fall back to an older version if a candidate is unreadable.
        if failed:
            continue
        rank=lambda row:(datetime.fromisoformat(row['processing_start_utc']).timestamp(),row['processor_version'],row['path'])
        versions.sort(key=rank)
        chosen=versions[-1]
        if chosen['observation_end']<lower.timestamp() or chosen['observation_start']>=upper.timestamp():
            excluded.append(dict(frame=frame,reason='outside_actual_observation_period',versions=versions))
            continue
        matches=tc_groups.get((base,frame),[])
        if len(matches)!=1:
            errors.append(dict(frame=frame,baseline=base,error=f'need one same-baseline AC-TC file; found {len(matches)}'))
            continue
        selected.append(dict(frame=frame,baseline=base,acm=chosen['path'],ac_tc=str(matches[0]),
                             observation_start=chosen['observation_start'],observation_end=chosen['observation_end'],
                             selected_processing_time=chosen['processing_start_utc'],all_acm_versions=versions))
        if number%100==0:
            print(f'PLAN [{number}/{len(groups)}] frame groups inspected',flush=True)
    return dict(requested_start_utc=lower.isoformat(),requested_end_exclusive_utc=upper.isoformat(),
                policy='Latest header processingStartTime per baseline/frame, processor version then path as tie-breakers; all alternatives recorded; no fallback from unreadable candidates',
                baseline=baseline,selected=selected,errors=errors,excluded=excluded,
                note='Whole native granules retained; MATCH/in_analysis_period identifies requested dates. NOAA January 1 is absent in the supplied collection; unmatched profiles remain missing.')


def run_batch(args):
    config=dict(DEFAULTS)
    supplied=json.loads(args.config.read_text())
    if set(supplied)-set(DEFAULTS):
        raise ValueError('unknown pipeline configuration fields')
    config.update(supplied)
    if not 1<=args.workers<=24:
        raise ValueError('workers must be between 1 and 24')
    if not config.get('era5_dir'):
        raise ValueError('this full analysis batch requires era5_dir in its configuration')
    output=args.output_dir.resolve()
    output.mkdir(parents=True,exist_ok=True)
    config.update(workers=args.workers,output_dir=str(output),
                  index=str((args.index or output/'atms_index.sqlite').resolve()))
    with (output/'.pipeline.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        args._owns_batch=True
        atomic_json(output/'progress.json',dict(phase='planning',workers=args.workers))
        print('PHASE 1/3: inspecting source versions and actual observation dates',flush=True)
        plan=input_plan(args.input_dir,config['ac_tc_dir'],args.start,args.end,args.baseline)
        config['analysis_period_utc']=[plan['requested_start_utc'],plan['requested_end_exclusive_utc']]
        atomic_json(output/'input_plan.json',plan)
        print(f"PLAN: {len(plan['selected'])} selected frames; {len(plan['errors'])} preflight errors; "
              f"{sum(len(row['all_acm_versions'])-1 for row in plan['selected'])} superseded versions recorded",flush=True)
        if args.plan_only:
            atomic_json(output/'progress.json',dict(phase='planned',total=len(plan['selected']),preflight_errors=len(plan['errors'])))
            return int(bool(plan['errors']))
        if not plan['selected']:
            raise ValueError('no usable frames in requested period; inspect input_plan.json')
        # Index coverage must include whole boundary frames, not just the requested calendar day.
        earliest=min(row['observation_start'] for row in plan['selected'])
        latest=max(row['observation_end'] for row in plan['selected'])
        first=datetime.fromtimestamp(earliest,timezone.utc).strftime('%Y-%m-%d')
        last=datetime.fromtimestamp(latest,timezone.utc).strftime('%Y-%m-%d')
        atomic_json(output/'progress.json',dict(phase='indexing',total=len(plan['selected']),workers=args.workers))
        print(f'PHASE 2/3: ATMS index, actual frame dates {first} through {last} plus matching-window padding',flush=True)
        if index_atms(config,first,last):
            raise ValueError('ATMS index has unresolved input errors')
        with sqlite3.connect(config['index']) as connection:
            count,lo,hi=connection.execute('SELECT count(*),min(start),max(end) FROM files WHERE error IS NULL').fetchone()
        coverage=dict(files=count,start_utc=utc(lo) if lo is not None else None,
                      end_utc=utc(hi) if hi is not None else None,
                      note='Actual available scan-time extent, not a guarantee of gap-free coverage')
        atomic_json(output/'atms_available_coverage.json',coverage)
        print(f'ATMS actual available coverage: {coverage}',flush=True)
        print(f"PHASE 3/3: collocating {len(plan['selected'])} frames with {args.workers} single-threaded worker processes",flush=True)
        started=time.monotonic()
        records=[]
        total=len(plan['selected'])
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            jobs={pool.submit(run_scene,row['acm'],dict(config,_ac_tc_path=row['ac_tc'])):row for row in plan['selected']}
            for future in as_completed(jobs):
                row=jobs[future]
                try:
                    record=future.result()
                except Exception as error:
                    record=dict(scene_input=row['acm'],processing_status='failed',error=f'{type(error).__name__}: {error}')
                record['frame']=row['frame']
                records.append(record)
                counts=Counter(item['processing_status'] for item in records)
                elapsed=time.monotonic()-started
                done=len(records)
                progress=dict(phase='collocating',done=done,total=total,percent=100*done/total,
                              workers=args.workers,counts=dict(counts),elapsed_seconds=elapsed,
                              eta_seconds=elapsed/done*(total-done),last_frame=row['frame'],
                              last_error=record.get('error'),preflight_errors=len(plan['errors']))
                write_manifest(output/'scene_manifest.json',records)
                atomic_json(output/'progress.json',progress)
                print(f"[{done}/{total} {progress['percent']:5.1f}%] {row['frame']}: {record['processing_status']} | "
                      f"new={counts['completed']} reused={counts['skipped_verified']} failed={counts['failed']} | "
                      f"elapsed={elapsed/60:.1f} min ETA={progress['eta_seconds']/60:.1f} min"
                      +(f" | {record['error']}" if record.get('error') else ''),flush=True)
        failed=bool(counts['failed'] or plan['errors'])
        progress.update(phase='finished_with_errors' if failed else 'completed',eta_seconds=0)
        atomic_json(output/'progress.json',progress)
        atomic_json(output/'batch_summary.json',dict(**progress,requested_period=config['analysis_period_utc'],
                    atms_coverage=coverage,output_dir=str(output),source_plan=str(output/'input_plan.json')))
        print('BATCH FINISHED: '+json.dumps(progress),flush=True)
        return int(failed)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,default=Path('configs/earthcare_atms_config.json'))
    parser.add_argument('--input-dir',type=Path,default=Path('earthcare_data/ACM_CAP_2B'))
    parser.add_argument('--output-dir',type=Path,default=Path('collocation_datasets/2026/01'))
    parser.add_argument('--index',type=Path)
    parser.add_argument('--start',required=True)
    parser.add_argument('--end',required=True)
    parser.add_argument('--baseline',default='BC')
    parser.add_argument('--workers',type=int,default=24)
    parser.add_argument('--plan-only',action='store_true',help='write selection report without indexing or collocating')
    args=parser.parse_args()
    try:
        return run_batch(args)
    except (OSError,ValueError,KeyError,RuntimeError) as error:
        print(f'ERROR: {type(error).__name__}: {error}',flush=True)
        if getattr(args,'_owns_batch',False):
            atomic_json(args.output_dir/'progress.json',dict(phase='failed',error=f'{type(error).__name__}: {error}'))
        return 1


if __name__=='__main__':
    raise SystemExit(main())
