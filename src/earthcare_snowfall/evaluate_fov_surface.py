"""Evaluate saved FOV means by verified native ATMS surface type, without a mode."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.evaluate_atms_fov import update_scores
from earthcare_snowfall.plot_atms_collocation_coverage import source_tables
from earthcare_snowfall.report_sfr_metrics import parser as report_parser,run as report_run


SURFACES={0:'ocean',1:'land',2:'coast'}


def read_surface(task):
    record,window,distance=task
    path=Path(record['path'])
    stat=path.stat()
    if (stat.st_size,stat.st_mtime_ns)!=(record['bytes'],record['mtime_ns']):
        raise ValueError(f'source changed since profile evaluation: {path}')
    with netCDF4.Dataset(path) as dataset:
        match,atms=dataset['MATCH'],dataset['ATMS']
        def numeric(variable):
            return np.ma.filled(np.ma.asarray(variable[:],dtype=float),np.nan)
        good=(numeric(match['status'])==0)&(numeric(match['in_analysis_period'])==1)
        good &= numeric(match['absolute_time_difference_seconds'])<=window*60
        good &= numeric(match['distance_km'])<=distance
        if not good.any():
            return pd.DataFrame(columns=['atms_observation_id','surface_token'])
        ids=np.asarray(atms['observation_id'][:],dtype=str)[good]
        if 'Sfc_type' not in atms.variables:
            tokens=['missing']*len(ids)
        else:
            variable=atms['Sfc_type']
            definition=' '.join(str(getattr(variable,key,'')) for key in ('long_name','definition'))
            if not all(re.search(r'\b'+str(code)+r'\s*[-=:]\s*'+name+r'\b',definition,re.I)
                       for code,name in SURFACES.items()):
                raise ValueError(f'unverified Sfc_type definition in {path}: {definition}')
            if variable.dimensions!=('profile',) or getattr(variable,'scale_factor',1)!=1 or getattr(variable,'add_offset',0)!=0:
                raise ValueError(f'unexpected Sfc_type dimensions or packing in {path}')
            # Do not apply valid_range: preserve unexpected codes for the audit.
            variable.set_auto_maskandscale(False)
            values=np.asarray(variable[:],dtype=float)[good]
            fill=getattr(variable,'_FillValue',np.nan)
            missing=getattr(variable,'missing_value',np.nan)
            tokens=['missing' if not np.isfinite(value) or value==fill or value==missing else f'{value:g}'
                    for value in values]
        return pd.DataFrame(dict(atms_observation_id=ids,surface_token=tokens)).drop_duplicates()


def classify_codes(observed,requested):
    records=[]
    for key in sorted(requested):
        tokens=observed.get(key,set())
        code=np.nan
        name='unknown'
        if not tokens or tokens=={'missing'}:
            status='missing_surface_type'
        elif len(tokens)>1:
            status='conflicting_surface_type'
        else:
            token=next(iter(tokens))
            code=float(token)
            if code in SURFACES:
                name=SURFACES[int(code)]
                status='verified_native'
            else:
                status='unexpected_surface_type'
        records.append((key,code,name,status,json.dumps(sorted(tokens))))
    return pd.DataFrame(records,columns=['atms_observation_id','native_sfc_type','surface_class',
                                         'surface_status','observed_codes'])


def run(args):
    summary_path=args.input_dir/'summary.json'
    source=json.loads(summary_path.read_text())
    if source.get('complete') is not True or source.get('statistical_unit')!='ATMS FOV / CPR-pass encounter':
        raise ValueError('completed FOV/pass evaluation required')
    profile_summary=Path(source['source_database']['path']).parent/'summary.json'
    if hashlib.sha256(profile_summary.read_bytes()).hexdigest()!=source['source_profile_summary_sha256']:
        raise ValueError('source profile summary differs from the FOV evaluation')
    sources=json.loads(profile_summary.read_text())['sources']
    args.output_dir.mkdir(parents=True,exist_ok=True)
    if any(args.output_dir.iterdir()):
        raise ValueError('output directory must be empty')
    requested=set()
    for chunk in pd.read_csv(args.input_dir/'fov_samples.csv.gz',usecols=['atms_observation_id'],chunksize=args.chunk_rows):
        if chunk.atms_observation_id.isna().any():
            raise ValueError('missing ATMS observation identity')
        requested.update(chunk.atms_observation_id)
    print(f'Recovering native surface types for {len(requested):,} distinct ATMS observations...',flush=True)
    config=source['configuration']
    tasks=[(record,max(config['time_windows']),config['max_distance_km']) for record in sources]
    observed={}
    for index,table in enumerate(source_tables(tasks,args.workers,reader=read_surface),1):
        for key,token in table.itertuples(index=False,name=None):
            if key in requested:
                observed.setdefault(key,set()).add(token)
        if index%100==0 or index==len(tasks):
            print(f'Surface [{index}/{len(tasks)}]: {len(observed):,} observations checked',flush=True)
    lookup=classify_codes(observed,requested)
    lookup.to_csv(args.output_dir/'surface_observations.csv.gz',index=False)
    print(lookup.groupby(['surface_class','surface_status']).size().to_string(),flush=True)
    labels=lookup.set_index('atms_observation_id').surface_class
    statuses=lookup.set_index('atms_observation_id').surface_status
    columns=['atms_observation_id','max_abs_time_minutes','cpr_mean_1000m_mm_h',
             'noaa_sfr_mm_h','noaa_quality_eligible',*[f'era5_{name}_mean_mm_h' for name in ('sf','csf','lsf')]]
    scores={name:{} for name in SURFACES.values()}
    counts={}
    rows_read=0
    for table in pd.read_csv(args.input_dir/'fov_samples.csv.gz',usecols=columns,
                             dtype={column:float for column in columns if column!='atms_observation_id'},
                             chunksize=args.chunk_rows):
        table['surface_class']=table.atms_observation_id.map(labels)
        table['surface_status']=table.atms_observation_id.map(statuses)
        if table.surface_class.isna().any():
            raise ValueError('unmapped ATMS observation identity')
        for (window,name,status),group in table.groupby(['max_abs_time_minutes','surface_class','surface_status']):
            key=(window,name,status)
            counter=counts.setdefault(key,dict(fov_pass_records=0,valid_cpr_records=0))
            counter['fov_pass_records']+=len(group)
            counter['valid_cpr_records']+=int(np.isfinite(group.cpr_mean_1000m_mm_h).sum())
            if name in scores:
                update_scores(scores[name],group,float(window),[args.snow_threshold])
        # Retain explicit N=0 metric rows when a surface/window has no matches.
        for name in scores:
            for window in config['time_windows']:
                update_scores(scores[name],table.iloc[:0],window,[args.snow_threshold])
        rows_read+=len(table)
        print(f'Evaluated {rows_read:,} FOV/window records',flush=True)
    count_rows=[dict(max_abs_time_minutes=key[0],surface_class=key[1],surface_status=key[2],**value)
                for key,value in sorted(counts.items())]
    counts_table=pd.DataFrame(count_rows)
    for record in source['windows']:
        actual=counts_table.loc[counts_table.max_abs_time_minutes==record['max_abs_time_minutes'],'fov_pass_records'].sum()
        if actual!=record['fov_pass_records']:
            raise ValueError('surface partitions do not conserve source FOV/pass counts')
    counts_table.to_csv(args.output_dir/'surface_counts.csv',index=False)
    all_rows=[]
    summary={**source,'source_fov_directory':str(args.input_dir.resolve()),
             'source_fov_summary_sha256':hashlib.sha256(summary_path.read_bytes()).hexdigest(),
             'snow_threshold_mm_h':args.snow_threshold,
             'surface_definition':'Native ATMS Sfc_type: 0 ocean, 1 land, 2 coast; definitions verified per source file. '
             'Each repeated observation must agree; no CPR mode, geographic mask, or reassignment. '
             'Missing, unexpected and conflicting codes are audited and excluded from stratified metrics.',
             'conditional_definition':'Both-snow quantitative subset uses CPR and product rates strictly above threshold, '
             'separately for each product. All-valid categorical events use >= threshold. '
             'No intensity cap; original FOV means and validity masks are unchanged.',
             'applicability_caveat':'Native ocean/land/coast labels do not establish ocean retrieval applicability '
             'or distinguish inland lakes or sea ice. These are descriptive stratified scores, not validation of ocean retrieval support.',
             'surface_counts_unique_observations':lookup.groupby('surface_class').size().to_dict(),
             'surface_status_counts_unique_observations':lookup.groupby('surface_status').size().to_dict(),
             'recalculation_configuration':{'workers':args.workers,'chunk_rows':args.chunk_rows,'rows_read':rows_read}}
    for code,name in SURFACES.items():
        output=args.output_dir/name
        output.mkdir()
        rows=[dict(surface_code=code,surface_class=name,product=key[1],max_abs_time_minutes=key[2],
                   sample=key[3],subset=key[4],snow_threshold_mm_h=key[0],**score.result())
              for key,score in sorted(scores[name].items())]
        all_rows.extend(rows)
        pd.DataFrame(rows).to_csv(output/'metrics.csv',index=False)
        (output/'summary.json').write_text(json.dumps({**summary,'surface_selection':dict(code=code,name=name)},indent=2)+'\n')
        if args.reports:
            for sample,subset in [('common_total','all_valid'),('pairwise','both_snow')]:
                report_run(report_parser().parse_args(['--input-dir',str(output),'--sample',sample,'--subset',subset]))
    pd.DataFrame(all_rows).to_csv(args.output_dir/'metrics_by_surface.csv',index=False)
    (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(f'Surface-stratified evaluation complete: {args.output_dir}',flush=True)
    return 0


def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01_fov'))
    p.add_argument('--output-dir',type=Path,default=Path('statistics_outputs/2026/01_fov/by_surface'))
    p.add_argument('--workers',type=int,default=24,choices=range(1,25))
    p.add_argument('--chunk-rows',type=int,default=100000)
    p.add_argument('--snow-threshold',type=float,default=.01)
    p.add_argument('--reports',action='store_true')
    return p


if __name__=='__main__':
    args=parser().parse_args()
    if args.chunk_rows<1 or not np.isfinite(args.snow_threshold) or args.snow_threshold<=0:
        raise SystemExit('ERROR: positive finite threshold and positive chunk size required')
    raise SystemExit(run(args))
