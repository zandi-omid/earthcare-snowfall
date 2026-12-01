"""Recalculate conditional metrics from completed FOV means without re-aggregation."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from earthcare_snowfall.evaluate_atms_fov import update_scores


def run(args):
    summary_path=args.input_dir/'summary.json'
    source=json.loads(summary_path.read_text())
    if source.get('complete') is not True or source.get('statistical_unit')!='ATMS FOV / CPR-pass encounter':
        raise ValueError('completed FOV/pass evaluation required')
    args.output_dir.mkdir(parents=True,exist_ok=True)
    if any(args.output_dir.iterdir()):
        raise ValueError('output directory must be empty')
    columns=['max_abs_time_minutes','cpr_mean_1000m_mm_h','noaa_sfr_mm_h',
             'noaa_quality_eligible',*[f'era5_{name}_mean_mm_h' for name in ('sf','csf','lsf')]]
    accumulators={}
    rows_read=0
    for table in pd.read_csv(args.input_dir/'fov_samples.csv.gz',usecols=columns,
                             dtype={column:float for column in columns},chunksize=args.chunk_rows):
        for window,group in table.groupby('max_abs_time_minutes'):
            update_scores(accumulators,group,float(window),[args.snow_threshold])
        rows_read+=len(table)
        print(f'Read {rows_read:,} saved FOV/window records',flush=True)
    rows=[dict(product=key[1],max_abs_time_minutes=key[2],sample=key[3],subset=key[4],
               snow_threshold_mm_h=key[0],**score.result())
          for key,score in sorted(accumulators.items()) if key[4]=='both_snow']
    if not rows:
        raise ValueError('no saved FOV records found')
    pd.DataFrame(rows).to_csv(args.output_dir/'metrics.csv',index=False)
    summary={**source,'snow_threshold_mm_h':args.snow_threshold,
             'source_fov_directory':str(args.input_dir.resolve()),
             'source_fov_summary_sha256':hashlib.sha256(summary_path.read_bytes()).hexdigest(),
             'conditional_definition':'Pairwise finite screened CPR FOV mean and product rate each '
             f'strictly > {args.snow_threshold:g} mm/h. NOAA must also pass saved quality screening. '
             'No intensity cap; separate product samples; no new aggregation or matching. '
             'Categorical detection skill is not evaluated on this hit-only subset.',
             'recalculation_configuration':{'chunk_rows':args.chunk_rows,'rows_read':rows_read}}
    (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(f'Conditional metrics written to {args.output_dir}',flush=True)
    return 0


def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01_fov'))
    p.add_argument('--output-dir',type=Path,default=Path('statistics_outputs/2026/01_fov/threshold_0p01_both_snow'))
    p.add_argument('--snow-threshold',type=float,default=.01)
    p.add_argument('--chunk-rows',type=int,default=100000)
    return p


if __name__=='__main__':
    import math
    args=parser().parse_args()
    if args.chunk_rows<1 or not math.isfinite(args.snow_threshold) or args.snow_threshold<=0:
        raise SystemExit('ERROR: positive finite threshold and positive chunk size required')
    raise SystemExit(run(args))
