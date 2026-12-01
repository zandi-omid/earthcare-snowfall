"""Validate nearest-assignment CPR averaging on individual saved frame files."""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

from earthcare_snowfall.analyze_collocated_sfr import profile_table
from earthcare_snowfall.evaluate_atms_fov import aggregation_sql, screen_fovs
from earthcare_snowfall.plot_earthcare_atms_scene import collocation_segments, draw_collocation_shading, profile_limits


def display(values, scale):
    values=np.asarray(values,dtype=float)
    return np.where(np.isfinite(values)&(values>=(.01 if scale=='log' else 0)),values,np.nan)


def preview(path, directory, window=60, minimum_fraction=.5, scale='log',
            comparison_suffix='fov_average_comparison',full_frame=False):
    profiles,audit=profile_table(path)
    with netCDF4.Dataset(path) as dataset:
        record=json.loads(dataset.manifest_record)
        config=json.loads(dataset.processing_configuration)
        configured_window=config.get('max_abs_time_difference_minutes',60)
        if window>configured_window:
            raise ValueError('cannot expand the time window without recomputing matches')
        frame=record['frame']
    # This preview intentionally groups only the profiles in the selected frame.
    with sqlite3.connect(':memory:') as connection:
        profiles.to_sql('samples',connection,index=False)
        import pandas as pd
        table=pd.read_sql_query(aggregation_sql(),connection,params=(window*60,25))
    if table.empty:
        raise ValueError(f'{frame}: no existing nearest assignments in the requested window')
    table=screen_fovs(table,1,minimum_fraction)
    mask=((profiles.match_status==0)&(profiles.in_analysis_period==1)&(profiles.conflict==0)
          &(profiles.absolute_dt_seconds<=window*60)&(profiles.distance_km<=25)).to_numpy()
    # Preserve all native positions. Means repeat for display only, not evaluation weighting.
    lookup=table.set_index(['atms_observation_id','baseline','cpr_orbit'])
    keys=list(zip(profiles.atms_observation_id,profiles.baseline,profiles.frame.str[:5]))
    def broadcast(name):
        return np.array([lookup.loc[key,name] if accepted else np.nan
                         for key,accepted in zip(keys,mask)],dtype=float)
    profiles['fov_mean_cpr_1000m_mm_h']=broadcast('cpr_mean_1000m_mm_h')
    profiles['fov_assigned_count']=broadcast('assigned_profile_count')
    profiles['fov_valid_count']=broadcast('valid_profile_count')
    profiles['fov_valid_fraction']=broadcast('valid_profile_fraction')
    profiles['included_in_preview_assignment']=mask
    x=np.arange(len(profiles))
    raw=np.where(mask&(profiles.validity_status==1),profiles.cpr_1000m_sfr_mm_h,np.nan)
    noaa=np.where(mask&profiles.noaa_quality_eligible,profiles.noaa_sfr_mm_h,np.nan)
    era5=broadcast('era5_sf_mean_mm_h')
    fig,(axis,counts)=plt.subplots(2,1,figsize=(14,8),sharex=True,constrained_layout=True,
                                  gridspec_kw={'height_ratios':[4,1]})
    axis.plot(x,display(raw,scale),'.',color='#666666',markersize=2,alpha=.45,
              label='Individual CPR 1000 m AGL',zorder=2)
    axis.plot(x,display(profiles.fov_mean_cpr_1000m_mm_h,scale),color='#0072b2',linewidth=2.1,
              label='CPR 1000 m AGL mean per assigned ATMS FOV',zorder=4)
    axis.plot(x,display(noaa,scale),color='#d62728',linewidth=1.6,label='ATMS SFR',zorder=5)
    axis.plot(x,display(era5,scale),color='#171717',linewidth=1.7,linestyle='--',
              label='ERA5 mean over the same CPR profiles',zorder=3)
    axis.set_yscale(scale)
    if scale=='log':
        axis.set_ylim(bottom=.01)
    else:
        axis.set_ylim(bottom=0)
    axis.set_ylabel('Liquid-equivalent SFR (mm/h)',fontsize=15)
    axis.legend(loc='lower left',bbox_to_anchor=(0,1.02),ncol=2,frameon=False,fontsize=12)
    axis.grid(axis='y',alpha=.25)
    draw_collocation_shading(axis,collocation_segments(mask))
    counts.step(x,profiles.fov_assigned_count,where='mid',color='#777777',linestyle='--',label='Assigned CPR')
    counts.step(x,profiles.fov_valid_count,where='mid',color='#0072b2',label='Valid CPR')
    counts.set_ylabel('CPR count\nper FOV',fontsize=12)
    counts.set_xlabel('Native EarthCARE profile index',fontsize=15)
    counts.legend(loc='lower left',bbox_to_anchor=(0,1.02),ncol=2,frameon=False,fontsize=10)
    counts.set_ylim(bottom=0)
    counts.set_xlim(*profile_limits(mask,full_frame))
    for panel in (axis,counts):
        panel.tick_params(labelsize=12)
    output=Path(directory)/frame
    output.mkdir(parents=True,exist_ok=True)
    table.to_csv(output/f'{frame}_fov_averages.csv',index=False)
    profiles.to_csv(output/f'{frame}_fov_members.csv.gz',index=False)
    figure_path=output/f'{frame}_{comparison_suffix}.png'
    fig.savefig(figure_path,dpi=160,bbox_inches='tight')
    plt.close(fig)
    valid=np.isfinite(table.cpr_mean_1000m_mm_h)
    report=dict(source_scene=str(Path(path).resolve()),source_processing_digest=audit['processing_digest'],
                source_bytes=Path(path).stat().st_size,
                fixed_height=audit['fixed_height'],max_abs_time_minutes=window,max_distance_km=25,
                minimum_valid_fraction=minimum_fraction,assigned_cpr_profiles=int(mask.sum()),
                valid_cpr_profiles=int(np.isfinite(raw).sum()),assigned_atms_fovs=len(table),
                valid_cpr_fov_means=int(valid.sum()),valid_zero_fov_means=int((table.cpr_mean_1000m_mm_h==0).sum()),
                unavailable_fov_means=int((~valid).sum()),
                assigned_profiles_per_fov_median=float(table.assigned_profile_count.median()),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                scope='Frame-only diagnostic. A FOV straddling frame boundaries has only this frame members here. '
                'The monthly evaluate_atms_fov.py instead combines frames from the same CPR pass.',
                definition='Arithmetic mean over screened valid CPR at 1000 m AGL, including zeros; '
                'missing/excluded profiles omitted, not set to zero. Existing nearest-center assignments only, '
                'not verified physical footprint containment; coverage is valid/assigned profiles, NOT area coverage.',
                snowy_profile_fractions='CSV contains rate-based snowy/nonsnowy counts and fractions at 0.01 and 0.1 mm/h; '
                'denominator is valid CPR profiles, not all assigned profiles. Missing/excluded fraction is separate. '
                'These are not AC-TC class fractions or physical area fractions. Current screening does not reject all low-confidence codes.',
                display='No spatial interpolation or running-average smoothing. FOV means broadcast to assigned '
                'CPR positions for display only. Log mode omits rates below 0.01, including zeros, from drawing '
                'but not from arithmetic averaging or CSV output.')
    (output/f'{frame}_fov_average_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:report[key] for key in ['assigned_cpr_profiles','valid_cpr_profiles',
          'assigned_atms_fovs','valid_cpr_fov_means','valid_zero_fov_means',
          'unavailable_fov_means','assigned_profiles_per_fov_median']}),flush=True)
    print(figure_path,flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scenes',type=Path,nargs='+')
    parser.add_argument('--output-dir',type=Path,default=Path('scene_figures/fov_average_validation'))
    parser.add_argument('--max-time-minutes',type=float,default=60)
    parser.add_argument('--min-valid-fraction',type=float,default=.5)
    parser.add_argument('--yscale',choices=['linear','log'],default='log')
    args=parser.parse_args()
    if (not np.isfinite(args.max_time_minutes) or args.max_time_minutes<0
            or not np.isfinite(args.min_valid_fraction) or not 0<=args.min_valid_fraction<=1):
        parser.error('invalid time/coverage limit')
    failed=False
    for path in args.scenes:
        try:
            preview(path,args.output_dir,args.max_time_minutes,args.min_valid_fraction,args.yscale)
        except (OSError,ValueError,KeyError) as error:
            print(f'FAILED {path}: {error}',flush=True)
            failed=True
    raise SystemExit(int(failed))
