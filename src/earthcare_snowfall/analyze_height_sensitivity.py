"""Fixed-AGL CPR/FOV height sensitivity using existing individual-profile matches."""
import argparse
from collections import Counter,defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re
import time

import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.analyze_collocated_sfr import Scores
from earthcare_snowfall.earthcare_atms_pipeline import decoded
from earthcare_snowfall.earthcare_fixed_height import extract,write_group
from earthcare_snowfall.inspect_ac_tc import parse_definition
from earthcare_snowfall.plot_atms_collocation_coverage import source_tables


POLICIES=('baseline','high_moderate')
SUPPORTS=('height_specific','common_fovs','common_profiles')


def height_name(height):
    return f'h{height:g}'.replace('.','p')


def strict_confidence(fields,audit):
    definitions=parse_definition(audit['source_attributes']['ac_tc_quality_code'].get('definition'))
    accepted=[code for code,meaning in definitions.items()
              if meaning.lower().startswith(('high confidence','moderate confidence'))]
    if not accepted:
        raise ValueError('no verified high/moderate AC-TC confidence codes')
    return np.isin(fields['ac_tc_quality_code'],accepted),accepted


def aggregate_heights(profiles,heights,windows,minimum_profiles,minimum_fraction,policies):
    tables=[]
    keys=['atms_observation_id','baseline','cpr_orbit']
    for window in windows:
        selected=profiles.loc[profiles.absolute_dt_seconds<=window*60].copy()
        if selected.empty:
            continue
        grouped=selected.groupby(keys,sort=False)
        invariants=grouped[['noaa_sfr_mm_h','noaa_quality_eligible']].nunique(dropna=False)
        if (invariants>1).any().any():
            raise ValueError('repeated native ATMS observations disagree within a FOV/pass')
        base=grouped.size().rename('assigned_profile_count').to_frame()
        base['noaa_sfr_mm_h']=grouped.noaa_sfr_mm_h.first()
        base['noaa_quality_eligible']=grouped.noaa_quality_eligible.first()
        base['max_abs_time_minutes']=window
        for policy in policies:
            valid=np.column_stack([selected[f'{height_name(h)}_{policy}_valid'] for h in heights]).astype(bool)
            for members in ('height_specific','common_profiles'):
                masks=valid if members=='height_specific' else np.broadcast_to(valid.all(axis=1)[:,None],valid.shape)
                working=selected[keys].copy()
                for index,height in enumerate(heights):
                    tag=height_name(height)
                    mask=masks[:,index]
                    rate=selected[tag+'_native_rate'].to_numpy(float)
                    era5=selected.era5_sf_mm_h.to_numpy(float)
                    era_ok=mask&(selected.era5_sampling_status.to_numpy()==0)&np.isfinite(era5)&(era5>=0)
                    working[tag+'_valid_n']=mask.astype(int)
                    working[tag+'_zero_n']=(mask&(rate==0)).astype(int)
                    working[tag+'_rate']=np.where(mask,rate,np.nan)
                    working[tag+'_era5']=np.where(era_ok,era5,np.nan)
                    working[tag+'_era5_n']=era_ok.astype(int)
                    working[tag+'_actual']=np.where(mask,selected[tag+'_actual'],np.nan)
                group=working.groupby(keys,sort=False)
                result=base.copy()
                for height in heights:
                    tag=height_name(height)
                    n=group[tag+'_valid_n'].sum()
                    enough=(n>=minimum_profiles)&(n/result.assigned_profile_count>=minimum_fraction)
                    result[tag+'_valid_n']=n
                    result[tag+'_valid_fraction']=n/result.assigned_profile_count
                    result[tag+'_zero_n']=group[tag+'_zero_n'].sum()
                    result[tag+'_cpr']=group[tag+'_rate'].mean().where(enough)
                    result[tag+'_era5']=group[tag+'_era5'].mean().where(enough&(group[tag+'_era5_n'].sum()==n))
                    result[tag+'_height_min']=group[tag+'_actual'].min()
                    result[tag+'_height_max']=group[tag+'_actual'].max()
                result['confidence_policy']=policy
                result['member_support']=members
                tables.append(result.reset_index())
    return tables


def orbit_result(task):
    orbit,records,configuration,output_dir=task
    heights=configuration['heights']
    profiles=[]
    reasons=Counter()
    codes=Counter()
    frame_audits=[]
    for record in records:
        path=Path(record['path'])
        stat=path.stat()
        if (stat.st_size,stat.st_mtime_ns)!=(record['bytes'],record['mtime_ns']):
            raise ValueError(f'source changed: {path}')
        with netCDF4.Dataset(path) as dataset:
            manifest=json.loads(dataset.manifest_record)
            if manifest['frame'][:5]!=orbit:
                raise ValueError(f'frame/orbit identity mismatch: {path}')
            match=dataset['MATCH']
            eligible=(decoded(match['status'])==0)&(decoded(match['in_analysis_period'])==1)
            eligible &= decoded(match['distance_km'])<=configuration['max_distance_km']
            eligible &= decoded(match['absolute_time_difference_seconds'])<=max(configuration['windows'])*60
            if not eligible.any():
                continue
            fields,audit=extract(dataset,dict(target_heights_m=heights,tolerance_m=configuration['tolerance_m'],
                                             acm_quality_codes=[0]))
            if not audit['datum']['verified']:
                raise ValueError(f'AGL datum unresolved: {path}')
            confidence,accepted=strict_confidence(fields,audit)
            baseline=fields['validity_status'].astype(bool)
            strict=baseline&confidence
            fields['high_moderate_confidence_valid']=confidence.astype('i1')
            fields['high_moderate_validity_status']=strict.astype('i1')
            fields['high_moderate_snowfall_rate']=np.where(strict,fields['native_snowfall_rate'],np.nan)
            fields['high_moderate_validity_reason']=np.where(baseline&~confidence,
                       'low_or_unresolved_ac_tc_confidence',fields['validity_reason']).astype(object)
            audit['high_moderate_confidence_policy']=dict(accepted_codes=accepted,
                definition='Supplemental conservative confidence subset; low-confidence observations are not declared inherently unusable.')
            destination=Path(output_dir)/'selected_heights'/manifest['baseline']/(path.stem+'_heights.nc')
            destination.parent.mkdir(parents=True,exist_ok=True)
            partial=destination.with_suffix('.nc.part')
            with netCDF4.Dataset(partial,'w') as target:
                target.source_scene=str(path.resolve())
                target.processing_digest=dataset.processing_digest
                target.manifest_record=dataset.manifest_record
                write_group(target,fields,audit)
                target['ANALYSIS_FIXED_HEIGHT/high_moderate_snowfall_rate'].units='mm h-1'
                target.complete=1
            with netCDF4.Dataset(partial) as check:
                np.testing.assert_allclose(check['ANALYSIS_FIXED_HEIGHT/snowfall_rate'][:].filled(np.nan),
                                           fields['snowfall_rate'],equal_nan=True)
                np.testing.assert_array_equal(check['ANALYSIS_FIXED_HEIGHT/selected_bin_index'][:],fields['selected_bin_index'])
            partial.replace(destination)
            acm,tc,atms,era5=dataset['ACM_CAP_2B'],dataset['AC__TC__2B'],dataset['ATMS'],dataset['ERA5']
            if atms['SFR_decoded'].units!='mm h-1' or era5['sf_mm_hr'].units!='mm h-1':
                raise ValueError('unverified NOAA/ERA5 rate units')
            quality=np.isin(decoded(atms['dqf']),configuration['noaa_dqf_codes'])
            quality &= np.isin(decoded(atms['SD_code']),configuration['noaa_sd_codes'])
            table=pd.DataFrame(dict(profile_key=np.asarray(match['earthcare_profile_key'][:],dtype=str)[eligible],
                 atms_observation_id=np.asarray(atms['observation_id'][:],dtype=str)[eligible],
                 baseline=manifest['baseline'],cpr_orbit=orbit,
                 absolute_dt_seconds=decoded(match['absolute_time_difference_seconds'])[eligible],
                 noaa_sfr_mm_h=decoded(atms['SFR_decoded'])[eligible],noaa_quality_eligible=quality[eligible].astype(int),
                 era5_sf_mm_h=decoded(era5['sf_mm_hr'])[eligible],era5_sampling_status=decoded(era5['sampling_status'])[eligible]))
            if (table.atms_observation_id=='').any():
                raise ValueError('eligible CPR profile has no ATMS observation identity')
            for index,height in enumerate(heights):
                tag=height_name(height)
                table[tag+'_native_rate']=fields['native_snowfall_rate'][eligible,index]
                table[tag+'_actual']=fields['selected_height_agl_m'][eligible,index]
                table[tag+'_baseline_valid']=baseline[eligible,index]
                table[tag+'_high_moderate_valid']=strict[eligible,index]
                for policy,mask,reason in [('baseline',baseline,fields['validity_reason']),
                    ('high_moderate',strict,fields['high_moderate_validity_reason'])]:
                    for value,count in zip(*np.unique(reason[eligible,index].astype(str),return_counts=True)):
                        reasons[(policy,height,value)]+=int(count)
                    for field in ('acm_quality_code','ac_tc_classification','ac_tc_quality_code'):
                        values=fields[field][eligible,index]
                        valid=mask[eligible,index]
                        for stage,subset in [('before',np.ones(len(values),bool)),('after',valid)]:
                            for value,count in zip(*np.unique(values[subset],return_counts=True)):
                                codes[(policy,height,field,stage,str(value))]+=int(count)
            profiles.append(table)
            frame_audits.append(dict(source_scene=str(path),selected_file=str(destination),
                  baseline=manifest['baseline'],datum=audit['datum'],processor_headers=audit['processor_headers'],
                  spacing_m=audit['vertical_spacing_m_min_median_max'],high_moderate_confidence_codes=accepted,
                  classification_definitions=audit['source_attributes']['ac_tc_classification'].get('definition'),
                  confidence_definitions=audit['source_attributes']['ac_tc_quality_code'].get('definition')))
    if not profiles:
        return orbit,[],reasons,codes,frame_audits
    table=pd.concat(profiles,ignore_index=True)
    if table.profile_key.duplicated().any():
        raise ValueError(f'duplicate CPR profiles in orbit {orbit}; explicit deduplication required')
    result=aggregate_heights(table,heights,configuration['windows'],configuration['min_valid_profiles'],
                             configuration['min_valid_fraction'],configuration['policies'])
    return orbit,result,reasons,codes,frame_audits


def update_height_scores(scores,table,heights,threshold):
    policy=table.confidence_policy.iloc[0]
    members=table.member_support.iloc[0]
    window=float(table.max_abs_time_minutes.iloc[0])
    reference=np.column_stack([table[height_name(h)+'_cpr'] for h in heights]).astype(float)
    era5=np.column_stack([table[height_name(h)+'_era5'] for h in heights]).astype(float)
    noaa=np.broadcast_to(table.noaa_sfr_mm_h.where(table.noaa_quality_eligible==1).to_numpy(float)[:,None],reference.shape)
    finite=lambda a:np.isfinite(a)&(a>=0)
    common=finite(reference)&finite(era5)&finite(noaa)
    supports=('height_specific','common_fovs') if members=='height_specific' else ('common_profiles',)
    for support in supports:
        for surface in ('all','ocean','land','coast'):
            location=np.ones(len(table),bool) if surface=='all' else (table.surface_class==surface).to_numpy()
            for product,values in [('NOAA',noaa),('ERA5_sf',era5)]:
                for sample in ('pairwise','common_total'):
                    eligible=(finite(reference)&finite(values)) if sample=='pairwise' else common.copy()
                    if support!='height_specific':
                        eligible=np.broadcast_to(eligible.all(axis=1)[:,None],eligible.shape).copy()
                    for subset in ('all_valid','both_snow'):
                        if subset=='both_snow' and sample!='pairwise':
                            continue
                        mask=eligible.copy()
                        if subset=='both_snow':
                            snow=(reference>threshold)&(values>threshold)
                            if support!='height_specific':
                                snow=np.broadcast_to(snow.all(axis=1)[:,None],snow.shape)
                            mask &= snow
                        mask &= location[:,None]
                        for index,height in enumerate(heights):
                            key=(policy,support,surface,window,product,sample,subset,height)
                            score=scores.setdefault(key,Scores(threshold))
                            keep=mask[:,index]
                            score.update(reference[keep,index],values[keep,index])


def run(args):
    source_path=args.input_dir/'summary.json'
    source=json.loads(source_path.read_text())
    if source.get('complete') is not True:
        raise ValueError('completed FOV evaluation required')
    profile_path=Path(source['source_database']['path']).parent/'summary.json'
    if hashlib.sha256(profile_path.read_bytes()).hexdigest()!=source['source_profile_summary_sha256']:
        raise ValueError('source profile summary mismatch')
    profile=json.loads(profile_path.read_text())
    if profile['identical_duplicate_profiles'] or profile['conflicting_profiles']:
        raise ValueError('this height workflow requires a source inventory verified free of duplicate/conflicting profiles')
    surface_path=args.input_dir/'by_surface'
    surface_summary=json.loads((surface_path/'summary.json').read_text())
    if surface_summary.get('complete') is not True or surface_summary['source_fov_summary_sha256']!=hashlib.sha256(source_path.read_bytes()).hexdigest():
        raise ValueError('verified surface classification cache mismatch')
    surface=pd.read_csv(surface_path/'surface_observations.csv.gz')
    if surface.atms_observation_id.duplicated().any():
        raise ValueError('duplicate observation identities in surface cache')
    labels=surface.set_index('atms_observation_id').surface_class
    configuration=dict(heights=args.heights,windows=source['configuration']['time_windows'],
        tolerance_m=args.height_tolerance_m,max_distance_km=source['configuration']['max_distance_km'],
        min_valid_profiles=source['configuration']['min_valid_profiles'],
        min_valid_fraction=source['configuration']['min_valid_fraction'],policies=args.confidence_policies,
        noaa_dqf_codes=profile['configuration']['noaa_dqf_codes'],noaa_sd_codes=profile['configuration']['noaa_sd_codes'])
    orbits=defaultdict(list)
    for record in profile['sources']:
        found=re.match(r'^(\d{5})[A-H]_',Path(record['path']).name)
        if not found:
            raise ValueError('source filename lacks verified short frame identity')
        orbit=found[1]
        if not args.orbits or orbit in args.orbits:
            orbits[orbit].append(record)
    if not orbits or (args.orbits and set(args.orbits)!=set(orbits)):
        raise ValueError('requested CPR absolute orbit not found')
    args.output_dir.mkdir(parents=True,exist_ok=True)
    if any(args.output_dir.iterdir()):
        raise ValueError('output directory must be empty')
    tasks=[(orbit,records,configuration,str(args.output_dir)) for orbit,records in sorted(orbits.items())]
    scores={}
    reasons,codes=Counter(),Counter()
    frame_audits=[]
    counts=Counter()
    total=0
    began=time.monotonic()
    progress=args.output_dir/'progress.json'
    progress.write_text(json.dumps(dict(phase='starting',workers=args.workers,total_orbits=len(tasks),
                                       completed_orbits=0,target_heights_m=args.heights),indent=2)+'\n')
    print(f'Height analysis: {len(tasks)} complete orbit groups; {args.workers} workers; '
          f'targets={args.heights} m AGL; tolerance={args.height_tolerance_m:g} m; '
          f'confidence policies={args.confidence_policies}',flush=True)
    with gzip.open(args.output_dir/'fov_height_samples.csv.gz','wt',newline='') as stream:
        first=True
        for completed,(orbit,tables,reason,code,audits) in enumerate(source_tables(tasks,args.workers,reader=orbit_result),1):
            reasons.update(reason)
            codes.update(code)
            frame_audits.extend(audits)
            for table in tables:
                table['surface_class']=table.atms_observation_id.map(labels)
                if table.surface_class.isna().any():
                    raise ValueError('FOV identity missing from verified native surface cache')
                update_height_scores(scores,table,args.heights,args.snow_threshold)
                counts[(table.confidence_policy.iloc[0],table.member_support.iloc[0],float(table.max_abs_time_minutes.iloc[0]))]+=len(table)
                total+=len(table)
                table.to_csv(stream,index=False,header=first)
                first=False
            elapsed=time.monotonic()-began
            state=dict(phase='extraction_and_metrics',completed_orbits=completed,total_orbits=len(tasks),
                       elapsed_minutes=elapsed/60,fov_height_support_records=total)
            partial=progress.with_suffix('.json.part')
            partial.write_text(json.dumps(state,indent=2)+'\n')
            partial.replace(progress)
            print(f'HEIGHT [{completed}/{len(tasks)} {completed/len(tasks):.1%}] orbit={orbit}; '
                  f'elapsed={elapsed/60:.1f} min ETA={elapsed/completed*(len(tasks)-completed)/60:.1f} min',flush=True)
    for policy in args.confidence_policies:
        for members in ('height_specific','common_profiles'):
            for item in source['windows']:
                if not args.orbits and counts[(policy,members,float(item['max_abs_time_minutes']))]!=item['fov_pass_records']:
                    raise ValueError('FOV/pass count differs from original matching inventory')
    rows=[dict(confidence_policy=k[0],sample_support=k[1],surface_class=k[2],max_abs_time_minutes=k[3],
               product=k[4],sample=k[5],subset=k[6],target_height_m=k[7],snow_threshold_mm_h=args.snow_threshold,
               **score.result()) for k,score in sorted(scores.items())]
    metrics=pd.DataFrame(rows)
    metrics.to_csv(args.output_dir/'metrics_by_height.csv',index=False)
    pd.DataFrame([dict(confidence_policy=k[0],target_height_m=k[1],reason=k[2],profile_count=v)
                  for k,v in sorted(reasons.items())]).to_csv(args.output_dir/'profile_rejection_counts.csv',index=False)
    pd.DataFrame([dict(confidence_policy=k[0],target_height_m=k[1],field=k[2],stage=k[3],code=k[4],profile_count=v)
                  for k,v in sorted(codes.items())]).to_csv(args.output_dir/'selected_code_counts.csv',index=False)
    groups=['confidence_policy','sample_support','surface_class','max_abs_time_minutes','product','sample','subset']
    ranks=[]
    for key,group in metrics.groupby(groups):
        for metric,mode in [('cc','max'),('kge_2009','max'),('rmse_mm_h','min'),('mae_mm_h','min'),('pod','max'),('csi','max')]:
            if key[-1]=='both_snow' and metric in ('pod','csi'):
                continue
            eligible=group.loc[np.isfinite(group[metric])]
            if eligible.empty:
                continue
            best=getattr(eligible[metric],mode)()
            ties=eligible.loc[np.isclose(eligible[metric],best,rtol=1e-10,atol=1e-12)]
            ranks.append(dict(zip(groups,key),metric=metric,optimum=mode,value=best,
                              tested_best_heights_m=';'.join(f'{h:g}' for h in ties.target_height_m),
                              n_at_best_heights=';'.join(str(int(n)) for n in ties.n),
                              tied_heights=len(ties)))
    pd.DataFrame(ranks).to_csv(args.output_dir/'best_tested_heights.csv',index=False)
    (args.output_dir/'source_extraction_audits.json').write_text(json.dumps(frame_audits,indent=2)+'\n')
    summary=dict(complete=True,configuration=configuration,workers=args.workers,selected_orbits=args.orbits,
        source_fov_summary_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
        source_profile_summary_sha256=source['source_profile_summary_sha256'],
        surface_cache_sha256=hashlib.sha256((surface_path/'surface_observations.csv.gz').read_bytes()).hexdigest(),
        target_heights_m=args.heights,snow_threshold_mm_h=args.snow_threshold,
        statistical_unit='ATMS FOV / CPR-pass encounter',orbits=len(tasks),extracted_frames=len(frame_audits),
        definition='Geometry-first fixed height; no upward search, interpolation, positive-only averaging or new matching. '
        'Valid zeros preserved. Native rate = kg m-2 s-1 * 3600; ln uncertainty retained only in selected-bin files.',
        confidence_policies='baseline reproduces existing native screening; high_moderate additionally requires verified high/moderate '
        'AC-TC confidence definitions at the selected bin. Low confidence is a sensitivity exclusion, not declared unusable.',
        support_definitions=dict(height_specific='Each height uses its own valid members and FOVs.',
          common_fovs='Height-specific means, restricted to FOVs eligible at ALL heights for each product/sample.',
          common_profiles='Only CPR profiles valid at ALL heights contribute; minimum valid fraction still applies against all assigned '
          'profiles. Same members for all CPR heights and ERA5. Restrict to FOVs eligible at all heights.'),
        both_snow='Pairwise CPR and product means > threshold. In common-support comparisons require this at ALL heights '
        'to preserve identical sample membership; no categorical detection interpretation for this hit-only subset.',
        diagnostics=f'Profile counts refer to geometrically matched in-period profiles within {max(configuration["windows"]):g} min. '
        'Selected-bin NetCDFs retain raw values, quality, classifications, uncertainty, temperatures and geometry. '
        'Source native definitions and processor/baseline caveats preserved in extraction audits.',
        limitations='Tested best agreement, not proven optimal surface height; no confidence intervals or independent validation. '
        'Center-distance assignments are not footprint containment. Surface categories do not establish ocean retrieval applicability.')
    (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    progress.write_text(json.dumps(dict(phase='complete',**{k:v for k,v in state.items() if k!='phase'}),indent=2)+'\n')
    print(f'Height metrics complete: {args.output_dir}',flush=True)
    return 0


def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01_fov'))
    p.add_argument('--output-dir',type=Path,default=Path('statistics_outputs/2026/01_heights'))
    p.add_argument('--heights',type=float,nargs='+',default=[500,750,1000,1250,1500])
    p.add_argument('--height-tolerance-m',type=float,default=60)
    p.add_argument('--confidence-policies',nargs='+',choices=POLICIES,default=list(POLICIES))
    p.add_argument('--snow-threshold',type=float,default=.01)
    p.add_argument('--workers',type=int,choices=range(1,25),default=24)
    p.add_argument('--orbits',nargs='+')
    return p


if __name__=='__main__':
    args=parser().parse_args()
    if (not np.isfinite(args.snow_threshold) or args.snow_threshold<=0 or
        not np.isfinite(args.height_tolerance_m) or args.height_tolerance_m<0 or
        any(not np.isfinite(h) or h<=0 for h in args.heights) or len(set(args.heights))!=len(args.heights)):
        raise SystemExit('ERROR: invalid thresholds or duplicate/nonpositive heights')
    raise SystemExit(run(args))
