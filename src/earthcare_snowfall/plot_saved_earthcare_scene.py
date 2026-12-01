#!/usr/bin/env python3
"""Select one saved collocation scene and plot it, without recomputing matches."""

import argparse
import json
from pathlib import Path
import random

import netCDF4
import h5py
import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import decoded
from earthcare_snowfall.plot_earthcare_atms_scene import quicklook, plot_sfr_comparison, fixed_height_rates
from earthcare_snowfall.plot_earthcare_classification import plot
from earthcare_snowfall.scene_naming import frame_id, resolve_scene_path, header_attribute


def cpr_scene_summary(path,fixed_height_file=None):
    """Mean screened 1000 m SFR over matched, in-period profiles, including zeros."""
    with netCDF4.Dataset(path) as dataset:
        targets,rates,configuration=fixed_height_rates(dataset,fixed_height_file)
        index=np.flatnonzero(np.isclose(targets,1000,rtol=0,atol=1e-6))
        if len(index)!=1:
            raise ValueError('scene requires exactly one 1000 m AGL target')
        match=dataset.groups['MATCH']
        matched=decoded(match['status'])==0
        if 'in_analysis_period' in match.variables:
            matched &= decoded(match['in_analysis_period'])==1
        values=rates[:,int(index[0])]
        valid=matched & np.isfinite(values) & (values>=0)
        return dict(mean_cpr_1000m_mm_h=float(values[valid].mean()) if valid.any() else None,
                    matched_profiles=int(matched.sum()),valid_cpr_profiles=int(valid.sum()),
                    valid_zero_profiles=int((valid & (values==0)).sum()),
                    valid_fraction=float(valid.sum()/matched.sum()) if matched.any() else 0,
                    fixed_height_configuration=configuration)


def select_scenes(directory,frame=None,seed=None,count=1,min_cpr_mean=None,fixed_height_file=None):
    candidates={}
    for path in sorted(Path(directory).rglob('*.nc')):
        if frame and frame not in path.name:
            continue
        try:
            with h5py.File(path,'r') as ds:
                if header_attribute(ds,'complete',0)!=1 or 'ANALYSIS_CLASSIFICATION' not in ds:
                    continue
                if header_attribute(ds,'classification_extension_complete',0)!=1:
                    continue
                record=json.loads(header_attribute(ds,'manifest_record'))
                identifier=record['frame']
                if frame and identifier!=frame:
                    continue
                if not frame and int(header_attribute(ds,'matched_profiles'))==0:
                    continue
                # Prefer integrated outputs, then newest product, one version per frame.
                rank=(int('ERA5' in ds),int(header_attribute(ds,'analysis_classification_complete',0)),
                      header_attribute(ds,'creation_time_utc',''),path.stat().st_mtime_ns,str(path))
                if identifier not in candidates or rank>candidates[identifier][0]:
                    candidates[identifier]=(rank,path)
        except (OSError,ValueError,KeyError,AttributeError):
            continue
    if not candidates:
        raise ValueError('no completed classified scene found'+(f' for {frame}' if frame else ' with matched profiles'))
    identifiers=sorted(candidates)
    random.Random(seed).shuffle(identifiers)
    selected=[]
    for identifier in identifiers:
        path=candidates[identifier][1]
        summary=None
        if min_cpr_mean is not None:
            summary=cpr_scene_summary(path,fixed_height_file)
            mean=summary['mean_cpr_1000m_mm_h']
            accepted=mean is not None and mean>min_cpr_mean
            print(f"SCREEN {identifier}: mean={mean} mm/h; valid={summary['valid_cpr_profiles']}/"
                  f"{summary['matched_profiles']}; {'accepted' if accepted else 'excluded'}",flush=True)
            if not accepted:
                continue
        selected.append((identifier,path,summary))
        if len(selected)==count:
            return selected
    raise ValueError(f'only {len(selected)} qualifying scenes found; requested {count}; '
                     f'CPR 1000 m mean must be strictly greater than {min_cpr_mean} mm/h')


def select_scene(directory,frame=None,seed=None):
    identifier,path,_=select_scenes(directory,frame,seed)[0]
    return identifier,path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=Path('collocation_datasets'))
    selection=parser.add_mutually_exclusive_group()
    selection.add_argument('--frame','--orbit',dest='frame',help='orbit/frame identifier, e.g. 09078B')
    selection.add_argument('--random',action='store_true',help='random scene (also the default)')
    selection.add_argument('--scene',type=Path,help='plot an exact saved version')
    parser.add_argument('--seed',type=int)
    parser.add_argument('--count',type=int,default=1,help='number of distinct randomly selected scenes')
    parser.add_argument('--min-cpr-1000m-mean',type=float,
                        help='require matched-profile mean screened CPR 1000 m SFR strictly above this mm/h value; valid zeros included')
    parser.add_argument('--output-dir',type=Path,default=Path('scene_figures'))
    parser.add_argument('--classification-mode',choices=['overview','detailed','snow-focused'],default='overview')
    parser.add_argument('--sfr-color-cap',type=float,default=10)
    parser.add_argument('--fixed-height-file',type=Path,help='use estimates from an explicit fixed-height extraction')
    parser.add_argument('--sfr-only',action='store_true',help='plot only the ATMS/CPR fixed-height comparison')
    parser.add_argument('--temperature',action='store_true',help='add the full native-column X-MET temperature curtain')
    parser.add_argument('--fov-average',action='store_true',help='use assigned-FOV averaged CPR at 1000 m for the SFR comparison')
    parser.add_argument('--min-fov-valid-fraction',type=float,default=.5,
                        help='minimum valid/assigned CPR fraction for FOV means (default 0.5)')
    parser.add_argument('--full-frame',action='store_true',help='show the full native frame instead of zooming to the matched span')
    parser.add_argument('--compact-map',action='store_true',help='horizontal map colorbar, left latitude labels and wrapped times')
    parser.add_argument('--mean-min-coverage',type=float,default=0.0,
                        help='minimum usable thickness fraction for vertical means (0-1; default any valid thickness)')
    args=parser.parse_args()
    if args.count<1 or (args.count!=1 and (args.frame or args.scene)):
        parser.error('--count must be positive and must be 1 with --frame or --scene')
    if args.min_cpr_1000m_mean is not None and (not np.isfinite(args.min_cpr_1000m_mean) or args.min_cpr_1000m_mean<0):
        parser.error('--min-cpr-1000m-mean must be finite and nonnegative')
    if args.fixed_height_file and args.count!=1:
        parser.error('an explicit fixed-height file can only be used with one scene')
    if args.fov_average and args.fixed_height_file:
        parser.error('--fov-average uses the scene stored 1000 m extraction, not an external fixed-height file')
    if not np.isfinite(args.min_fov_valid_fraction) or not 0<=args.min_fov_valid_fraction<=1:
        parser.error('--min-fov-valid-fraction must lie between 0 and 1')
    try:
        if args.scene:
            path=resolve_scene_path(args.scene)
            with netCDF4.Dataset(path) as dataset:
                if getattr(dataset,'complete',0)!=1:
                    raise ValueError('scene is not complete')
                frame=frame_id(dataset)
            summary=cpr_scene_summary(path,args.fixed_height_file) if args.min_cpr_1000m_mean is not None else None
            if summary is not None and (summary['mean_cpr_1000m_mm_h'] is None or
                                        summary['mean_cpr_1000m_mm_h']<=args.min_cpr_1000m_mean):
                raise ValueError(f'specified scene does not exceed the threshold: {summary}')
            selected=[(frame,path,summary)]
        else:
            selected=select_scenes(args.input_dir,args.frame,args.seed,args.count,
                                   args.min_cpr_1000m_mean,args.fixed_height_file)
        for frame,path,summary in selected:
            output=args.output_dir/frame
            print(f'Selected {frame}: {path}',flush=True)
            if args.sfr_only:
                if args.fov_average:
                    figures=[]
                else:
                    with netCDF4.Dataset(path) as dataset:
                        figures=[plot_sfr_comparison(dataset,path,output,args.fixed_height_file,args.mean_min_coverage,args.full_frame)]
            else:
                figures=quicklook(path,output,args.sfr_color_cap,args.fixed_height_file,args.mean_min_coverage,
                                  args.full_frame,include_comparison=not args.fov_average,
                                  compact_map=args.compact_map)+plot(path,args.classification_mode,output,args.full_frame)
            if args.fov_average:
                from earthcare_snowfall.preview_atms_fov_average import preview
                preview(path,args.output_dir,minimum_fraction=args.min_fov_valid_fraction,
                        comparison_suffix='sfr_comparison',full_frame=args.full_frame)
                figures.append(output/f'{frame}_sfr_comparison.png')
            if args.temperature:
                from earthcare_snowfall.plot_temperature_curtain import plot_temperature
                figures.append(plot_temperature(path,output,args.full_frame))
            if summary is not None:
                audit=dict(source_scene=str(path.resolve()),selection_seed=args.seed,
                           strict_mean_threshold_mm_h=args.min_cpr_1000m_mean,
                           interpretation='plot selection only; valid zeros included; missing excluded; no NOAA snow/quality filter in this CPR-only mean',
                           **summary)
                (output/'scene_selection.json').write_text(json.dumps(audit,indent=2)+'\n')
            for figure in figures:
                print(figure,flush=True)
    except (OSError,ValueError,KeyError) as exc:
        parser.exit(1,f'ERROR: {exc}\n')


if __name__=='__main__':
    main()
