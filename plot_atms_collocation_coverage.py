"""Plot exact unique matched ATMS centers and local spherical sampling counts."""
import argparse
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import hashlib
from itertools import islice
import json
import multiprocessing
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm,ListedColormap
import netCDF4
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


EARTH_RADIUS_KM=6371.0088


def count_color_scale(maximum):
    upper=4*int(np.ceil(maximum/4))
    boundaries=np.arange(.5,upper+1,4)
    bands=len(boundaries)-1
    colors=(ListedColormap(['#3b0f70','#0072b2','#e6ab02','#d73027']) if bands==4
            else plt.get_cmap('turbo',bands))
    labels=[f'{int(left+.5)}-{int(right-.5)}' for left,right in zip(boundaries[:-1],boundaries[1:])]
    return colors,BoundaryNorm(boundaries,colors.N),boundaries,labels


def neighborhood_counts(latitude,longitude,radius_km,workers=1):
    if not np.isfinite(radius_km) or not 0<radius_km<=np.pi*EARTH_RADIUS_KM:
        raise ValueError('radius must be positive and no greater than half the Earth circumference')
    lat,lon=np.deg2rad(latitude),np.deg2rad(longitude)
    xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    chord=2*np.sin(radius_km/(2*EARTH_RADIUS_KM))
    return cKDTree(xyz).query_ball_point(xyz,np.nextafter(chord,np.inf),
                                       return_length=True,workers=workers)


def read_centers(task):
    record,window,distance=task
    path=Path(record['path'])
    stat=path.stat()
    if (stat.st_size,stat.st_mtime_ns)!=(record['bytes'],record['mtime_ns']):
        raise ValueError(f'source changed since profile evaluation: {path}')
    with netCDF4.Dataset(path) as dataset:
        atms,match=dataset['ATMS'],dataset['MATCH']
        def read(variable):
            return np.ma.filled(np.ma.asarray(variable[:],dtype=float),np.nan)
        good=(read(match['status'])==0)&(read(match['in_analysis_period'])==1)
        good &= (read(match['absolute_time_difference_seconds'])<=window*60)
        good &= read(match['distance_km'])<=distance
        if not good.any():
            return pd.DataFrame(columns=['atms_observation_id','latitude','longitude'])
        latitude,longitude=read(atms['Latitude']),read(atms['Longitude'])
        ids=np.asarray(atms['observation_id'][:],dtype=str)
        good &= (ids!='')&np.isfinite(latitude)&np.isfinite(longitude)
        good &= (np.abs(latitude)<=90)&(np.abs(longitude)<=180)
        # Reduce repeated CPR assignments before returning coordinates to the parent.
        table=pd.DataFrame(dict(atms_observation_id=ids[good],latitude=latitude[good],longitude=longitude[good]))
        if len(table):
            bounds=table.groupby('atms_observation_id')[['latitude','longitude']].agg(['min','max'])
            for name in ('latitude','longitude'):
                if ((bounds[name]['max']-bounds[name]['min'])>1e-7).any():
                    raise ValueError(f'inconsistent center coordinates within {path}')
        return table.drop_duplicates('atms_observation_id')


def source_tables(tasks,workers,reader=read_centers):
    if workers==1:
        for task in tasks:
            yield reader(task)
        return
    tasks=iter(tasks)
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn')) as pool:
        pending={pool.submit(reader,task) for task in islice(tasks,workers)}
        while pending:
            ready,pending=wait(pending,return_when=FIRST_COMPLETED)
            for future in ready:
                yield future.result()
                task=next(tasks,None)
                if task is not None:
                    pending.add(pool.submit(reader,task))


def map_points(table,output,radius_km,point_size):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    from matplotlib.ticker import FixedLocator
    for colored in (False,True):
        figure=plt.figure(figsize=(16,8.5),layout='constrained')
        axis=figure.add_subplot(projection=ccrs.PlateCarree())
        axis.set_global()
        axis.add_feature(cfeature.OCEAN.with_scale('110m'),facecolor='#d8edf7',zorder=0)
        axis.add_feature(cfeature.LAND.with_scale('110m'),facecolor='#dedede',zorder=0)
        axis.coastlines(resolution='110m',color='#666666',linewidth=.5)
        grid=axis.gridlines(draw_labels=True,linewidth=.4,color='gray',linestyle=':')
        grid.top_labels=False
        grid.right_labels=False
        grid.xlocator=FixedLocator(np.arange(-180,181,30))
        grid.ylocator=FixedLocator(np.arange(-90,91,30))
        grid.xlabel_style={'size':12}
        grid.ylabel_style={'size':12}
        options=dict(s=point_size,linewidths=0,transform=ccrs.PlateCarree(),rasterized=True,zorder=3)
        if colored:
            counts=table.neighbor_observation_count.to_numpy()
            maximum=int(counts.max())
            cmap,norm,boundaries,labels=count_color_scale(maximum)
            image=axis.scatter(table.longitude,table.latitude,c=counts,cmap=cmap,norm=norm,**options)
            bar=figure.colorbar(image,ax=axis,orientation='horizontal',shrink=.65,pad=.06,
                               boundaries=boundaries,ticks=(boundaries[:-1]+boundaries[1:])/2,
                               spacing='uniform',drawedges=True)
            bar.set_label(f'Unique collocated ATMS observations within {radius_km:g} km (including self)',fontsize=13)
            bar.ax.tick_params(labelsize=12)
            bar.set_ticklabels(labels)
        else:
            axis.scatter(table.longitude,table.latitude,color='#12649a',**options)
        name='coverage_local_counts.png' if colored else 'coverage_centers.png'
        figure.savefig(output/name,dpi=180,bbox_inches='tight')
        plt.close(figure)


def run(args):
    summary_path=args.input_dir/'summary.json'
    summary=json.loads(summary_path.read_text())
    if not summary.get('complete') or summary.get('statistical_unit')!='ATMS FOV / CPR-pass encounter':
        raise ValueError('a completed FOV evaluation is required')
    if args.time_window not in summary['configuration']['time_windows']:
        raise ValueError('time window must exist in the saved FOV evaluation')
    profile_summary=Path(summary['source_database']['path']).parent/'summary.json'
    if hashlib.sha256(profile_summary.read_bytes()).hexdigest()!=summary['source_profile_summary_sha256']:
        raise ValueError('source profile summary does not match the FOV evaluation')
    sources=json.loads(profile_summary.read_text())['sources']
    args.output_dir.mkdir(parents=True,exist_ok=True)
    if any(args.output_dir.iterdir()):
        raise ValueError('output directory must be empty')
    observations={}
    records=0
    for chunk in pd.read_csv(args.input_dir/'fov_samples.csv.gz',
                              usecols=['atms_observation_id','max_abs_time_minutes'],chunksize=100000):
        selected=chunk.loc[chunk.max_abs_time_minutes==args.time_window,'atms_observation_id']
        records+=len(selected)
        for key,count in selected.value_counts().items():
            observations[key]=observations.get(key,0)+int(count)
    if not observations:
        raise ValueError('no collocated FOVs at the requested time window')
    print(f'{records:,} FOV/pass records; {len(observations):,} unique ATMS observations',flush=True)
    centers={}
    tasks=[(source,args.time_window,summary['configuration']['max_distance_km']) for source in sources]
    for index,table in enumerate(source_tables(tasks,args.workers),1):
        for key,lat,lon in table.itertuples(index=False,name=None):
            if key not in observations:
                continue
            if key in centers and not np.allclose(centers[key],(lat,lon),rtol=0,atol=1e-7):
                raise ValueError(f'conflicting coordinates for observation {key}')
            centers[key]=(lat,lon)
        if index%100==0 or index==len(tasks):
            print(f'Coordinates [{index}/{len(tasks)}]: {len(centers):,} centers recovered',flush=True)
    missing=set(observations)-centers.keys()
    if missing:
        raise ValueError(f'cannot recover {len(missing)} requested ATMS centers; no incomplete map written')
    table=pd.DataFrame([(key,*centers[key],observations[key]) for key in sorted(observations)],
                       columns=['atms_observation_id','latitude','longitude','fov_pass_encounters'])
    print(f'Counting spherical neighbors within {args.radius_km:g} km...',flush=True)
    table['neighbor_observation_count']=neighborhood_counts(table.latitude,table.longitude,args.radius_km,args.workers)
    table['exact_coordinate_observation_count']=table.groupby(['latitude','longitude']).latitude.transform('size')
    table.to_csv(args.output_dir/'coverage_centers.csv.gz',index=False)
    map_points(table,args.output_dir,args.radius_km,args.point_size)
    audit=dict(complete=True,input_directory=str(args.input_dir.resolve()),
               source_summary_sha256=hashlib.sha256(summary_path.read_bytes()).hexdigest(),
               max_abs_time_minutes=args.time_window,max_distance_km=summary['configuration']['max_distance_km'],
               unique_atms_observations=len(table),fov_pass_encounters=records,source_scenes=len(tasks),
               radius_km=args.radius_km,earth_radius_km=EARTH_RADIUS_KM,
               neighbor_count_range=[int(table.neighbor_observation_count.min()),int(table.neighbor_observation_count.max())],
               workers=args.workers,coordinate_reference='WGS84 native ATMS center longitude/latitude; PlateCarree display',
               screening='All geometric matches in saved FOV evaluation, no snow or retrieval-quality filter.',
               deduplication='Unique source filename hash + native scan index + FOV index; repeated CPR assignments and passes deduplicated.',
               interpretation='Points stay at actual centers. Local counts include self, adjacent observations and revisits '
               'over the entire period; not distinct satellite-pass counts, physical footprint overlap, or counts per unit area. '
               'Neighborhood uses spherical great-circle distance, not ellipsoidal WGS84 geodesic distance.',
               point_size=args.point_size,color_scale='discrete local observation counts',color_bin_step=4)
    (args.output_dir/'summary.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(f'Coverage maps and coordinates written to {args.output_dir}',flush=True)


def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01_fov'))
    p.add_argument('--output-dir',type=Path,default=Path('statistics_outputs/2026/01_fov/coverage_60min'))
    p.add_argument('--time-window',type=float,default=60)
    p.add_argument('--radius-km',type=float,default=25)
    p.add_argument('--workers',type=int,choices=range(1,25),default=24)
    p.add_argument('--point-size',type=float,default=.3)
    return p


if __name__=='__main__':
    args=parser().parse_args()
    if not np.isfinite(args.radius_km) or not 0<args.radius_km<=np.pi*EARTH_RADIUS_KM:
        raise SystemExit('ERROR: invalid radius')
    if not np.isfinite(args.point_size) or args.point_size<=0:
        raise SystemExit('ERROR: point size must be positive and finite')
    run(args)
