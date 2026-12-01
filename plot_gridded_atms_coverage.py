"""Bin saved unique collocated ATMS centers onto a WGS84 longitude/latitude grid."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import netCDF4
import numpy as np
import pandas as pd


def grid_counts(latitude,longitude,resolution=1):
    if not np.isfinite(resolution) or resolution<=0 or not np.isclose(180/resolution,round(180/resolution)):
        raise ValueError('resolution must divide 180 degrees exactly')
    latitude,longitude=np.asarray(latitude,float),np.asarray(longitude,float)
    if (latitude.ndim!=1 or latitude.shape!=longitude.shape or not np.isfinite(latitude).all()
            or not np.isfinite(longitude).all() or (np.abs(latitude)>90).any() or (np.abs(longitude)>180).any()):
        raise ValueError('finite valid one-dimensional center coordinates required')
    lat_edges=np.linspace(-90,90,int(round(180/resolution))+1)
    lon_edges=np.linspace(-180,180,int(round(360/resolution))+1)
    counts,_,_=np.histogram2d(latitude,(longitude+180)%360-180,bins=(lat_edges,lon_edges))
    if int(counts.sum())!=len(latitude):
        raise ValueError('grid counts do not conserve the input observations')
    return counts.astype(np.int32),lat_edges,lon_edges


def plot_grid(counts,lat_edges,lon_edges,output_dir,grid_degrees=1,count_step=5):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    from matplotlib.ticker import FixedLocator
    figure=plt.figure(figsize=(16,8.5),layout='constrained')
    axis=figure.add_subplot(projection=ccrs.PlateCarree())
    axis.set_global()
    axis.add_feature(cfeature.OCEAN.with_scale('110m'),facecolor='#d8edf7',zorder=0)
    axis.add_feature(cfeature.LAND.with_scale('110m'),facecolor='#dedede',zorder=0)
    maximum=int(counts.max())
    cmap=plt.get_cmap('turbo')
    image=axis.pcolormesh(lon_edges,lat_edges,np.ma.masked_equal(counts,0),
                         cmap=cmap,norm=Normalize(1,max(2,maximum)),shading='flat',
                         transform=ccrs.PlateCarree(),rasterized=True,zorder=1)
    axis.coastlines(resolution='110m',color='#111111',linewidth=1.5,zorder=3)
    grid=axis.gridlines(draw_labels=True,linewidth=.4,color='gray',linestyle=':')
    grid.top_labels=False
    grid.right_labels=False
    grid.xlocator=FixedLocator(np.arange(-180,181,30))
    grid.ylocator=FixedLocator(np.arange(-90,91,30))
    grid.xlabel_style={'size':12}
    grid.ylabel_style={'size':12}
    ticks=np.unique(np.r_[1,np.arange(count_step,maximum,count_step),maximum])
    bar=figure.colorbar(image,ax=axis,orientation='horizontal',shrink=.75,pad=.06,ticks=ticks)
    bar.ax.tick_params(labelsize=12)
    bar.set_label(f'Unique collocated ATMS observations per {grid_degrees:g} x {grid_degrees:g} degree cell',fontsize=13)
    figure.savefig(Path(output_dir)/'coverage_grid.png',dpi=180,bbox_inches='tight')
    plt.close(figure)


def run(args):
    source=args.input_dir/'coverage_centers.csv.gz'
    source_summary=json.loads((args.input_dir/'summary.json').read_text())
    if source_summary.get('complete') is not True:
        raise ValueError('completed coordinate extraction required')
    table=pd.read_csv(source,usecols=['atms_observation_id','latitude','longitude'])
    if table.atms_observation_id.isna().any() or table.atms_observation_id.duplicated().any():
        raise ValueError('input must have exactly one row per distinct ATMS observation')
    if len(table)!=source_summary['unique_atms_observations']:
        raise ValueError('input row count disagrees with source summary')
    counts,lat_edges,lon_edges=grid_counts(table.latitude,table.longitude,args.grid_degrees)
    maximum=int(counts.max())
    if maximum==0:
        raise ValueError('no observed centers')
    args.output_dir.mkdir(parents=True,exist_ok=True)
    if any(args.output_dir.iterdir()):
        raise ValueError('output directory must be empty')
    plot_grid(counts,lat_edges,lon_edges,args.output_dir,args.grid_degrees,args.count_step)
    with netCDF4.Dataset(args.output_dir/'coverage_grid.nc','w') as dataset:
        dataset.createDimension('latitude',len(lat_edges)-1)
        dataset.createDimension('longitude',len(lon_edges)-1)
        dataset.createDimension('bounds',2)
        for name,edges,units,standard in [('latitude',lat_edges,'degrees_north','latitude'),
                                         ('longitude',lon_edges,'degrees_east','longitude')]:
            variable=dataset.createVariable(name,'f8',(name,))
            variable[:]=(edges[:-1]+edges[1:])/2
            variable.units=units
            variable.standard_name=standard
            variable.bounds=name+'_bounds'
            dataset.createVariable(name+'_bounds','f8',(name,'bounds'))[:]=np.column_stack([edges[:-1],edges[1:]])
        variable=dataset.createVariable('observation_count','i4',('latitude','longitude'),zlib=True)
        variable[:]=counts
        variable.units='1'
        variable.long_name='Number of distinct collocated ATMS observation centers within each cell'
        variable.comment='Zero means no selected centers, not missing data; zeros masked for plotting only.'
        dataset.Conventions='CF-1.8'
        dataset.coordinate_reference='WGS84 longitude and latitude'
        dataset.source_directory=str(args.input_dir.resolve())
        dataset.max_abs_time_minutes=source_summary['max_abs_time_minutes']
        dataset.max_distance_km=source_summary['max_distance_km']
    audit=dict(complete=True,input_directory=str(args.input_dir.resolve()),
               source_summary_sha256=hashlib.sha256((args.input_dir/'summary.json').read_bytes()).hexdigest(),
               unique_atms_observations=len(table),grid_degrees=args.grid_degrees,
               occupied_cells=int((counts>0).sum()),total_grid_cells=int(counts.size),
               grid_count_sum=int(counts.sum()),maximum_cell_count=maximum,
               max_abs_time_minutes=source_summary['max_abs_time_minutes'],max_distance_km=source_summary['max_distance_km'],
               screening=source_summary['screening'],color_scale='continuous linear',
               color_limits=[1,max(2,maximum)],coastline_linewidth=1.5,
               interpretation='Count each unique ATMS center in one cell, not the sum or mean of 25 km neighborhood counts. '
               'Adjacent observations and revisits both count; not independent satellite passes or density per unit area. '
               'No interpolation or smoothing. Zero-count cells show the basemap. '
               'Cells are left-closed/right-open, except the northernmost latitude edge is included; +180 wraps to -180. '
               'Longitude/latitude cells have different physical areas at different latitudes.')
    (args.output_dir/'summary.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01_fov/coverage_60min'))
    parser.add_argument('--output-dir',type=Path,default=Path('statistics_outputs/2026/01_fov/coverage_60min_grid_1deg'))
    parser.add_argument('--grid-degrees',type=float,default=1)
    parser.add_argument('--count-step',type=int,default=5,help='tick spacing on the continuous count colorbar')
    args=parser.parse_args()
    if args.count_step<1:
        raise SystemExit('ERROR: count step must be positive')
    run(args)
