#!/usr/bin/env python3
"""Separate map, vertical SFR and ATMS SFR figures from saved coincidences."""

import argparse
import csv
import hashlib
import json
import textwrap
from datetime import datetime, timezone
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.mpl.ticker import LatitudeFormatter, LongitudeFormatter
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter
import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import decoded
from earthcare_snowfall.scene_naming import figure_path,resolve_scene_path


SFR_FLOOR = 0.01
DISPLAY_STATUSES = (
    ('SFR >= 0.01 mm/hr', '#31845b'),
    ('0 < SFR < 0.01 mm/hr', '#efc34a'),
    ('Valid zero', '#7db5dc'),
    ('Missing / excluded', '#777777'),
    ('No ATMS match', '#f5f5f5'),
)


def sfr_color_limits(values, cap=10):
    """Finite scene maximum; a small nondegenerate range for empty displays."""
    if not np.isfinite(cap) or cap <= SFR_FLOOR:
        raise ValueError('SFR color cap must be finite and greater than 0.01 mm/hr')
    values=np.ma.asarray(values,dtype=float).filled(np.nan)
    valid=values[np.isfinite(values) & (values>=0)]
    maximum=float(valid.max()) if valid.size else 0.0
    upper=min(cap,maximum) if maximum>SFR_FLOOR else min(cap,0.02)
    return upper,('max' if maximum>cap else 'neither'),maximum


def display_sfr(values):
    """Display only: subthreshold values become zero, missing stays missing."""
    values=np.ma.asarray(values,dtype=float).filled(np.nan)
    return np.where(np.isfinite(values) & (values>=0) & (values<SFR_FLOOR),0,values)


def curtain_edges(heights):
    """Plot cell edges only; no interpolation of measurements or classes."""
    vertical=np.empty((len(heights),heights.shape[1]+1))
    vertical[:,1:-1]=(heights[:,:-1]+heights[:,1:])/2
    vertical[:,0]=heights[:,0]+(heights[:,0]-heights[:,1])/2
    vertical[:,-1]=heights[:,-1]+(heights[:,-1]-heights[:,-2])/2
    edges=np.empty((len(heights)+1,vertical.shape[1]))
    edges[1:-1]=(vertical[:-1]+vertical[1:])/2
    edges[0],edges[-1]=vertical[0],vertical[-1]
    x=np.broadcast_to((np.arange(len(heights)+1)-0.5)[:,None],edges.shape)
    return x,edges


def matched_profile_mask(dataset):
    match=dataset.groups['MATCH']
    mask=decoded(match['status'])==0
    if 'in_analysis_period' in match.variables:
        mask &= decoded(match['in_analysis_period'])==1
    return mask


def profile_limits(mask,full_frame=False):
    indices=np.flatnonzero(mask)
    if full_frame:
        return -.5,len(mask)-.5
    if not len(indices):
        raise ValueError('no matched in-period profiles to zoom; use --full-frame to inspect the full frame')
    return float(indices[0])-.5,float(indices[-1])+.5


def collocation_segments(mask,orbit_labels=None):
    """Inclusive native-profile runs, split at gaps or verified orbit changes."""
    mask=np.asarray(mask,dtype=bool)
    labels=np.full(len(mask),None,dtype=object) if orbit_labels is None else np.asarray(orbit_labels,dtype=object)
    if labels.shape!=mask.shape:
        raise ValueError('orbit labels and profile mask must have the same shape')
    segments=[]
    for index in np.flatnonzero(mask):
        if (segments and segments[-1]['end_profile']==index-1
                and segments[-1]['atms_orbit']==labels[index]):
            segments[-1]['end_profile']=int(index)
        else:
            segments.append(dict(start_profile=int(index),end_profile=int(index),atms_orbit=labels[index]))
    return segments


def atms_orbit_labels(dataset):
    """Use actual source orbit headers, never infer orbits from filenames/time gaps."""
    match=dataset.groups['MATCH']
    labels=np.full(len(match['status']),None,dtype=object)
    metadata=dataset.groups.get('metadata')
    if metadata is None or 'atms_source_index' not in match.variables:
        return labels
    sources=json.loads(getattr(metadata,'atms_sources_json','[]'))
    indices=decoded(match['atms_source_index'])
    for index,source in enumerate(sources):
        attrs=source.get('product_metadata',{}).get('attributes',{})
        start,end=attrs.get('start_orbit_number'),attrs.get('end_orbit_number')
        if start is None or end is None:
            continue
        start,end=np.asarray(start).ravel(),np.asarray(end).ravel()
        if len(start)!=1 or len(end)!=1 or start[0]!=end[0]:
            continue
        platform=source.get('platform','ATMS')
        labels[indices==index]=f'{platform} orbit {start[0]}'
    return labels


def draw_collocation_shading(axis,segments):
    axis.set_facecolor('white')
    for segment in segments:
        axis.axvspan(segment['start_profile']-.5,segment['end_profile']+.5,
                     facecolor='#e9e9e9',edgecolor='none',linewidth=0,zorder=0)
    orbits=sorted({segment['atms_orbit'] for segment in segments if segment['atms_orbit'] is not None})
    for orbit in orbits:
        matching=[segment for segment in segments if segment['atms_orbit']==orbit]
        center=(matching[0]['start_profile']+matching[-1]['end_profile'])/2
        axis.text(center,.98,orbit,transform=axis.get_xaxis_transform(),
                  ha='center',va='top',fontsize=10,color='#333333',
                  bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=2),zorder=11)


def profile_axes(axis,acm,heights,limits=None):
    axis.set_xlim(*((-.5,len(heights)-.5) if limits is None else limits))
    axis.set_ylim(0,min(20,float(np.nanmax(heights))))
    axis.set_xlabel('EarthCARE profile index',fontsize=13)
    axis.set_ylabel('Native height (km; datum unverified)',fontsize=13)
    axis.tick_params(labelsize=12)
    terrain=None
    if 'elevation' in acm.variables:
        terrain=axis.plot(np.arange(len(heights)),decoded(acm['elevation'])/1000,
                  color='black',linestyle='--',linewidth=0.8,
                  label='Native elevation; datum unresolved')[0]
    return terrain


def sfr_bar(figure,image,axis,maximum,extension,label,orientation='vertical',cax=None):
    # Retain the 0.01 lower label even when other labels are rounded to one decimal.
    ticks=np.linspace(SFR_FLOOR,maximum,4 if orientation=='horizontal' else 6)
    bar=figure.colorbar(image,ax=axis,cax=cax,extend=extension,ticks=ticks,orientation=orientation)
    bar.set_ticklabels(['0.01']+[f'{v:.1f}' if maximum>=0.1 else f'{v:.3f}' for v in ticks[1:]])
    bar.set_label(label,fontsize=13)
    bar.ax.tick_params(labelsize=12)


def time_range(values):
    finite=values[np.isfinite(values)]
    if not finite.size:
        return 'no matched observations'
    start,end=[datetime.fromtimestamp(float(v),timezone.utc) for v in (finite.min(),finite.max())]
    last=end.strftime('%H:%M:%S') if start.date()==end.date() else end.strftime('%Y/%m/%d %H:%M:%S')
    return start.strftime('%Y/%m/%d %H:%M:%S')+' - '+last+' UTC'


def collocation_time_heading(match,configuration):
    variable=match['absolute_time_difference_seconds']
    if getattr(variable,'units','')!='s':
        raise ValueError('collocation time differences must have declared seconds units')
    difference=decoded(variable)
    eligible=(match['status'][:]==0) & np.isfinite(difference)
    observed=(f'Max matched |dt|: {difference[eligible].max()/60:.1f} min'
              if eligible.any() else 'No matched profiles')
    limit=configuration.get('max_abs_time_difference_minutes')
    return observed+(f'; allowed: +/-{limit:g} min' if limit is not None else '')


def log_sfr(values, status):
    """Mask unmatched, missing, zero and subthreshold values for display only."""
    values=np.ma.asarray(values,dtype=float).filled(np.nan)
    return np.where((np.asarray(status)==0) & np.isfinite(values) & (values>=SFR_FLOOR),values,np.nan)


def sfr_display_status(values,status):
    """Categorical display diagnostics, without changing any SFR values."""
    values=np.ma.asarray(values,dtype=float).filled(np.nan)
    result=np.full(values.shape,3,dtype='i1')
    finite=np.isfinite(values)
    result[finite & (values>=SFR_FLOOR)]=0
    result[finite & (values>0) & (values<SFR_FLOOR)]=1
    result[finite & (values==0)]=2
    result[np.asarray(status)!=0]=4
    return result


def fixed_height_rates(dataset, fixed_height_file=None):
    from earthcare_snowfall.earthcare_fixed_height import extract
    if fixed_height_file is not None:
        with netCDF4.Dataset(resolve_scene_path(fixed_height_file)) as fixed:
            if getattr(fixed,'complete',0)!=1 or getattr(fixed,'source_processing_digest',None)!=dataset.processing_digest:
                raise ValueError('fixed-height file is incomplete or belongs to a different source scene')
            group=fixed.groups['ANALYSIS_FIXED_HEIGHT']
            return decoded(group['target_height_agl_m']),decoded(group['snowfall_rate']),json.loads(group.audit_json)['configuration']
    if 'ANALYSIS_FIXED_HEIGHT' in dataset.groups:
        group=dataset.groups['ANALYSIS_FIXED_HEIGHT']
        return decoded(group['target_height_agl_m']),decoded(group['snowfall_rate']),json.loads(group.audit_json)['configuration']
    # Older scenes need no reconstruction: verify/extract native coordinates on read.
    configuration=json.loads(getattr(dataset,'processing_configuration','{}')).get('fixed_height')
    fields,audit=extract(dataset,configuration)
    return np.asarray(audit['configuration']['target_heights_m']),fields['snowfall_rate'],audit['configuration']


def plot_sfr_comparison(dataset,path,output_dir,fixed_height_file=None,mean_min_coverage=0.0,full_frame=False):
    from earthcare_snowfall.earthcare_vertical_means import extract_vertical_means
    native_status=np.asarray(dataset.groups['MATCH']['status'][:]).copy()
    status=native_status.copy()
    mask=matched_profile_mask(dataset)
    limits=profile_limits(mask,full_frame)
    status[(status==0) & ~mask]=2
    targets,rates,configuration=fixed_height_rates(dataset,fixed_height_file)
    means,mean_audit=extract_vertical_means(dataset,configuration,mean_min_coverage)
    if rates.shape!=(len(status),len(targets)):
        raise ValueError('fixed-height estimates do not have the source profile/target shape')
    figure,(axis,strip,footer)=plt.subplots(3,1,figsize=(14,8.5),constrained_layout=True,
                                          gridspec_kw={'height_ratios':[5,1.2,.65]})
    strip.sharex(axis)
    x=np.arange(len(status))
    series=[]
    availability={}
    atms=dataset.groups['ATMS']
    if 'SFR_decoded' in atms.variables:
        raw_atms=decoded(atms['SFR_decoded'])
        availability['ATMS']=sfr_display_status(raw_atms,status)
        values=log_sfr(raw_atms,status)
        series.append(values)
        axis.plot(x,values,color='#d62728',marker='.',markersize=4,linewidth=2.1,
                  zorder=5,label='ATMS SFR')
    else:
        availability['ATMS']=sfr_display_status(np.full(len(status),np.nan),status)
    colors=('#0072b2','#008b47','#9467bd','#d38b00')
    for t,target in enumerate(targets):
        availability[f'CPR {target:g} m AGL']=sfr_display_status(rates[:,t],status)
        values=log_sfr(rates[:,t],status)
        series.append(values)
        # Dashed overlays leave the solid series visible where heights agree.
        axis.plot(x,values,color=colors[t%len(colors)],linewidth=1.9 if t==0 else 1.5,
                  linestyle='-' if t==0 else (0,(5,3)),marker='.',markersize=3,
                  zorder=2+t,label=f'CPR {target:g} m AGL')
    for name,label,color,style in (
            ('column','CPR column mean','#8b3cb5',(0,(2,2))),
            ('below_1000m','CPR mean 0-1000 m AGL','#df8500',(0,(7,3,2,3)))):
        availability[label]=sfr_display_status(means[name+'_mean_sfr'],status)
        values=log_sfr(means[name+'_mean_sfr'],status)
        series.append(values)
        axis.plot(x,values,color=color,linewidth=1.8,linestyle=style,
                  label=label,zorder=4)
    if 'ERA5' in dataset.groups:
        era5=dataset.groups['ERA5']
        if era5['sf_mm_hr'].units!='mm h-1':
            raise ValueError('ERA5 snowfall rate units are not mm h-1')
        raw_era5=decoded(era5['sf_mm_hr'])
        values=log_sfr(raw_era5,status)
        series.append(values)
        availability['ERA5 total (hourly mean)']=sfr_display_status(raw_era5,status)
        axis.plot(x,values,color='#171717',linewidth=2,linestyle=(0,(8,3)),
                  label='ERA5 total (hourly mean)',zorder=6)
    maximum=max([float(np.nanmax(values)) for values in series if np.isfinite(values).any()] or [SFR_FLOOR])
    axis.set_yscale('log')
    axis.set_ylim(SFR_FLOOR,max(SFR_FLOOR*10,maximum*1.2))
    axis.set_xlim(*limits)
    axis.tick_params(axis='x',labelbottom=False)
    axis.set_ylabel('Liquid-equivalent SFR (mm/hr)',fontsize=16)
    axis.tick_params(labelsize=14)
    axis.yaxis.set_major_formatter(FuncFormatter(lambda value,position:f'{value:g}'))
    axis.grid(axis='y',which='major',linewidth=0.7,alpha=0.35)
    axis.grid(axis='y',which='minor',linewidth=0.3,alpha=0.15)
    axis.legend(loc='lower left',bbox_to_anchor=(0,1.02),ncol=3,fontsize=14,
                handlelength=3,frameon=False,borderaxespad=0)
    codes=np.array(list(availability.values()))
    strip.imshow(codes,aspect='auto',interpolation='nearest',origin='upper',
                 extent=(-.5,len(status)-.5,len(codes)-.5,-.5),
                 cmap=ListedColormap([color for label,color in DISPLAY_STATUSES]),
                 norm=BoundaryNorm(np.arange(-.5,len(DISPLAY_STATUSES)+.5),len(DISPLAY_STATUSES)))
    strip.set_yticks(np.arange(len(availability)))
    strip.set_yticklabels(list(availability),fontsize=10)
    strip.set_xlabel('EarthCARE profile index',fontsize=16)
    strip.tick_params(axis='x',labelsize=14)
    segments=collocation_segments(mask,atms_orbit_labels(dataset))
    draw_collocation_shading(axis,segments)
    footer.set_axis_off()
    footer.legend(handles=[Patch(facecolor=color,edgecolor='#888888',label=label)
                           for label,color in DISPLAY_STATUSES],loc='center',
                  ncol=3,fontsize=11,frameon=False)
    output_dir=Path(output_dir)
    output_dir.mkdir(parents=True,exist_ok=True)
    mean_audit.update(displayed_profile_limits=list(limits),full_frame=full_frame,
                      collocation_segments=segments,
                      source_scene=str(Path(path).resolve()),
                      source_processing_digest=getattr(dataset,'processing_digest','unavailable'))
    if 'ERA5' in dataset.groups:
        mean_audit['era5_sampling']=json.loads(dataset.groups['ERA5'].audit_json)
    mean_audit['software_sha256']=hashlib.sha256(b''.join(
        Path(__file__).with_name(name).read_bytes() for name in
        ('earthcare_fixed_height.py','earthcare_vertical_means.py','plot_earthcare_atms_scene.py'))).hexdigest()
    mean_audit['matched_counts']={name: dict(
        available=int(((status==0) & np.isfinite(means[name+'_mean_sfr'])).sum()),
        displayed=int(np.isfinite(log_sfr(means[name+'_mean_sfr'],status)).sum()))
        for name in ('column','below_1000m')}
    mean_audit['display_status_codes']={str(code):label for code,(label,color) in enumerate(DISPLAY_STATUSES)}
    mean_audit['display_status_counts']={name:{str(code):int((values==code).sum())
                                             for code in range(len(DISPLAY_STATUSES))}
                                        for name,values in availability.items()}
    status_path=figure_path(dataset,output_dir,'sfr_display_status.csv')
    partial=status_path.with_suffix('.csv.part')
    with partial.open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['profile_index','match_status',*availability])
        writer.writerows([i,int(native_status[i]),*[values[i] for values in availability.values()]]
                         for i in range(len(status)))
    partial.replace(status_path)
    diagnostics=figure_path(dataset,output_dir,'sfr_vertical_means.csv')
    partial=diagnostics.with_suffix('.csv.part')
    with partial.open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['profile_index','match_status',*means])
        for i in range(len(status)):
            writer.writerow([i,int(native_status[i]),*[
                '' if isinstance(values[i],(float,np.floating)) and not np.isfinite(values[i]) else values[i]
                for values in means.values()]])
    partial.replace(diagnostics)
    audit_path=diagnostics.with_suffix('.json')
    partial=audit_path.with_suffix('.json.part')
    partial.write_text(json.dumps(mean_audit,indent=2,sort_keys=True)+'\n')
    partial.replace(audit_path)
    target=figure_path(dataset,output_dir,'sfr_comparison.png')
    figure.canvas.draw()
    figure.savefig(target,dpi=160)
    plt.close(figure)
    return target


def quicklook(path,output_dir=None,sfr_color_cap=10,fixed_height_file=None,mean_min_coverage=0.0,full_frame=False,
              include_comparison=True,compact_map=False):
    path=resolve_scene_path(path)
    output_dir=Path(output_dir) if output_dir else path.parent
    output_dir.mkdir(parents=True,exist_ok=True)
    with netCDF4.Dataset(path) as dataset:
        acm=dataset.groups['ACM_CAP_2B']
        match=dataset.groups['MATCH']
        mask=matched_profile_mask(dataset)
        limits=profile_limits(mask,full_frame)
        heights=decoded(acm['height'])/1000
        rate=decoded(acm['snowfall_rate'])
        if not full_frame:
            rate[~mask,:]=np.nan
        x,edges=curtain_edges(heights)
        upper,extension,_=sfr_color_limits(rate,sfr_color_cap)
        figure,axis=plt.subplots(figsize=(14,5),constrained_layout=True)
        image=axis.pcolormesh(x,edges,np.ma.masked_where(~np.isfinite(rate) | (rate<SFR_FLOOR),rate),
                             shading='flat',cmap='turbo',vmin=SFR_FLOOR,vmax=upper)
        sfr_bar(figure,image,axis,upper,extension,'Vertical liquid-equivalent SFR (mm/hr)')
        profile_axes(axis,acm,heights,limits)
        vertical_path=figure_path(dataset,output_dir,'vertical_sfr.png')
        figure.savefig(vertical_path,dpi=160)
        plt.close(figure)

        status=match['status'][:]
        atms_path=(plot_sfr_comparison(dataset,path,output_dir,fixed_height_file,mean_min_coverage,full_frame)
                   if include_comparison else None)

        lat,lon=decoded(acm['latitude']),decoded(acm['longitude'])
        finite=np.isfinite(lat) & np.isfinite(lon) & (np.abs(lat)<=90) & (np.abs(lon)<=180)
        focus=finite if full_frame else finite & mask
        if not focus.any():
            raise ValueError('scene has no valid EarthCARE geolocation to plot')
        center_lon=float(np.rad2deg(np.arctan2(np.mean(np.sin(np.deg2rad(lon[focus]))),
                                               np.mean(np.cos(np.deg2rad(lon[focus]))))))
        projection=ccrs.Stereographic(central_longitude=center_lon,central_latitude=float(np.mean(lat[focus])))
        figure=plt.figure(figsize=(10,8),layout='compressed')
        axis=figure.add_subplot(111,projection=projection)
        map_limits=None
        if not full_frame:
            points=projection.transform_points(ccrs.PlateCarree(),lon[focus],lat[focus])
            west,east=float(points[:,0].min()),float(points[:,0].max())
            south,north=float(points[:,1].min()),float(points[:,1].max())
            padx,pady=max(25000,(east-west)*.1),max(25000,(north-south)*.1)
            map_limits=(west-padx,east+padx,south-pady,north+pady)
        axis.set_facecolor('#cbe5f4')
        axis.add_feature(cfeature.OCEAN.with_scale('110m'),facecolor='#cbe5f4',edgecolor='none',zorder=0)
        axis.add_feature(cfeature.LAND.with_scale('110m'),facecolor='#e5e5e5',edgecolor='none',zorder=0)
        axis.coastlines(resolution='110m',linewidth=0.6,color='#666666',zorder=2)
        context=dataset.groups.get('ATMS_CONTEXT')
        swaths=[]
        if context:
            for source in context.groups.values():
                slat,slon,sfr=[decoded(source[name]) for name in ('Latitude','Longitude','SFR')]
                good=np.isfinite(slat) & np.isfinite(slon) & np.isfinite(sfr) & (sfr>=0) & (np.abs(slat)<=90) & (np.abs(slon)<=180)
                if map_limits is not None:
                    points=projection.transform_points(ccrs.PlateCarree(),slon,slat)
                    west,east,south,north=map_limits
                    good &= (points[...,0]>=west)&(points[...,0]<=east)&(points[...,1]>=south)&(points[...,1]<=north)
                swaths.append((slat,slon,sfr,good))
        maxima=[sfr_color_limits(sfr[good],sfr_color_cap)[2] for _,_,sfr,good in swaths]
        upper,extension,_=sfr_color_limits(maxima,sfr_color_cap)
        plotted=None
        for slat,slon,sfr,good in swaths:
            below=good & (sfr<SFR_FLOOR)
            axis.scatter(slon[below],slat[below],s=2,color='lightgray',alpha=0.35,
                         transform=ccrs.PlateCarree(),rasterized=True)
            positive=good & (sfr>=SFR_FLOOR)
            plotted=axis.scatter(slon[positive],slat[positive],c=sfr[positive],s=3,
                                 cmap='turbo',vmin=SFR_FLOOR,vmax=upper,
                                 transform=ccrs.PlateCarree(),rasterized=True)
        unmatched=finite & (status!=0)
        matched=finite & mask
        axis.scatter(lon[unmatched],lat[unmatched],s=1,color='gray',transform=ccrs.PlateCarree(),label='CPR unmatched')
        axis.scatter(lon[matched],lat[matched],s=2,color='black',transform=ccrs.PlateCarree(),label='CPR matched')
        ec_time=decoded(match['earthcare_time'])
        endpoints=np.flatnonzero(focus)[[0,-1]]
        for index in endpoints:
            if np.isfinite(ec_time[index]):
                label=datetime.fromtimestamp(float(ec_time[index]),timezone.utc).strftime('%H:%M:%S')
                right=False
                if compact_map:
                    px,_=projection.transform_point(lon[index],lat[index],ccrs.PlateCarree())
                    bounds=map_limits[:2] if map_limits is not None else axis.get_xlim()
                    right=px>(bounds[0]+bounds[1])/2
                axis.annotate(label,(lon[index],lat[index]),xycoords=ccrs.PlateCarree()._as_mpl_transform(axis),
                              xytext=(-7 if right else 7,-30 if lat[index]>np.mean(lat[finite]) else 7),
                              ha='right' if right else 'left',
                              textcoords='offset points',fontsize=8,
                              bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=1))
        if plotted is not None:
            if compact_map:
                # Anchor the bar to the actual GeoAxes, not the wide figure allocation.
                cax=axis.inset_axes([0,-.095,1,.025])
                sfr_bar(figure,plotted,axis,upper,extension,'ATMS SFR (mm/hr)',
                        orientation='horizontal',cax=cax)
            else:
                sfr_bar(figure,plotted,axis,upper,extension,'ATMS SFR (mm/hr)')
        grid=axis.gridlines(draw_labels=True,linewidth=0.5,color='gray',linestyle=':',
                            x_inline=False,y_inline=False)
        grid.xlocator=FixedLocator(np.arange(-180,181,10))
        grid.ylocator=FixedLocator(np.arange(-90,91,10))
        grid.xformatter=LongitudeFormatter()
        grid.yformatter=LatitudeFormatter()
        grid.rotate_labels=False
        if compact_map:
            grid.right_labels=False
            grid.top_labels=False
        grid.xlabel_style={'size':11}
        grid.ylabel_style={'size':11}
        configuration=json.loads(getattr(dataset,'processing_configuration','{}'))
        if map_limits is not None:
            axis.set_xlim(*map_limits[:2])
            axis.set_ylim(*map_limits[2:])
        title='CPR '+time_range(ec_time[focus])+'\nATMS '+time_range(decoded(match['atms_time'])[focus])+\
              '\n'+collocation_time_heading(match,configuration)
        if compact_map:
            title='\n'.join(textwrap.fill(line,width=32,break_long_words=False,break_on_hyphens=False)
                            for line in title.splitlines())
        axis.set_title(title,fontsize=8 if compact_map else 9,pad=8)
        map_path=figure_path(dataset,output_dir,'map.png')
        figure.savefig(map_path,dpi=160,bbox_inches='tight',pad_inches=.1)
        plt.close(figure)
    return [map_path,vertical_path]+([atms_path] if atms_path is not None else [])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',type=Path)
    parser.add_argument('--sfr-color-cap',type=float,default=10)
    parser.add_argument('--full-frame',action='store_true')
    parser.add_argument('--compact-map',action='store_true')
    args=parser.parse_args()
    for output in quicklook(args.file,sfr_color_cap=args.sfr_color_cap,full_frame=args.full_frame,compact_map=args.compact_map):
        print(output)
