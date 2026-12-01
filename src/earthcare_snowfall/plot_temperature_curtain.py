"""Full-column auxiliary X-MET temperature at native CPR profile heights."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import decoded
from earthcare_snowfall.earthcare_fixed_height import verified_agl
from earthcare_snowfall.plot_earthcare_atms_scene import curtain_edges, matched_profile_mask, profile_axes, profile_limits
from earthcare_snowfall.scene_naming import figure_path, resolve_scene_path


def temperature_extension(values):
    finite=np.ma.asarray(values,dtype=float).compressed()
    finite=finite[np.isfinite(finite)]
    if not finite.size:
        raise ValueError('temperature color scale requires finite displayed values')
    below,above=bool((finite<-20).any()),bool((finite>20).any())
    return 'both' if below and above else 'min' if below else 'max' if above else 'neither'


def temperature_limits(values):
    finite=np.ma.asarray(values,dtype=float).compressed()
    finite=finite[np.isfinite(finite)]
    if not finite.size:
        raise ValueError('temperature color scale requires finite displayed values')
    lower,upper=np.clip([finite.min(),finite.max()],-20,20)
    if lower==upper:
        # Keep a nondegenerate linear scale for constant or entirely saturated scenes.
        lower=max(-20,lower-.5)
        upper=min(20,upper+.5)
    return float(lower),float(upper)


def plot_temperature(path, output_dir=None, full_frame=False):
    path=resolve_scene_path(path)
    output=Path(output_dir) if output_dir is not None else path.parent
    output.mkdir(parents=True,exist_ok=True)
    with netCDF4.Dataset(path) as dataset:
        acm=dataset.groups['ACM_CAP_2B']
        variable=acm.variables.get('temperature')
        if variable is None or getattr(variable,'units','')!='K':
            raise ValueError('full-column temperature with verified Kelvin units is required')
        if getattr(acm['height'],'units','')!='m':
            raise ValueError('native height units must be metres')
        heights=decoded(acm['height'])/1000
        temperature=decoded(variable)-273.15
        if temperature.shape!=heights.shape or variable.dimensions!=('profile','bin'):
            raise ValueError('temperature and native profile heights must share the profile/bin grid')
        matched=matched_profile_mask(dataset)
        limits=profile_limits(matched,full_frame)
        visible=np.ones(len(matched),dtype=bool) if full_frame else matched
        mask=~np.isfinite(temperature)|~np.isfinite(heights)|~visible[:,None]|(heights<0)|(heights>20)
        agl,datum=verified_agl(acm,dataset.groups['AC__TC__2B'])
        if datum['verified']:
            mask |= agl<0
        field=np.ma.array(temperature,mask=mask)
        if field.count()==0:
            raise ValueError('no finite above-ground temperature below 20 km in the displayed profiles')
        x,edges=curtain_edges(heights)
        extension=temperature_extension(field)
        color_limits=temperature_limits(field)
        figure,axis=plt.subplots(figsize=(14,6),constrained_layout=True)
        image=axis.pcolormesh(x,edges,field,cmap='RdBu_r',
                             norm=Normalize(vmin=color_limits[0],vmax=color_limits[1]),shading='flat')
        contour=None
        if field.min()<0<field.max():
            centers=np.broadcast_to(np.arange(len(heights))[:,None],heights.shape)
            contour=axis.contour(centers,heights,field,levels=[0],colors='#222222',linewidths=1.2,zorder=7)
            contour.set_path_effects([pe.Stroke(linewidth=2,foreground='white'),pe.Normal()])
        terrain=profile_axes(axis,acm,heights,limits)
        handles=[]
        if terrain is not None:
            terrain.set(color='#198754',linestyle='-',linewidth=3,zorder=6,
                        label='Terrain elevation' if datum['verified'] else 'Native elevation; datum unverified')
            terrain.set_path_effects([pe.Stroke(linewidth=4.5,foreground='white'),pe.Normal()])
            handles.append(terrain)
        if contour is not None:
            handles.append(Line2D([],[],color='#222222',linewidth=1.2,label=r'$0^\circ$C isotherm'))
        if handles:
            axis.legend(handles=handles,loc='lower left',bbox_to_anchor=(0,1.02),
                        ncol=2,frameon=False,fontsize=12,handlelength=3)
        axis.set_ylim(0,20)
        if datum['verified']:
            axis.set_ylabel('Height above WGS84 ellipsoid (km)',fontsize=14)
        axis.set_xlabel('Native EarthCARE profile index',fontsize=15)
        axis.tick_params(labelsize=12)
        bar=figure.colorbar(image,ax=axis,extend=extension,ticks=np.linspace(*color_limits,6))
        bar.set_ticklabels([f'{value:.1f}' for value in np.linspace(*color_limits,6)])
        bar.set_label(r'X-MET air temperature ($^\circ$C)',fontsize=14)
        bar.ax.tick_params(labelsize=12)
        target=figure_path(dataset,output,'temperature.png')
        figure.savefig(target,dpi=160,bbox_inches='tight')
        plt.close(figure)
        audit=dict(source_scene=str(path.resolve()),source_processing_digest=dataset.processing_digest,
                   source_variable='ACM_CAP_2B/temperature',units_source='K',units_plotted='degree_Celsius',
                   source_long_name=getattr(variable,'long_name',''),datum=datum,
                   displayed_profile_limits=list(limits),full_frame=full_frame,
                   height_upper_km=20,
                   temperature_range_c=[float(field.min()),float(field.max())],
                   color_scale='linear',color_limits_c=list(color_limits),colorbar_extension=extension,
                   color_saturation='Display only: values outside -20/+20 use endpoint colors and extension triangles; native temperatures unchanged.',
                   reference_lines='Terrain: thick green solid with white halo. 0 C: thin dark solid with white halo. '
                   'Legend above panel; no inline labels or artificial vertical displacement when lines coincide.',
                   missing='native fills/nonfinite values masked before Kelvin-to-Celsius conversion',
                   mask='Native bin centers within 0-20 km; matched in-period profiles unless full-frame; below terrain excluded only when datum verified. '
                   'No snowfall-intensity, retrieval-quality or cloud-occurrence mask on temperature.',
                   interpretation='Auxiliary model temperature, not radar-measured temperature, surface/2m temperature or ERA5 t2m. '
                   'Native profile-dependent heights used; no interpolation or FOV averaging of the curtain.')
        target.with_suffix('.json').write_text(json.dumps(audit,indent=2)+'\n')
    return target


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scene',type=Path)
    parser.add_argument('--output-dir',type=Path)
    parser.add_argument('--full-frame',action='store_true')
    args=parser.parse_args()
    print(plot_temperature(args.scene,args.output_dir,args.full_frame))
