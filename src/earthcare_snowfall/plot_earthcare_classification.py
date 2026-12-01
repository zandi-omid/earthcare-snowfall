#!/usr/bin/env python3
"""Physical classes and classification confidence in independent panels."""

import argparse
import json
from pathlib import Path
from earthcare_snowfall.scene_naming import figure_path,resolve_scene_path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import decoded
from earthcare_snowfall.plot_earthcare_atms_scene import curtain_edges
from earthcare_snowfall.plot_earthcare_atms_scene import profile_axes, matched_profile_mask, profile_limits


# Display palette only: raw codes, saved group IDs and NetCDF metadata are unchanged.
OVERVIEW_COLORS={1:'#ffff00',2:'#ff0000',3:'#f6a03a',4:'#034a82',5:'#a6cee3',
                 6:'#ffffff',7:'#b51f24',8:'#888888',9:'#79573e',10:'#35834b',
                 100:'#eadcf2',101:'#ff00be',102:'#191919'}
DETAILED_COLORS={1:'#ffff00',2:'#0000ff',3:'#00bfc4',4:'#ffc0cb',5:'#ff0000',
                 6:'#f6a03a',7:'#034a82',8:'#88d6ec',9:'#c3dfed',10:'#ffffff',
                 11:'#c26b37',12:'#b51f24',13:'#aaa76b',14:'#888888',15:'#79573e',
                 16:'#90a839',17:'#35834b',100:'#eadcf2',101:'#ff00be',102:'#191919'}


def categorical_panel(figure,axis,x,edges,variable,values,label,focused=False,palette_override=None,profile_mask=None):
    labels=json.loads(variable.category_labels)
    colors=json.loads(variable.category_colors)
    if palette_override:
        colors.update({str(k):v for k,v in palette_override.items()})
    ids=sorted(int(k) for k in labels)
    # Compact display indices, never interpolation of numeric native codes.
    indexed=np.full(values.shape,ids.index(102),dtype=int)
    for index,code in enumerate(ids):
        indexed[values==code]=index
    if profile_mask is not None:
        indexed=np.ma.array(indexed,mask=np.broadcast_to(~profile_mask[:,None],indexed.shape))
    palette=[colors[str(k)] for k in ids]
    if focused:
        for index,code in enumerate(ids):
            if code in (4,5,10):
                palette[index]='#d9e1e5'
    cmap=ListedColormap(palette)
    norm=BoundaryNorm(np.arange(-.5,len(ids)+.5),cmap.N)
    image=axis.pcolormesh(x,edges,indexed,cmap=cmap,norm=norm,shading='flat')
    # Show a stable mapping, including unavailable categories even if absent.
    bar=figure.colorbar(image,ax=axis,ticks=np.arange(len(ids)))
    bar.ax.set_yticklabels([labels[str(k)] for k in ids],fontsize=10)
    bar.set_label(label,fontsize=13)


def plot(path,mode='overview',output_dir=None,full_frame=False):
    path=resolve_scene_path(path)
    with netCDF4.Dataset(path) as ds:
        group=ds.groups['ANALYSIS_CLASSIFICATION']
        acm=ds.groups['ACM_CAP_2B']
        mask=matched_profile_mask(ds)
        limits=profile_limits(mask,full_frame)
        height=decoded(acm['height'])/1000
        x,edges=curtain_edges(height)
        fig,axis=plt.subplots(figsize=(14,6),constrained_layout=True)
        name='detailed_group' if mode=='detailed' else 'overview_group'
        categorical_panel(fig,axis,x,edges,group[name],decoded(group[name]),
                          'AC-TC generalized classes',mode=='snow-focused',
                          DETAILED_COLORS if mode=='detailed' else OVERVIEW_COLORS,
                          profile_mask=None if full_frame else mask)
        profile_axes(axis,acm,height,limits)
        directory=Path(output_dir) if output_dir else path.parent
        directory.mkdir(parents=True,exist_ok=True)
        suffix={'overview':'ac_tc_generalized.png','detailed':'ac_tc_detailed.png',
                'snow-focused':'ac_tc_snow_focused.png'}[mode]
        target=figure_path(ds,directory,suffix)
        # Settle constrained layout before saving at a different raster DPI.
        fig.canvas.draw()
        fig.savefig(target,dpi=160)
        plt.close(fig)

        fig,axis=plt.subplots(figsize=(14,5),constrained_layout=True)
        if 'confidence_quality_status' in group.variables:
            variable=group['confidence_quality_status']
            categorical_panel(fig,axis,x,edges,variable,decoded(variable),'AC-TC confidence',
                              profile_mask=None if full_frame else mask)
        else:
            axis.text(.5,.5,'AC-TC confidence unavailable',transform=axis.transAxes,ha='center')
        profile_axes(axis,acm,height,limits)
        confidence_path=figure_path(ds,directory,'ac_tc_confidence.png')
        fig.canvas.draw()
        fig.savefig(confidence_path,dpi=160)
        plt.close(fig)
        return [target,confidence_path]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',type=Path)
    parser.add_argument('--mode',choices=['detailed','overview','snow-focused'],default='overview')
    parser.add_argument('--full-frame',action='store_true')
    args=parser.parse_args()
    for path in plot(args.file,args.mode,full_frame=args.full_frame):
        print(path)
