"""Height-sensitivity quantitative bars and categorical tables, with explicit support."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from earthcare_snowfall.report_sfr_metrics import PRODUCTS,CATEGORICAL,QUANTITATIVE,number,table_png


def charts(table,columns,path):
    windows=sorted(table.max_abs_time_minutes.unique())
    heights=sorted(table.target_height_m.unique())
    figure,axes=plt.subplots(len(windows),len(columns),figsize=(6*len(columns),4.2*len(windows)),squeeze=False)
    products=['NOAA','ERA5_sf']
    x=np.arange(len(heights))
    for row,window in enumerate(windows):
        for column,metric in enumerate(columns):
            axis=axes[row,column]
            for index,product in enumerate(products):
                selected=table[(table.max_abs_time_minutes==window)&(table['product']==product)].set_index('target_height_m').reindex(heights)
                values=selected[metric].to_numpy(float)
                position=x+(index-.5)*.36
                good=np.isfinite(values)
                axis.bar(position[good],values[good],width=.33,color=PRODUCTS[product][1],zorder=3)
                for px,value in zip(position,values):
                    if np.isfinite(value):
                        axis.annotate(number(value),(px,value),xytext=(0,3 if value>=0 else -3),textcoords='offset points',
                                      ha='center',va='bottom' if value>=0 else 'top',fontsize=8)
                    else:
                        axis.text(px,.04,'N/A',transform=axis.get_xaxis_transform(),ha='center',fontsize=8)
            axis.set_xticks(x,[f'{height:g}' for height in heights])
            axis.set_xlabel('CPR target height AGL (m)',fontsize=12)
            axis.set_ylabel(QUANTITATIVE[metric],fontsize=13)
            axis.tick_params(labelsize=11)
            axis.text(.02,.98,f'Max |time difference|: {window:g} min',transform=axis.transAxes,
                      va='top',fontsize=10)
            axis.grid(axis='y',alpha=.25,zorder=0)
            axis.axhline(0,color='gray',linewidth=.6)
            axis.spines[['top','right']].set_visible(False)
            axis.margins(y=.35)
    figure.legend(handles=[Patch(facecolor=PRODUCTS[p][1],label=PRODUCTS[p][0]) for p in products],
                  loc='upper center',ncol=2,frameon=False,fontsize=13)
    figure.tight_layout(rect=(0,0,1,.96))
    figure.savefig(path,dpi=160,bbox_inches='tight')
    plt.close(figure)


def run(args):
    summary=json.loads((args.input_dir/'summary.json').read_text())
    if summary.get('complete') is not True:
        raise ValueError('completed height analysis required')
    metrics=pd.read_csv(args.input_dir/'metrics_by_height.csv')
    output=args.output_dir or args.input_dir/'reports'
    for policy in args.policies:
        for support in ('height_specific','common_fovs','common_profiles'):
            for surface in ('all','ocean','land','coast'):
                table=metrics[(metrics.confidence_policy==policy)&(metrics.sample_support==support)
                              &(metrics.surface_class==surface)]
                if table.empty:
                    continue
                target=output/policy/support/surface
                target.mkdir(parents=True,exist_ok=True)
                lines=['# CPR Height Sensitivity','',f'Confidence policy: {policy}. Surface: {surface}.',
                       summary['support_definitions'][support],'',summary['confidence_policies'],'',
                       'Reference: native fixed-AGL CPR mass flux, liquid-water-equivalent mm/h. '
                       f"Categorical snow threshold is >={summary['snow_threshold_mm_h']:g} mm/h; both-snow intensity comparison uses >{summary['snow_threshold_mm_h']:g} mm/h. "
                       'Full metrics, sample counts and rejection diagnostics are in the parent analysis directory.',
                       'Common-support both-snow samples must be above threshold at ALL tested heights. '
                       'Thus the same sample membership is used at each height, within each product comparison.',
                       summary['limitations'],'']
                for sample,subset in [('common_total','all_valid'),('pairwise','both_snow')]:
                    selected=table[(table['sample']==sample)&(table['subset']==subset)]
                    selected.to_csv(target/(subset+'_metrics.csv'),index=False)
                    charts(selected,['kge_2009','cc','rmse_mm_h'],target/(subset+'_kge_cc_rmse.png'))
                    charts(selected,['mae_mm_h','bias_mm_h'],target/(subset+'_mae_bias.png'))
                    if subset=='all_valid':
                        for window,group in selected.groupby('max_abs_time_minutes'):
                            group=group.sort_values(['target_height_m','product'])
                            categorical=pd.DataFrame({'Height (m)':group.target_height_m.map(lambda v:f'{v:g}'),
                                'Product':group['product'].map(lambda p:PRODUCTS[p][0]),'N':group.n.map(lambda v:f'{v:,}')})
                            for column,label in CATEGORICAL.items():
                                categorical[label]=group[column].map(number)
                            table_png(categorical,target/f'categorical_{window:g}min.png')
                (target/'report.md').write_text('\n'.join(lines)+'\n')
                print(f'Height reports: {target}',flush=True)
    return 0


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=Path('statistics_outputs/2026/01_heights'))
    parser.add_argument('--output-dir',type=Path)
    parser.add_argument('--policies',nargs='+',choices=['baseline','high_moderate'],default=['high_moderate'])
    raise SystemExit(run(parser.parse_args()))
