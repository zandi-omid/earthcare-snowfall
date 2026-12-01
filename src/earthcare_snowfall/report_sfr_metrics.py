"""Make categorical tables and quantitative bar charts from finished evaluation."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


PRODUCTS = {'NOAA': ('NOAA SFR', '#d62728'),
            'ERA5_sf': ('ERA5 total', '#0072b2'),
            'ERA5_csf': ('ERA5 convective', '#009e73'),
            'ERA5_lsf': ('ERA5 large-scale', '#9467bd')}
CATEGORICAL = {'pod': 'POD', 'far': 'FAR', 'csi': 'CSI',
               'frequency_bias': 'Freq. bias', 'accuracy': 'Accuracy',
               'specificity': 'Specificity', 'f1': 'F1', 'ets': 'ETS', 'hss': 'HSS'}
COUNTS = ['n', 'hits', 'misses', 'false_alarms', 'correct_negatives']
QUANTITATIVE = {'kge_2009': 'KGE (2009)', 'cc': 'Pearson CC',
                'rmse_mm_h': 'RMSE (mm/h)', 'mae_mm_h': 'MAE (mm/h)',
                'bias_mm_h': 'Mean bias (mm/h)'}


def number(value, decimals=3):
    return f'{value:.{decimals}f}' if np.isfinite(value) else 'N/A'


def load_results(args):
    summary_path = args.input_dir/'summary.json'
    if not summary_path.exists():
        raise ValueError('summary.json is absent: wait for the evaluation to finish successfully')
    summary = json.loads(summary_path.read_text())
    if summary.get('complete') is not True:
        raise ValueError('evaluation is not complete/successful; inspect summary.json before reporting')
    metrics = pd.read_csv(args.input_dir/'metrics.csv')
    required = {'product', 'max_abs_time_minutes', 'sample', 'subset',
                'snow_threshold_mm_h', *COUNTS, *CATEGORICAL, *QUANTITATIVE}
    missing = required-set(metrics.columns)
    if missing:
        raise ValueError(f'metrics.csv is missing columns: {sorted(missing)}')
    numeric = required-{'product', 'sample', 'subset'}
    for column in numeric:
        metrics[column] = pd.to_numeric(metrics[column], errors='raise')
    selected = metrics[(metrics['sample']==args.sample) & (metrics['subset']==args.subset)
                       & metrics['product'].isin(args.products)].copy()
    if selected.empty:
        raise ValueError('no metrics match the requested sample/subset/products')
    if selected.duplicated(['product', 'max_abs_time_minutes']).any():
        raise ValueError('duplicate product/window rows; do not pool different configurations')
    if selected.snow_threshold_mm_h.nunique()!=1:
        raise ValueError('mixed event thresholds cannot be reported together')
    if not np.isfinite(selected.max_abs_time_minutes).all():
        raise ValueError('nonfinite time windows')
    for window, group in selected.groupby('max_abs_time_minutes'):
        if set(group['product'])!=set(args.products):
            raise ValueError(f'missing requested product at time window {window}')
        if (group[COUNTS].isna().any().any() or (group[COUNTS]<0).any().any()
                or (group[COUNTS]%1!=0).any().any()):
            raise ValueError('contingency counts must be nonnegative integers')
        if not (group[['hits','misses','false_alarms','correct_negatives']].sum(axis=1)==group.n).all():
            raise ValueError('contingency counts do not sum to N')
        primary = group[group['product'].isin(['NOAA', 'ERA5_sf'])]
        if args.sample=='common_total' and primary.n.nunique()>1:
            raise ValueError('common-total NOAA and ERA5 counts disagree')
    return selected.sort_values(['max_abs_time_minutes','product']), summary


def table_png(frame, path):
    figure, axis = plt.subplots(figsize=(max(10, 1.2*len(frame.columns)), 1.2+.55*len(frame)))
    axis.set_axis_off()
    table = axis.table(cellText=frame.values, colLabels=frame.columns, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(12)
    table.scale(1, 1.7)
    table.auto_set_column_width(col=list(range(len(frame.columns))))
    for (row, column), cell in table.get_celld().items():
        cell.set_edgecolor('#cccccc')
        cell.set_linewidth(.5)
        if row==0:
            cell.set_facecolor('#e9eef1')
            cell.set_text_props(weight='bold')
        elif row%2==0:
            cell.set_facecolor('#f6f6f6')
    figure.savefig(path, dpi=180, bbox_inches='tight', pad_inches=.15)
    plt.close(figure)


def bar_charts(selected, products, columns, path):
    windows = sorted(selected.max_abs_time_minutes.unique())
    figure, axes = plt.subplots(1, len(columns), figsize=(5*len(columns), 5.5), squeeze=False)
    x = np.arange(len(windows), dtype=float)
    width = .75/len(products)
    for axis, column in zip(axes[0], columns):
        for j, product in enumerate(products):
            values = selected[selected['product']==product].set_index('max_abs_time_minutes').reindex(windows)[column]
            positions = x+(j-(len(products)-1)/2)*width
            finite = np.isfinite(values.to_numpy(float))
            axis.bar(positions[finite], values.to_numpy()[finite], width=width*.92,
                     color=PRODUCTS[product][1], zorder=3)
            for position, value in zip(positions, values):
                if np.isfinite(value):
                    axis.annotate(number(value), (position, value), xytext=(0, 5 if value>=0 else -5),
                                  textcoords='offset points', ha='center',
                                  va='bottom' if value>=0 else 'top', fontsize=10)
                else:
                    axis.text(position, .02, 'N/A', transform=axis.get_xaxis_transform(),
                              ha='center', va='bottom', fontsize=10)
        axis.set_xticks(x, [f'{window:g}' for window in windows])
        axis.set_xlim(-.6, len(windows)-.4)
        axis.set_xlabel('Maximum |ATMS time difference| (min)', fontsize=12)
        axis.set_ylabel(QUANTITATIVE[column], fontsize=14)
        axis.tick_params(labelsize=12)
        axis.axhline(0, color='#777777', linewidth=.7, zorder=2)
        axis.grid(axis='y', alpha=.25, zorder=0)
        axis.margins(y=.25)
        axis.spines[['top','right']].set_visible(False)
    figure.legend(handles=[Patch(facecolor=PRODUCTS[p][1], label=PRODUCTS[p][0]) for p in products],
                  loc='upper center', ncol=len(products), frameon=False, fontsize=13)
    figure.tight_layout(rect=(0, 0, 1, .88))
    figure.savefig(path, dpi=180, bbox_inches='tight', pad_inches=.15)
    plt.close(figure)


def markdown_table(frame):
    return '\n'.join(['| '+' | '.join(frame.columns)+' |',
                      '| '+' | '.join(['---']*len(frame.columns))+' |'] +
                     ['| '+' | '.join(map(str, row))+' |' for row in frame.values])


def run(args):
    selected, summary = load_results(args)
    output = args.output_dir or args.input_dir/'reports'/f'{args.sample}_{args.subset}'
    output.mkdir(parents=True, exist_ok=True)
    keys = ['product','max_abs_time_minutes','sample','subset','snow_threshold_mm_h']
    if args.subset!='both_snow':
        selected[keys+COUNTS+list(CATEGORICAL)].to_csv(output/'categorical_metrics.csv', index=False)
    selected[keys+['n']+list(QUANTITATIVE)].to_csv(output/'quantitative_metrics.csv', index=False)
    unit = summary.get('statistical_unit','CPR profile')
    text = ['# Snowfall Evaluation', '', f'Reference: CPR at 1000 m AGL. Sample: {args.sample}; subset: {args.subset}.',
            (f'Both CPR and product SFR > {selected.snow_threshold_mm_h.iloc[0]:g} mm/h.'
             if args.subset=='both_snow' else f'Event: SFR >= {selected.snow_threshold_mm_h.iloc[0]:g} mm/h.'), '',
            f'Statistical unit: {unit}. Descriptive results; reused observations can remain correlated.',
            'CPR above-surface ice flux and ERA5/NOAA surface snowfall have different measurement support.',
            f'No confidence intervals. N/A denotes undefined metrics, not zero. Counts refer to {unit} records.',
            'FAR is false-alarm ratio. Positive bias means product exceeds CPR. Rates are linear and uncapped.',
            'Time windows filter saved ATMS matches, not ERA5 intervals or newly rematched observations.', '']
    if args.subset=='cpr_snow':
        text += ['**Conditional CPR-snow subset: categorical scores do not represent overall detection skill.**', '']
    if 'surface_selection' in summary:
        selection=summary['surface_selection']
        text += [f"Surface: native ATMS Sfc_type = {selection['code']} ({selection['name']}).",'']
        text += [summary.get('applicability_caveat',''),'']
    if args.subset=='both_snow':
        text += ['**Conditional intensity comparison only: separate CPR/product snow samples. '
                 'Sample sizes may differ; categorical detection scores are deliberately omitted.**', '']
    if 'scientific_definition' in summary:
        text += [summary['scientific_definition'], '']
    for window, group in selected.groupby('max_abs_time_minutes'):
        group = group.set_index('product').loc[args.products].reset_index()
        scores = pd.DataFrame({'Product': [PRODUCTS[p][0] for p in group['product']],
                               'N': [f'{int(n):,}' for n in group.n]})
        if args.subset=='both_snow':
            for column,label in QUANTITATIVE.items():
                scores[label]=group[column].map(number).to_numpy()
            text += [f'## Absolute ATMS Time Difference <= {window:g} Minutes','',markdown_table(scores),'']
            continue
        for column, label in CATEGORICAL.items():
            scores[label] = group[column].map(number).to_numpy()
        counts = group[['product']+COUNTS].copy()
        counts['product'] = counts['product'].map(lambda p: PRODUCTS[p][0])
        counts = counts.rename(columns={'product':'Product'})
        for column in COUNTS:
            counts[column] = counts[column].map(lambda value: f'{int(value):,}')
        token = f'{window:g}min'
        table_png(scores, output/f'categorical_scores_{token}.png')
        table_png(counts, output/f'categorical_counts_{token}.png')
        text += [f'## Absolute ATMS Time Difference <= {window:g} Minutes', '',
                 markdown_table(scores), '', markdown_table(counts), '']
    bar_charts(selected, args.products, ['kge_2009','cc','rmse_mm_h'], output/'quantitative_kge_cc_rmse.png')
    bar_charts(selected, args.products, ['mae_mm_h','bias_mm_h'], output/'quantitative_mae_bias.png')
    (output/'report.md').write_text('\n'.join(text)+'\n')
    provenance = dict(input_directory=str(args.input_dir.resolve()), sample=args.sample, subset=args.subset,
                      statistical_unit=unit,
                      products=args.products, evaluation_configuration=summary.get('configuration'),
                      metrics_sha256=hashlib.sha256((args.input_dir/'metrics.csv').read_bytes()).hexdigest(),
                      summary_sha256=hashlib.sha256((args.input_dir/'summary.json').read_bytes()).hexdigest())
    (output/'report_configuration.json').write_text(json.dumps(provenance, indent=2)+'\n')
    print(f'Reports written to: {output.resolve()}')
    return 0


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir', type=Path, default=Path('statistics_outputs/2026/01'))
    p.add_argument('--output-dir', type=Path)
    p.add_argument('--sample', choices=['common_total','pairwise'], default='common_total')
    p.add_argument('--subset', choices=['all_valid','cpr_snow','both_snow'], default='all_valid')
    p.add_argument('--products', nargs='+', choices=list(PRODUCTS), default=['NOAA','ERA5_sf'])
    return p


if __name__=='__main__':
    args = parser().parse_args()
    if len(set(args.products))!=len(args.products):
        raise SystemExit('ERROR: products must be unique')
    try:
        raise SystemExit(run(args))
    except (OSError, ValueError, KeyError) as error:
        raise SystemExit(f'ERROR: {error}')
