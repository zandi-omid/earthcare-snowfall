# Monthly profile-level snowfall comparison

Run **after** the month collocation finishes. This is separate from scene plotting
and never modifies source NetCDFs or the running collocation code.

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
nohup python -u -m earthcare_snowfall.analyze_collocated_sfr \
  --input-dir collocation_datasets/2026/01 \
  --start 2026-01-01 --end 2026-01-31 \
  --output-dir statistics_outputs/2026/01 \
  --time-windows 15 30 60 \
  --workers 24 \
  --chunk-rows 1000000 \
  --max-distance-km 25 --snow-threshold 0.01 \
  > earthcare_statistics_202601.log 2>&1 < /dev/null &
echo $! > earthcare_statistics_202601.pid
tail -f earthcare_statistics_202601.log
```

Output directory must be empty, preventing accidental overwriting or concurrent
writers. Use a new directory when rerunning with different settings.
An explicit `--limit-files 3` is available for small tests, not full-month results.
File-level progress, percent complete and an extraction-stage ETA are printed to
the log. `--workers 24` runs up to 24 parallel scene readers (default 1). Reads
are bounded to at most one outstanding scene per worker; results are consumed
in source order so deduplication remains deterministic. Workers are single-threaded
and spawned without inheriting HDF5 or SQLite handles. Database writes/deduplication,
CSV compression and pooled metrics remain sequential; this is not a guarantee of
24x speedup, especially on shared storage or when writing becomes the bottleneck.
The final metric/export passes use `--chunk-rows` rows at a time (default
1,000,000). Larger chunks do not change the per-scene extraction/SQLite writing
stage or scientific results; they increase memory use in the later passes.

## Saved Tables

- `profiles.csv.gz`: one row per unique CPR profile within requested UTC dates,
  including unmatched and excluded profiles; rates in mm/h, missing cells blank.
- `profiles.sqlite`: equivalent queryable `samples` table, plus dedup identities.
- `metrics.csv`: pooled metrics by product, time window, sample, intensity subset.
- `summary.json`: inputs, processing digests, source file size/mtime, fixed-height
  configuration/datum audit, flag metadata, counts, failures and limitations.
- `duplicate_conflicts.csv` when overlapping profiles disagree. Both conflicting
  records are excluded from metrics; the first row remains for audit, flagged
  `conflict=1`. Conflicts or file failures cause nonzero exit and `complete=false`.

Rows retain raw and screened CPR 1000 m estimates, selected native bin, actual
AGL height, height error, native mass flux, ln-space uncertainty, raw ACM/AC-TC
flags, independent validity masks/reason, NOAA SFR/SD/dqf and observation ID,
signed and absolute time difference, distance, ERA5 total/convective/large-scale
rates, ERA5 interval endpoints and grid distance, and original scene/profile keys.
Raw rates are not capped at 10 mm/h or rounded to plotting precision.

## Screening and Sampling

CPR reference is the stored **nearest bin to 1000 m AGL**, selected geometrically
before validity screening, using the file's verified datum and saved screening
configuration (normally 60 m tolerance, ACM quality 0, no ground/unknown/clutter
and no obscured/missing confidence). No search for positive snowfall. Older saved
scenes without the fixed-height group use the shared extractor. Mixing different
fixed-height configurations fails explicitly rather than silently pooling them.

CPR is an above-surface vertical ice flux reference, **not surface snowfall truth**.
Valid native kg m-2 s-1 flux is multiplied by 3600 to obtain liquid-equivalent
mm/h; its ln-space uncertainty is unchanged. ERA5 is the saved hourly surface
rate, not instantaneous snowfall at 1000 m.

Default NOAA eligibility: `dqf=0` and `SD in {0,1}`, plus finite nonnegative SFR.
Both snow and no-snow cases are needed for detection statistics. Do not filter to
SD=1, and do not invent zero for SD=0: only a recorded valid zero stays zero.
Unresolved SD codes (such as -17), missing flags and bad quality are excluded.
Change explicit selections with `--noaa-dqf-codes` / `--noaa-sd-codes`;
source definitions are retained in the summary. No flag remapping is performed.

All metrics require matched CPR profiles in the requested period, distance within
the configured cutoff, and actual saved absolute ATMS time offset within each
window. Tightening the window filters **existing matches**, not rematching to a
different ATMS observation. ERA5 uses its saved containing hourly interval, not
the ATMS time window; the window determines which CPR reference samples enter.

`pairwise` uses valid CPR and each product independently. `common_total` requires
valid CPR, NOAA and ERA5 total on the same profiles; component comparisons also
require their own valid rate. `all_valid` includes valid zeros and subthreshold
rates unchanged. `cpr_snow` conditions on CPR >= event threshold, a secondary
intensity diagnostic; its categorical scores are **not** an unconditional detection
assessment. Prefer `all_valid` categorical metrics for overall detection skill.

Recursive discovery ignores incomplete files and `.part` files. It chooses the
latest creation-time version per frame/baseline/platform key, logging superseded
files. Avoid pointing at a mixture of experiments: use the monthly output folder.
Native profile keys deduplicate identical overlapping margins; conflicting values
are quarantined rather than averaged or arbitrarily accepted. The requested UTC
dates and saved `in_analysis_period` mask both apply.

## Metrics

CPR is reference x, comparison product y. Errors are y-x. All calculations use
linear, uncapped, untransformed rates. CC is Pearson correlation; RMSE, MAE and
mean bias are mm/h. Original **KGE (2009)**:

`KGE = 1 - sqrt((CC-1)^2 + (std(y)/std(x)-1)^2 + (mean(y)/mean(x)-1)^2)`.

KGE alpha/beta are saved separately. Constant series, insufficient samples and
zero reference means have undefined correlations/KGE as applicable (blank/NaN),
not artificial perfect scores. See [Gupta et al. (2009)](https://doi.org/10.1016/j.jhydrol.2009.08.003).

Event definition: rate >= `--snow-threshold` (default 0.01 mm/h). Smaller finite
nonnegative rates are no-event for contingency counts only, not changed to zero.
H=hit, M=miss, F=false alarm, C=correct negative; N=H+M+F+C.

- POD = H/(H+M); FAR = F/(H+F) (false-alarm ratio, not false-positive rate).
- CSI = H/(H+M+F); frequency bias = (H+F)/(H+M).
- Accuracy = (H+C)/N; specificity = C/(C+F); F1 = 2H/(2H+M+F).
- ETS = (H-R)/(H+M+F-R), R=(H+M)(H+F)/N.
- HSS = 2(HC-MF)/[(H+M)(M+C)+(H+F)(F+C)].

Undefined denominators are NaN. Counts are always saved to interpret scores.

These are **profile-weighted descriptive metrics**: repeated ATMS assignments
and ERA5 grid/hour reuse are intentional, not independent observations. No
footprint averaging, confidence intervals, or significance claims are made.
Different spatial/vertical/temporal supports and the chosen matching window
remain scientific limitations. Evaluate FOV-level aggregation and orbit/day-block
uncertainty separately before inferring retrieval performance.

## Tests

```bash
PYTHONPATH=tests python -m unittest -v test_analyze_collocated_sfr
```

## Tables and Bar Charts

After evaluation exits successfully and `summary.json` reports `complete=true`:

```bash
python -u -m earthcare_snowfall.report_sfr_metrics --input-dir statistics_outputs/2026/01
```

Default reports use the common CPR/NOAA/ERA5-total valid sample (`common_total`)
and all valid rates including zeros (`all_valid`). No snowy-scene selection.
Outputs are in `statistics_outputs/2026/01/reports/common_total_all_valid/`:

- `categorical_metrics.csv` and `report.md`: scores and full contingency counts.
- `categorical_scores_15min.png`, `...30min.png`, `...60min.png`: slide-ready tables.
- `categorical_counts_15min.png`, etc.: corresponding profile-count tables.
- `quantitative_kge_cc_rmse.png`: grouped bar plots by product and time window.
- `quantitative_mae_bias.png`: grouped MAE and signed-bias bar plots.
- `quantitative_metrics.csv`: unrounded plotted values and sample counts.
- `report_configuration.json`: selections, evaluation configuration, input hashes.

Plots have separate labeled axes (not a shared scale for incompatible metrics),
no large titles, and retain negative KGE/CC/bias. Undefined scores are N/A, never
zero-height bars; no 10 mm/h cap or logarithmic transformation is applied.
These are descriptive profile-weighted scores, without confidence intervals.
CPR is a 1000 m AGL reference, not verified surface truth. Reported time windows
refer to the saved ATMS match, not the ERA5 hourly interval.

`--sample pairwise` reports independent pairwise validity subsets, whose N may
differ. `--subset cpr_snow` is explicitly conditional and not an unbiased
categorical detection evaluation. Use `--products NOAA ERA5_sf ERA5_csf ERA5_lsf`
to include exploratory ERA5 component comparisons; components are not total
snowfall equivalents. Each selection gets a separate default report subfolder
by sample/subset; specify `--output-dir` to retain different product selections.
Existing reports with matching filenames are replaced when rerun, not source data.

```bash
PYTHONPATH=tests python -m unittest -v test_report_sfr_metrics
```
