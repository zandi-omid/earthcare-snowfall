# CPR averaging per existing ATMS assignment

This is the first step following the advisor meeting. It uses **only existing
nearest-FOV assignments**, as selected by the user. It does not establish that CPR
profile centers are physically inside a variable-size ATMS footprint ellipse.
The provisional center-distance cutoff is 25 km, with the existing time window.

## Arithmetic Mean

For each ATMS observation ID and CPR pass, average screened valid CPR rates at
1000 m AGL, including recorded zeros. Exclude missing/rejected estimates from
the numerator and denominator; never replace them with zero. Save assigned,
valid and valid-zero counts, the valid fraction, and the unconditionally available
mean separately from the coverage-screened mean. Default coverage is >=50% of
assigned profiles, configurable; this is a provisional diagnostic safeguard,
not an advisor instruction and not physical area coverage. No snow-intensity
threshold is applied before averaging. Raw uncertainty is not propagated because
ln-space errors and between-profile covariance require a separate treatment.

## Three Frame Previews

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -u -m earthcare_snowfall.preview_atms_fov_average \
  collocation_datasets/2026/01/09076D_earthcare_atms_era5_v001.nc \
  collocation_datasets/2026/01/09078B_earthcare_atms_era5_v001.nc \
  collocation_datasets/2026/01/09080F_earthcare_atms_era5_v001.nc
```

Output: `scene_figures/fov_average_validation/FRAME/`, containing:

- `FRAME_fov_average_comparison.png`: individual CPR, FOV-mean CPR, NOAA and ERA5.
- `FRAME_fov_averages.csv`: one record per assigned FOV/pass in the selected frame.
- `FRAME_fov_members.csv.gz`: raw/screened profile values, identities and repeated
  FOV means for traceability. Repetition is for plotting, not metric weighting.
- `FRAME_fov_average_summary.json`: settings, counts, screening audit and scope.

Gray background means geometrically matched profiles; white gaps are unmatched.
Log display omits SFR <0.01 but those valid values/zeros remain in all means and
tables. Use `--yscale linear` to display zeros directly. The lower panel shows
assigned and valid CPR counts. ERA5 is averaged along exactly the valid CPR
members, NOT resampled at ATMS centers; require every valid CPR member to have
a valid ERA5 value for that ERA5 average.

**Preview scope:** only members of the selected frame contribute. A FOV crossing
a frame boundary may have additional members outside that preview. Use the
monthly evaluator below to combine same-pass members across frame boundaries.

## Full-Month Averaging and Metrics

Run separately after reviewing the previews:

```bash
nohup python -u -m earthcare_snowfall.evaluate_atms_fov \
  --input-dir statistics_outputs/2026/01 \
  --output-dir statistics_outputs/2026/01_fov \
  --time-windows 15 30 60 \
  --max-distance-km 25 \
  --min-valid-fraction 0.5 \
  --snow-thresholds 0.01 0.1 \
  --workers 24 \
  > earthcare_fov_202601.log 2>&1 < /dev/null &
echo $! > earthcare_fov_202601.pid
```

Reads the completed profile database in read-only mode. SQL groups by ATMS ID,
baseline and CPR absolute orbit, combining adjacent frames without mixing
different CPR passes. No new collocation search and no per-row Python SQLite
insertion. With `--workers 24`, an initial read-only scan plans complete CPR-orbit
partitions using rowid ranges. Then 24 processes aggregate separate orbits;
adjacent frames in an orbit always stay together. The parent streams the tables
to one output file and accumulates the metrics. The source database is never
indexed or modified. The planning scan and final output writer are sequential;
24 workers do not imply 24-fold speedup. Per-orbit progress, elapsed time and ETA
are printed after planning. Output row order may vary, but group membership and
metric definitions are unchanged. Default `--workers 1` retains sequential
chunked processing; `--chunk-rows` controls that sequential query's chunk size.
The same FOV may appear at several time-window settings, intentionally. Different
CPR passes encountering the same ATMS observation remain separate encounters;
counts of unique FOVs and repeated encounters are reported.

`fov_samples.csv.gz` includes missing/coverage-excluded estimates and diagnostic
reasons. `threshold_0p01/` and `threshold_0p1/` each contain `metrics.csv` and
`summary.json`, compatible with `report_sfr_metrics.py`. These thresholds define
events AFTER averaging; no low-intensity values are discarded from all-valid
quantitative metrics. NOAA must pass its saved quality screening for evaluation;
CPR averaging itself does not require NOAA snow detection.

```bash
python -m earthcare_snowfall.report_sfr_metrics --input-dir statistics_outputs/2026/01_fov/threshold_0p1
```

Do not interpret these as independent full-footprint area means or verified
surface snowfall. Additional vertical levels/layer means, AC-TC snow-class fractions,
physical footprint geometry and +/-90/120-minute rematching remain later steps.
Existing profile-level products/results are left unchanged.

## Native Surface-Type Stratification

```bash
python -u -m earthcare_snowfall.evaluate_fov_surface \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_fov/by_surface \
  --snow-threshold 0.01 --workers 24 --reports
```

Recovers `ATMS/Sfc_type` from the unchanged source collocations recorded in the
profile evaluation. Verifies native definitions: 0 ocean, 1 land, 2 coast.
All copies of an ATMS observation must agree; there is no majority vote or CPR
surface classification. Missing, unexpected and conflicting codes remain in
the audit but are excluded from classified metrics. No new spatial matching,
averaging or geographic mask. Lakes and sea ice are not independently resolved;
surface labels alone do not establish over-ocean retrieval applicability.

Writes `surface_observations.csv.gz`, `surface_counts.csv`,
`metrics_by_surface.csv`, and a provenance summary. Each of `ocean/`, `land/`
and `coast/` contains `metrics.csv`, `summary.json`, and, with `--reports`,
`reports/common_total_all_valid/` (categorical tables and quantitative bars)
plus `reports/pairwise_both_snow/` (conditional quantitative bars).
All-valid events use >=0.01 mm/h, preserving native valid zeros; both-snow
intensity comparisons require CPR and the product each strictly >0.01 mm/h.
These use the original screened 1000 m AGL CPR FOV means, the same-profile ERA5
means, and saved NOAA quality eligibility. Windows are +/-15/30/60 minutes.
Counts remain FOV/CPR-pass encounters, not individual CPR profiles. All other
results remain unchanged; choose an empty output directory for each rerun.

## Conditional Intensity Comparison

For a supplemental quantitative comparison, require BOTH the screened CPR FOV
mean and the compared product to be strictly >0.01 mm/h. NOAA and ERA5 use
separate pairwise samples, so their N can differ. This is a snow-intensity-only
comparison, not an overall performance assessment. Detection metrics must use
the original all-valid sample; filtering to both-snow cases removes misses and
false alarms by construction. No rates are capped at 10 mm/h for evaluation.

Recompute from the saved FOV table without new aggregation or matching:

```bash
python -m earthcare_snowfall.evaluate_fov_both_snow \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_fov/threshold_0p01_both_snow \
  --snow-threshold 0.01
python -m earthcare_snowfall.report_sfr_metrics \
  --input-dir statistics_outputs/2026/01_fov/threshold_0p01_both_snow \
  --sample pairwise --subset both_snow
```

The separate output retains metrics and provenance; reports contain quantitative
CSV, bar charts and a Markdown table with N. Existing all-valid results are not
modified. Future `evaluate_atms_fov.py` runs also include `pairwise/both_snow` rows
in each threshold's metrics file.

## Exact-Center Coverage Maps

```bash
python -m earthcare_snowfall.plot_atms_collocation_coverage \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_fov/coverage_60min \
  --time-window 60 --radius-km 25 --workers 24
```

Reads geometric matches at ONE saved time-window setting, with no snow or
quality filter. Deduplicates by ATMS observation ID across CPR profiles, frames
and passes. Recovers native ATMS center coordinates from the exact source
collocations recorded in the completed profile evaluation; source fingerprints
and cross-file coordinate agreement are checked. Missing centers are fatal,
not silently dropped. No latitude/longitude gridding or coordinate rounding.

Outputs `coverage_centers.png` (uniform small dots),
`coverage_local_counts.png` (same actual centers, colored by distinct ATMS
observations within 25 km, including self), `coverage_centers.csv.gz` and
`summary.json`. Counts use spherical great-circle distances with mean Earth
radius 6371.0088 km; WGS84 native longitude/latitude is displayed with PlateCarree.
The colored map uses discrete count bands of four (1-4, 5-8, 9-12, 13-16
for this month), not a snowfall-rate or logarithmic color scale.
Adjacent observations and separate revisits both contribute: this is NOT the
number of independent satellite passes, footprint overlap, or areal density.
The CSV separately records observation counts at exactly identical coordinates
and repeated FOV/pass encounters. Physically nearby but unequal coordinates
remain distinct. Use a new output directory for another window or radius.

## Gridded Coverage

```bash
python -m earthcare_snowfall.plot_gridded_atms_coverage \
  --input-dir statistics_outputs/2026/01_fov/coverage_60min \
  --output-dir statistics_outputs/2026/01_fov/coverage_60min_grid_1deg \
  --grid-degrees 1 --count-step 5
```

Uses the cached distinct ATMS centers, not the source snowfall columns. Counts
each observation once in a 1 x 1 degree cell, conserving the total observation
count; does not sum or average the earlier 25 km neighborhood counts. Outputs
`coverage_grid.png`, `coverage_grid.nc` (counts, coordinates and cell bounds)
and `summary.json`. Zero means no observed centers; zeros are masked only in
the map and show the land/ocean basemap. The colorbar is continuous and linear,
from 1 to the maximum cell count, with tick spacing set by `--count-step`.
Dark coastlines are drawn above the grid at 1.5-point width.
No interpolation, smoothing, or snowfall filtering. Cell areas
vary with latitude: this is sampling count, not density per square kilometre.
The original exact-center maps are retained.

## Snowy and Non-Snowy Profile Fractions

FOV CSVs also contain rate-based counts and fractions at 0.01 and 0.1 mm/h
(monthly evaluator uses its configured `--snow-thresholds`). Snowy means a valid
CPR rate >= threshold; non-snowy means a valid rate below threshold, including
zero. These fractions use **valid CPR profile count** as denominator and add to
one when any profiles are valid. No valid profiles means NaN for both fractions,
not 0% snowfall. Missing/excluded counts and their fraction of all assigned
profiles are separate. Fractions are diagnostic even if coverage is below 50%:
inspect the coverage and validity reason before interpreting them. They measure
the sampled track only, not the FOV's snow-covered area or AC-TC snow-class fraction.
The event classification of the averaged rate is a separate, post-averaging step.

Current upstream masks exclude AC-TC classes with clutter/unknown/ground/subsurface
definitions (including native clutter codes 2-4 in inspected BC files), missing
or undefined classes/confidence, extinguished confidence and no-data confidence,
and nonzero ACM retrieval quality. They do **not** reject every moderate/low
confidence code. For example, defined low-confidence hydrometeor/radar-artefact
codes may still pass if the other conditions pass. A stricter confidence policy
requires re-extracting/screening from native saved fields; this averaging script
does not silently change the existing profile-validity flags.

```bash
PYTHONPATH=tests python -m unittest -v test_evaluate_atms_fov test_preview_atms_fov_average
```
