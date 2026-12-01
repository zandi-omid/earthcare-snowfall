# Evaluation runbook

Install the package as described in the [README](../README.md). Run from the
project root with completed collocation NetCDFs. The examples use January 2026;
change dates and paths together for another period. No step below rematches
profiles to ATMS. Filtered time windows reuse saved nearest-FOV assignments.

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

Choose **empty output directories** for new analysis runs. Existing January
results already occupy the example paths on Rain: inspect them first, or replace
the paths consistently with new experiment directories. Do not delete completed
results just to rerun these examples. Stages must finish successfully in order.

## 1. Extract a profile table

```bash
nohup python -u -m earthcare_snowfall.analyze_collocated_sfr \
  --input-dir collocation_datasets/2026/01 \
  --start 2026-01-01 --end 2026-01-31 \
  --output-dir statistics_outputs/2026/01 \
  --time-windows 15 30 60 --max-distance-km 25 \
  --snow-threshold 0.01 --workers 24 --chunk-rows 1000000 \
  > earthcare_statistics_202601.log 2>&1 < /dev/null &
echo $! > earthcare_statistics_202601.pid
```

Produces `profiles.sqlite`, `profiles.csv.gz`, metrics, and `summary.json`.
Check `complete` and failures in the summary before continuing. The metrics
at this stage are **profile weighted**; use the following FOV evaluation for
the current aggregated comparison. The source inventory and database are also
inputs to later height analysis. See [profile extraction](README_SFR_STATISTICS.md).

## 2. Average assigned CPR profiles per ATMS observation and pass

```bash
nohup python -u -m earthcare_snowfall.evaluate_atms_fov \
  --input-dir statistics_outputs/2026/01 \
  --output-dir statistics_outputs/2026/01_fov \
  --time-windows 15 30 60 --max-distance-km 25 \
  --min-valid-fraction 0.5 --snow-thresholds 0.01 --workers 24 \
  > earthcare_fov_202601.log 2>&1 < /dev/null &
echo $! > earthcare_fov_202601.pid
```

Produces `fov_samples.csv.gz`, `summary.json`, and
`threshold_0p01/metrics.csv`. CPR means use valid 1000 m AGL estimates, including
zeros. ERA5 means require the same CPR contributors to have valid ERA5 values.
The same ATMS observation in different CPR passes remains separate encounters.
See [FOV methods](README_FOV_AVERAGING.md) for counts, validity, and fractions.

## 3. Produce metric figures and tables

```bash
python -m earthcare_snowfall.report_sfr_metrics \
  --input-dir statistics_outputs/2026/01_fov/threshold_0p01

python -m earthcare_snowfall.evaluate_fov_both_snow \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_fov/threshold_0p01_both_snow \
  --snow-threshold 0.01

python -m earthcare_snowfall.report_sfr_metrics \
  --input-dir statistics_outputs/2026/01_fov/threshold_0p01_both_snow \
  --sample pairwise --subset both_snow
```

Reports are saved beneath each input directory's `reports/`. Default all-valid
reports use a common CPR/NOAA/ERA5 sample and include categorical tables.
Both-snow quantitative reports use separate pairwise CPR/product samples;
they do not report misleading detection scores on hits-only data.

## 4. Optional land/ocean/coast analysis

```bash
python -u -m earthcare_snowfall.evaluate_fov_surface \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_fov/by_surface \
  --snow-threshold 0.01 --workers 24 --reports
```

Verifies native ATMS `Sfc_type` definitions and agreement: 0 ocean, 1 land,
2 coast. Writes `surface_observations.csv.gz`, `surface_counts.csv`,
`metrics_by_surface.csv`, summaries, and separate reports. This cache is
required by height analysis below. Surface labels alone do not establish
retrieval applicability over water, sea ice, or lakes.

## 5. Optional height sensitivity

```bash
nohup python -u -m earthcare_snowfall.analyze_height_sensitivity \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_heights \
  --heights 500 750 1000 1250 1500 --height-tolerance-m 60 \
  --snow-threshold 0.01 --workers 24 \
  > earthcare_height_202601.log 2>&1 < /dev/null &
echo $! > earthcare_height_202601.pid
```

After successful completion:

```bash
python -m earthcare_snowfall.report_height_sensitivity \
  --input-dir statistics_outputs/2026/01_heights
```

Writes selected-bin NetCDFs, FOV/height tables, `metrics_by_height.csv`, rejection
audits, and `reports/POLICY/SUPPORT/SURFACE/`.

- `height_specific`: each height has its own valid contributors and FOVs.
- `common_fovs`: the FOVs are eligible at all heights, but contributors may vary.
- `common_profiles`: the same CPR profiles are valid at all heights and contribute
  to every height's CPR and ERA5 means.

Use common support for interpreting height effects, alongside retained coverage
and rejection counts. Reported best heights are exploratory, not independently
validated optima. See [height sensitivity](README_HEIGHT_SENSITIVITY.md).

## 6. Optional coverage maps

```bash
python -m earthcare_snowfall.plot_atms_collocation_coverage \
  --input-dir statistics_outputs/2026/01_fov \
  --output-dir statistics_outputs/2026/01_fov/coverage_60min \
  --time-window 60 --radius-km 25 --workers 24

python -m earthcare_snowfall.plot_gridded_atms_coverage \
  --input-dir statistics_outputs/2026/01_fov/coverage_60min \
  --output-dir statistics_outputs/2026/01_fov/coverage_60min_grid_1deg \
  --grid-degrees 1 --count-step 5
```

The first uses unique native ATMS centers and 25 km neighbor counts. The second
counts centers in 1-degree cells; it does not aggregate neighborhood counts.
These are geometric sampling counts, not snowfall frequency or area-normalized
density.
