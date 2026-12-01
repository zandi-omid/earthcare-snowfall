# EarthCARE snowfall collocation

Research tools for comparing EarthCARE ACM-CAP vertical ice mass flux with
NOAA ATMS snowfall rate and ERA5 snowfall. Preserve individual EarthCARE profiles,
then average eligible CPR estimates per assigned ATMS observation for evaluation.
CPR is the comparison reference, not surface truth.

## Repository layout

```text
src/earthcare_snowfall/   Python package: acquisition, matching, plots, evaluation
tests/                   Synthetic regression tests
configs/                 Nonsecret collocation configurations
docs/                    Methods, NetCDF schema, and run instructions
pyproject.toml           Package metadata and dependencies
```

Data, results, logs, papers, and credentials stay local and are excluded from Git.
Their existing directory layout is unchanged:

```text
earthcare_data/ACM_CAP_2B/YYYY/MM/DD/
earthcare_data/AC__TC__2B/YYYY/MM/DD/
box_data/                         NOAA ATMS inputs
era5_data/YYYY/MM/DD/
collocation_datasets/YYYY/MM/
scene_figures/FRAME/
statistics_outputs/
```

## Setup

On Rain, use the existing environment and install the package once:

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -m pip install --no-deps --no-build-isolation -e .
```

For a new checkout with Python 3.10 or newer:

```bash
git clone git@github.com:zandi-omid/earthcare-snowfall.git
cd earthcare-snowfall
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[download]'
```

Run commands from the project root: configuration data paths are relative to
the working directory. Review `configs/earthcare_atms_config.json` before use.
Cartopy may download Natural Earth basemap files on first plotting.

**Commands now use `python -m earthcare_snowfall.MODULE`, rather than root-level
`python MODULE.py`.** See the [migration notes](docs/WORKSPACE_CLEANUP.md).

## 1. Build collocation files

The monthly runner recursively discovers completed inputs, selects source
versions using metadata, indexes ATMS times, and writes one verified NetCDF per
frame. Classification and fixed-height extraction are integrated; plotting is
separate.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

nohup python -u -m earthcare_snowfall.run_earthcare_month \
  --config configs/earthcare_atms_config.json \
  --input-dir earthcare_data/ACM_CAP_2B \
  --start 2026-01-01 --end 2026-01-31 \
  --workers 24 --output-dir collocation_datasets/2026/01 \
  > earthcare_collocation_202601.log 2>&1 < /dev/null &
echo $! > earthcare_collocation_202601.pid
```

Monitor with `tail -f earthcare_collocation_202601.log` and
`cat collocation_datasets/2026/01/progress.json`. Add `--plan-only` to inspect
selection before processing. Review `batch_summary.json` and
`scene_manifest.json` for failures. Choose worker counts appropriate to the
machine; do not run concurrent writers in the same output directory.

## 2. Plot saved scenes

```bash
python -m earthcare_snowfall.plot_saved_earthcare_scene \
  --input-dir collocation_datasets/2026/01 --frame 09283B \
  --temperature --fov-average --sfr-color-cap 10

python -m earthcare_snowfall.plot_saved_earthcare_scene \
  --input-dir collocation_datasets/2026/01 \
  --random --count 5 --seed 42 --min-cpr-1000m-mean 0.1 \
  --temperature --fov-average --sfr-color-cap 10
```

Outputs go to `scene_figures/FRAME/`: map, snowfall curtain, rate comparison,
generalized AC-TC classes, classification confidence, and X-MET temperature.
The snowy-scene selection affects visual review only. Frame previews average
contributors within that frame; monthly evaluation combines adjacent frames
within a CPR pass.

## 3. Evaluate FOV averages

Run the evaluation stages in order: extract a profile database, compute FOV
means, then write metric tables and figures. Optional surface and multi-height
analyses reuse those verified records.

Follow the complete commands in the **[evaluation runbook](docs/RUNBOOK.md)**.
Use new output directories for new experiments. Installing or importing the
package does not recompute existing results or launch processing jobs.

## Scientific conventions

- Each CPR profile is assigned its nearest eligible ATMS center: provisional
  distance <=25 km and absolute time difference <=60 minutes. Source indices,
  signed/absolute offsets, distances, and unmatched profiles are retained.
  Nearest-center matching does not establish footprint containment.
- Average existing nearest-FOV assignments by ATMS observation, baseline, and
  CPR pass. Include valid zeros; exclude missing/rejected values. The default
  50% valid-profile requirement is not physical area coverage.
- Select the nearest native bin to each target AGL height geometrically first,
  normally within 60 m. Verify height/elevation datums and AC-TC alignment.
  Do not move upward to find a usable or positive rate.
- Convert valid `ice_mass_flux` from kg m-2 s-1 to liquid-equivalent mm/h with
  a factor of 3600. Preserve its ln-space uncertainty unchanged. These
  above-ground estimates and column means are not confirmed surface snowfall.
- Preserve raw flags; verify definitions before screening. Ground, unknown,
  clutter, and obscured/missing estimates remain distinct from valid zero.
  Height analysis also reports a stricter high/moderate-confidence subset.
- ERA5 is a containing-hour surface snowfall estimate sampled at CPR locations.
  Its FOV means use the same valid CPR contributors. X-MET temperature in
  ACM-CAP is auxiliary ECMWF model information, not radar-measured temperature.
- Events use >=0.01 mm/h after averaging. Quantitative metrics include all valid
  values; the separate both-snow subset requires CPR and the compared product
  each >0.01 mm/h. Metrics include KGE (2009), CC, RMSE, MAE, mean bias, and
  categorical scores/counts.
- Plotting hides rates below 0.01 mm/h and caps snowfall color scales at
  10 mm/h by default. Neither display rule changes saved values or metrics.

Inspected ACM-CAP files report processor 11.50, baseline BC; the supplied
product definition is 11.60. Recheck native definitions for other versions.
Ocean labels do not alone establish retrieval applicability. GPM/DPR/GMI and
MRMS ingestion have not been implemented here.

## Documentation

| Topic | Guide |
|---|---|
| Evaluation commands and reports | [Runbook](docs/RUNBOOK.md) |
| Module roles and removed tools | [Code organization](docs/WORKSPACE_CLEANUP.md) |
| Matching and NetCDF groups | [Collocation](docs/README_EARTHCARE_ATMS.md), [schema](docs/EARTHCARE_ATMS_SCHEMA.md) |
| Monthly planning and progress | [Batch processing](docs/README_MONTHLY_BATCH.md) |
| FOV means, fractions, coverage, and surfaces | [FOV analysis](docs/README_FOV_AVERAGING.md) |
| Fixed-height selection | [Fixed heights](docs/README_FIXED_HEIGHT.md) |
| Multi-height and common samples | [Height sensitivity](docs/README_HEIGHT_SENSITIVITY.md) |
| Temperature and native columns | [Temperature](docs/README_TEMPERATURE_HEIGHTS.md) |
| ERA5 acquisition and sampling | [ERA5](docs/README_ERA5.md) |
| MAAP acquisition and local credentials | [EarthCARE downloads](docs/DOWNLOADS.md) |

## Tests

```bash
MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python -m unittest discover -s tests -p 'test_*.py'
```

Tests use temporary synthetic data, without downloading data or launching
monthly jobs.
