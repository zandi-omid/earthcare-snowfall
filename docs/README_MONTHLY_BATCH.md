# January EarthCARE-ATMS-ERA5 Batch

The batch is prepared, not submitted. Run in `gdal_py_2` from this directory.

## Start the Batch

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT

nohup python -u -m earthcare_snowfall.run_earthcare_month \
  --config configs/earthcare_atms_config.json \
  --input-dir earthcare_data/ACM_CAP_2B \
  --start 2026-01-01 --end 2026-01-31 \
  --workers 24 \
  --output-dir collocation_datasets/2026/01 \
  > earthcare_collocation_202601.log 2>&1 < /dev/null &

echo $! | tee earthcare_collocation_202601.pid
```

The machine reports 24 logical CPUs. This command uses 24 worker processes
for collocation, with numerical-library thread counts fixed to one per worker.
Planning and indexing run first, sequentially. Disk access, metadata reads and
compression can limit speed; 24 workers does not imply 100% CPU use throughout.
Do not launch a second batch in the same output directory. No figures are
generated during the batch. Rerunning the same command reuses verified outputs
with the same input/configuration/software fingerprint. It does not skip a
file merely because that filename exists.

## Progress and Results

```bash
tail -f earthcare_collocation_202601.log
cat collocation_datasets/2026/01/progress.json
ps -fp "$(cat earthcare_collocation_202601.pid)"
```

The log distinguishes planning, ATMS indexing (updates every 500 granules),
and parallel collocation. Collocation prints a persistent progress line per
completed frame: `[done/total percent]`, frame, status, new/reused/failed counts,
elapsed minutes and estimated remaining minutes. Frame completion order is
not observation-time order. Initial/resumed ETA may be rough.

The output folder contains:

- `input_plan.json`: actual observation coverage, source selection, every
  processing alternative, excluded frames and preflight errors.
- `atms_index.sqlite`: month-specific scan-time index, separate from the
  earlier January 2 index; full boundary-frame time windows are covered.
- `atms_available_coverage.json`: actual available ATMS scan-time extent.
- `scene_manifest.json`: successful, reused and failed scene records/errors.
- `progress.json`: current phase/counts/ETA; `batch_summary.json`: final status.
- `09078B_earthcare_atms_era5_v001.nc` and equivalent per-frame products.

Failures do not silently disappear. A bad source candidate is recorded during
preflight; other eligible scenes can proceed. A processing error is logged per
scene, and processing continues. The batch exits nonzero if any requested
preflight/processing work failed. A hard worker failure is recorded as a
failed future; no unverified `.part` file is accepted as a complete product.

Use `--plan-only` with the same arguments to prepare a selection report without
indexing ATMS or creating collocation NetCDF files. A real January 2 preflight
selected 124 frames with zero errors. Header processing times in both ISO UTC
and the ESA `UTC=...` form are supported.

## Scientific Selection

The date range is inclusive UTC. Source filenames only provide a broad date
prefilter; actual decoded profile times determine whether a granule overlaps
the period. One ACM-CAP product is chosen per **baseline/frame** (default BC),
using the latest header `processingStartTime`, then processor version, then
path for exact ties. Every alternative is retained in the plan; source files
are never deleted. The selected same-baseline AC-TC partner must be unique.
Coordinate/frame alignment is checked during processing. An unreadable source
candidate is not silently replaced with an older version.

The supplied NOAA-20 files cover January 2-31, not January 1, and extend only
seconds into February 1. Calendar-boundary matching is consequently limited
to the NOAA data actually present. Index search coverage is not a claim of
gap-free NOAA observations. Unmatched CPR profiles remain present and missing,
not zero. The temporal/spatial eligibility remains **absolute time <=60 min,
WGS84 center distance <=25 km**; the nearest eligible ATMS center is assigned
per CPR profile. This is not footprint containment or all possible ATMS pairs.

Each NetCDF retains raw native measurements/flags, matching distances and
signed/absolute time differences, classifications, fixed 500/1000-m estimates
and diagnostics, and per-profile ERA5 sf/csf/lsf accumulations/rates/provenance.
Plots compute exploratory vertical means on read; those are not a new
near-surface retrieval. ERA5 is an hourly accumulation at its own grid support,
not an instantaneous observation or subject to the CPR-ATMS time cutoff.

Whole granules and frame margins remain unchanged. For January-only analysis,
require `MATCH/in_analysis_period == 1` as well as the chosen matching/quality
masks. Before statistical metrics, handle repeated native observations across
frame margins using `MATCH/earthcare_profile_key`. Multiple CPR profiles may
also share an ATMS FOV; do not treat those assignments as independent ATMS
observations without defining the analysis unit. No empirical snowfall or
scene-mean threshold is applied to discard zero-snow scenes during this batch.

## Short Names and Provenance

Current scene files now use explicit versions, without hashes in filenames:

- `09078B_earthcare_atms_v001.nc`
- `09078B_earthcare_atms_era5_v001.nc`
- `09078B_fixed_height_v001.nc`

A new processing identity gets the next unused `vNNN`; fingerprints remain
in NetCDF attributes. File schema version and filename processing version are
distinct. Raw ESA/NOAA/ERA5 input names are unchanged. Existing NetCDFs were
renamed without altering their contents. Embedded historical filenames remain
historical provenance; `scene_filename_aliases.json` maps them to current
locations. The readers/ERA5 attachment resolve those aliases where needed.
External manifests/reports were updated. Older duplicate figure versions
were preserved in `scene_figures/FRAME/archive/` instead of removed.

Figures have stable short names such as `09078B_map.png`,
`09078B_sfr_comparison.png`, `09078B_vertical_sfr.png`,
`09078B_ac_tc_generalized.png`, and `09078B_ac_tc_confidence.png`.
They show the selected saved version; replotting replaces that frame's current
figures, not its versioned NetCDF data.

## Review After Completion

```bash
python -m earthcare_snowfall.plot_saved_earthcare_scene \
  --input-dir collocation_datasets/2026/01 --random --seed 42

python -m earthcare_snowfall.plot_saved_earthcare_scene \
  --input-dir collocation_datasets/2026/01 --frame 09078B
```

Use another seed to review more scenes. `--scene path/to/frame_v001.nc`
selects an exact saved version; `--sfr-only` redraws only the rate comparison.
Short filenames and metadata-only discovery support both old and new outputs.
Boxplots, scatterplots and categorical/quantitative metrics are the next stage,
after checking the month's failures, coverage, sample independence and masks.
