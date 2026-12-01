# Select snowier scenes for visual inspection

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -u -m earthcare_snowfall.plot_saved_earthcare_scene \
  --input-dir collocation_datasets \
  --random --count 5 --seed 42 \
  --min-cpr-1000m-mean 0.1 \
  --sfr-color-cap 10 \
  --output-dir scene_figures/cpr_mean_above_0p1
```

For a month-wide sample **after monthly collocation finishes**, use
`--input-dir collocation_datasets/2026/01` instead.

The criterion is strictly **mean > 0.1 mm/h** for screened CPR at 1000 m AGL over
matched profiles (MATCH/status=0), restricted to MATCH/in_analysis_period=1 when
present. Stored retrieval/classification validity rules apply; older files use
the shared fixed-height extractor. Include every valid zero and subthreshold
positive value; exclude missing/invalid estimates from the denominator. Do not
apply the figure's 0.01 display threshold or 10 mm/h color cap to this mean.

This is a profile-weighted mean, not a footprint mean or a positive-only mean.
Repeated assignments to one ATMS FOV do not change the CPR-profile weighting.
NOAA SD/dqf screening is not an additional selection criterion for this CPR-only
mean. Scene selection does not recompute matches or change source values.

Latest/preferred completed version per frame is chosen before screening, with no
fallback to an older version just because it is snowier. Shuffle frames using
the seed, then take the first N passing frames without replacement; selection is
uniform among qualifying frames, not weighted toward higher snowfall. It is
reproducible for a fixed input inventory, but new files can change selection.
If fewer than N qualify, exit with an explicit error before plotting.

Console output reports means, valid counts and matched counts for each inspected
candidate. Each accepted scene gets `scene_selection.json` with the actual mean,
valid count/fraction, zero count, fixed-height screening configuration, input
scene path, threshold and random seed. No minimum valid-coverage requirement is
imposed: inspect those diagnostics, particularly for sparse valid retrievals.

This is **only an exploratory plotting filter**. Do not apply it to the full-month
statistics by default: selecting on CPR snowfall would bias occurrence and
quantitative comparisons. CPR at 1000 m is above-surface ice flux, not confirmed
surface snowfall.

## Matched-Area Zoom

By default all profile panels zoom from the first to the last matched in-period
CPR profile. Native profile indices remain on the x axis, so a matched region
such as 2300-2700 is not relabelled 0-400. Gaps inside that span remain blank in
curtains and line plots and remain identified in the availability strip; separate
segments are not concatenated. The map zooms to matched geolocations with 10%
padding (at least 25 km on each projected axis). Color limits for the SFR curtain
use matched profiles and map limits use NOAA context points inside that view.
Full-profile diagnostic CSV files are unchanged by the visual crop.

The SFR comparison shades matched profile runs light gray, with white background
for unmatched gaps and no vertical boundary lines. Shading stays behind the data;
the availability strip retains its original categorical colors. Small labels
identify verified ATMS platforms/orbits from source headers. Shading indicates
geometric collocation, not necessarily positive snowfall or valid CPR retrievals.
Adjacent matched runs assigned to different orbits remain continuously shaded;
their orbit labels distinguish the passes. Actual segment indices/orbit labels
are recorded in the SFR vertical-means JSON audit. Missing orbit metadata does
not prevent marking gaps; orbit identities are never inferred from time gaps.

Pass `--full-frame` to restore the full-frame view. Existing figures must be
regenerated to see these changes; original NetCDF measurements are not modified.

Use `--frame 09078B --min-cpr-1000m-mean 0.1` to require a particular frame to pass
the same test. Existing commands without a threshold retain unfiltered selection.
