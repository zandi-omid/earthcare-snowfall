# CPR fixed-height sensitivity

Reuses the completed January source inventory and individual nearest-ATMS
assignments. No new collocation, interpolation, footprint weighting, or changes
to the original NetCDFs or existing 1000 m metrics.

## Extraction

- Targets: 500, 750, 1000, 1250, 1500 m AGL; nearest native bin, tolerance 60 m.
- Verify compatible native WGS84 height/elevation definitions and exact ACM/TC
  coordinate agreement; AGL = height - elevation. No inferred geoid correction.
- Geometry first, independently of snowfall availability; never search upward.
- Native fills masked; valid flux kg m-2 s-1 * 3600 gives mm/h. Valid zeros stay
  zero. Uncertainty in ln(flux) is retained, not multiplied or linearly averaged.
- Baseline uses existing strict ACM quality 0 and verified native AC-TC rules:
  exclude ground/subsurface, unknown and clutter classes, unresolved confidence,
  extinguished and no-data confidence. Other valid classes are not forced zero.
- Separate high/moderate-confidence sensitivity additionally accepts only codes
  whose actual file definitions say high or moderate confidence. In inspected
  BC files these are 0-9; the existing classification checks still apply.
  Low-confidence codes are excluded only in this sensitivity subset, not
  declared universally unusable. In particular code 11 has missing ATLID data;
  code 13 indicates a possible radar artefact/insects. Raw codes remain saved.

## Means and Samples

Mean valid CPR estimates, including zeros, per existing ATMS observation +
baseline + absolute CPR orbit across adjacent frames. Default minimum valid
fraction remains 0.5, against ALL assigned CPR profiles, with at least one valid
profile. ERA5 total snowfall is averaged over exactly those valid CPR members;
every member must have valid ERA5. Native ATMS value/quality remain unchanged.
Surface labels come from the verified 0 ocean / 1 land / 2 coast cache; no mode.

Three comparisons are written:

1. `height_specific`: each height's own valid CPR members and eligible FOVs.
2. `common_fovs`: height-specific means but only FOVs eligible at every height.
3. `common_profiles`: CPR members must be valid at ALL heights before averaging;
   same members for all CPR heights and ERA5. Also requires FOV eligibility at
   every height. This is stricter and may lose many clutter-affected FOVs.

Metrics retain pairwise and common-total NOAA/ERA5 eligibility. Categorical
events use >=0.01 mm/h on all-valid samples; conditional quantitative metrics
use CPR AND product >0.01. For common supports, conditional snow eligibility is
also intersected across ALL heights, preserving identical sample membership.
Native rates are uncapped. +/-15/30/60-minute windows filter saved assignments.

The source inventory must be verified duplicate/conflict-free; this January
inventory has zero duplicates/conflicts. Workers also reject duplicate profile
keys within an orbit. Source fingerprints, geometry and native definitions are
verified. Changed sources or inconsistent native ATMS values fail the run.

## Commands

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -u -m earthcare_snowfall.analyze_height_sensitivity \
  --output-dir statistics_outputs/2026/01_heights \
  --heights 500 750 1000 1250 1500 \
  --height-tolerance-m 60 --workers 24
python -m earthcare_snowfall.report_height_sensitivity \
  --input-dir statistics_outputs/2026/01_heights
```

Use a NEW output directory for another analysis. `--orbits 09078` restricts a
validation run to one complete absolute orbit, not just frame 09078B. Worker
processes own complete orbits; memory is bounded to active orbits, not a month
of vertical columns. Progress is printed per orbit and saved in `progress.json`.
Default reports use `high_moderate`; add `--policies baseline high_moderate` to
plot both policies. All policies' numeric metrics are always retained.

## Outputs

- `selected_heights/BASELINE/*_heights.nc`: raw selected bin, actual AGL and
  deviation, mass flux/error, raw classes and quality, temperature, independent
  validity masks/reasons, baseline and high/moderate estimates. Atomic writes;
  selected values checked before `.part` rename. Original data are read-only.
- `fov_height_samples.csv.gz`: wide per-FOV/pass/window means, valid and zero
  profile counts, valid fractions and actual selected height ranges at each
  target, for both policies and member definitions. Common-FOV eligibility is
  applied during metrics; it is not a duplicated set of input rows.
- `metrics_by_height.csv`: KGE2009, CC, RMSE, MAE, bias and categorical metrics,
  N and contingency counts, split by policy/support/surface/window/product.
- `profile_rejection_counts.csv`, `selected_code_counts.csv`: matched in-period
  profile-level diagnostics within the maximum window, not independent FOVs.
- `source_extraction_audits.json`: datum, source versions, native definitions,
  vertical spacing and provenance for every extracted frame.
- `best_tested_heights.csv`: metric-specific optima and ties, with N. Exploratory
  agreement among tested heights, not a universal optimal surface snow level.
- `reports/POLICY/SUPPORT/SURFACE/`: quantitative bar plots by height for all
  windows, categorical tables and complete metric CSVs.

Keep sampling-count changes and low-altitude clutter exclusions visible when
interpreting height effects. Prefer common-support results for direct height
comparisons, alongside height-specific coverage. No uncertainty intervals or
independent held-out selection are provided. Processor 11.50/BC versus PDD
11.60 caveats remain in native extraction audits. Ocean labels do not establish
ocean retrieval validity or resolve sea ice/inland lakes.
