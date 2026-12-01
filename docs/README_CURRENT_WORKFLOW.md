# Current Two-Command Workflow

Use `gdal_py_2` from `/scratch/omidzandi/NOAA_CPT`.

Full native snowfall/temperature columns and selected-height temperature are
described in [temperature and height analysis](README_TEMPERATURE_HEIGHTS.md).

For the advisor-requested CPR averaging by existing ATMS assignments, see
[FOV averaging and three-case validation](README_FOV_AVERAGING.md). This is a
separate workflow and leaves earlier profile-weighted results unchanged.

After monthly construction completes, use the separate
[profile-level snowfall statistics workflow](README_SFR_STATISTICS.md) to collect
CPR at 1000 m AGL, NOAA and ERA5 rates and compute continuous/categorical metrics.
This does not replace or alter scene plotting.

## 1. Construct Collocation NetCDF Files

One script performs matching, preserves all source data, adds AC-TC analysis
classes/confidence and saves one atomic NetCDF file per scene. It does not make
figures. The matching criteria remain configurable: default 25 km and +/-60 min.

```bash
nohup python -u -m earthcare_snowfall.earthcare_atms_pipeline \
  --config configs/earthcare_atms_config.json run \
  --input-dir earthcare_data/ACM_CAP_2B/2026/01/02 --workers 2 \
  > earthcare_complete_20260102.log 2>&1 < /dev/null &
tail -f earthcare_complete_20260102.log
```

Existing index discovery is reused. For another date, first update the index
with the same script's `index --start YYYY-MM-DD --end YYYY-MM-DD` stage.
New products contain `ANALYSIS_CLASSIFICATION` directly alongside source groups
and `MATCH`; no separate classification CLI or duplicated enriched file is
needed. `--classification-mapping path.json` customizes the embedded mapping.
Shared classification verification is in `earthcare_classification_io`;
the superseded extension CLI has been removed.

Integrated construction changes the processing digest, so old unclassified
products are not treated as current outputs. No old or original data is deleted
automatically. Exact same current configuration/code reruns skip verified files.
Do not pass `--quicklooks` to construction; plotting is deliberately separate.

## 2. Select and Inspect One Saved Scene

```bash
# Choose an absolute-orbit/frame ID.
python -m earthcare_snowfall.plot_saved_earthcare_scene --frame 09078B --sfr-color-cap 10

# Choose randomly among scenes with at least one geometric match.
python -m earthcare_snowfall.plot_saved_earthcare_scene --random --seed 42 --sfr-color-cap 10

# More detailed physical classes, with a separate confidence panel.
python -m earthcare_snowfall.plot_saved_earthcare_scene --frame 09078B \
  --classification-mode detailed --sfr-color-cap 10
```

The identifier includes the frame letter; `--orbit` is an alias for `--frame`.
Random selection does not require positive snowfall or a quality filter.
`--input-dir` defaults to `collocation_datasets`; completed classified files are
discovered recursively, ignoring partial/unclassified products. One version per
frame is eligible, preferring integrated products, then the newest creation time.
Explicit frame selection also permits a zero-match scene for diagnosis.

Five separate figures are saved under `scene_figures/FRAME/` by default
(`--output-dir` can change the root): `FRAME_map.png`, `FRAME_vertical_sfr.png`,
`FRAME_sfr_comparison.png`, `FRAME_ac_tc_generalized.png` (or the requested mode), and
`_ac_tc_confidence.png`. No ACM-CAP quality/code panel is plotted. Native quality
fields remain stored unchanged. All profile figures use the same profile-index
limits. No original or saved NetCDF measurement is changed by plotting.

For the full January launch command, progress monitoring, source-version
selection, short filenames and subsequent random checks, see
[README_MONTHLY_BATCH.md](README_MONTHLY_BATCH.md). The batch is launched by
the user, not automatically by plotting or renaming.

ERA5 snowfall is now available through `attach_era5_to_scene.py` for existing
scenes, and directly in future pipeline products when `era5_dir` is configured.
See [README_ERA5.md](README_ERA5.md). Enriched scenes add a black dashed ERA5
hourly-mean total-snowfall curve and status-strip row; all three ERA5 snowfall
fields remain in a separate per-profile `ERA5` group.

Maps show pale blue oceans and light gray land beneath the footprint data.
Subthreshold gray footprints are semi-transparent to keep those backgrounds
visible; colored SFR values are unchanged. Maps use latitude and longitude
grid lines at 10-degree increments, compact
CPR/ATMS UTC coverage headings, actual maximum absolute matched time offset,
configured time-window limit, and small CPR endpoint time annotations. The
maximum is calculated over all finite matched profiles, before scientific
quality or snowfall screening. Per-profile signed and absolute differences
remain in `MATCH`, in seconds; signed differences mean EarthCARE minus ATMS.
Other
figures have no titles. The display palette follows the supplied reference:
generalized snow yellow, rimed snow red, clutter dark red; melting orange,
other precipitation dark blue, other cloud light blue, clear white, ground
brown, unknown gray and missing lavender. Detailed mode uses blue for snow
with possible liquid and pink for rimed snow with possible liquid, without
claiming that possible liquid is confirmed. Colors are plotting overrides only,
not changes to raw classification or saved categorical mappings.

Each snowfall colorbar starts at 0.01 mm/hr and uses the maximum of its source scene,
capped at `--sfr-color-cap` (default 10 mm/hr). A triangular upper extension
appears only when the scene maximum exceeds the cap. The curtain uses the
native vertical flux conversion; numeric colorbar labels use one decimal place.
The map uses its ATMS context swath values.
These maxima need not be equal because they describe different measurements.
All-zero/all-missing scenes use 0.01-0.02 (or the configured cap if smaller) to avoid a degenerate
colorbar; missing and zero remain unchanged in the saved data.
SFR <0.01 mm/hr is excluded from colored display; map subthreshold values are
gray zero-like context. The logarithmic ATMS/CPR fixed-height comparison omits
subthreshold values and zeros from display as gaps. Missing values
remain missing, not zero. The 0.01 colorbar label is not rounded to 0.0.
The figures retain native heights and elevation; no confirmed surface estimate
is introduced. Add `--fov-average --temperature` for the current 1000 m assigned-FOV
comparison and X-MET curtain; see the [main README](../README.md). Numerical fixed-height extraction separately
verifies shared datums from actual AC-TC definitions and coordinate agreement.
See [README_FIXED_HEIGHT.md](README_FIXED_HEIGHT.md) for 500/1000-m AGL extraction.
