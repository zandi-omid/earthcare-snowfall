# Full columns and temperature-aware height analysis

The existing January collocation NetCDFs already retain full native arrays in
`ACM_CAP_2B`: `ice_mass_flux`, derived `snowfall_rate`, `ice_mass_flux_error`,
`height`, `elevation`, `temperature`, `pressure`, `specific_humidity`, retrieval
flags, and aligned full AC-TC classifications/confidence. These are not reduced
to the 1000 m estimates. For example, frame 09283B has 5001 profiles x 242 bins.
Its temperature is explicitly labelled `atmospheric temperature from X-MET`,
units K: auxiliary meteorology, not a CPR radar measurement and not ERA5 t2m.

## Selected-Height Temperature

Selected-height temperature below is for derived analysis only. To view the
**whole temperature column**, use the scene plotter's `--temperature` option;
this does not reduce the curtain to one selected height.

```bash
python -u -m earthcare_snowfall.plot_saved_earthcare_scene \
  --input-dir collocation_datasets/2026/01 --frame 09283B \
  --temperature --fov-average --sfr-color-cap 10 \
  --output-dir scene_figures/temperature_fov_review
```

Writes six PNGs under `scene_figures/temperature_fov_review/09283B/`:
`09283B_map.png`, `09283B_vertical_sfr.png`, `09283B_sfr_comparison.png`,
`09283B_ac_tc_generalized.png`, `09283B_ac_tc_confidence.png`, and
`09283B_temperature.png`. Temperature displays the native above-ground
column up to 20 km, actual profile-dependent heights, a 0 C
contour and X-MET label. Missing/native fill and unmatched profiles are blank;
no snowfall intensity/classification/retrieval-quality mask is applied to
temperature. Below-terrain bins are excluded only after verifying compatible
height/elevation datums. Temperature JSON records the masks, units and bounds.
The temperature scale is linear, using displayed scene minima/maxima capped at
-20/+20 C. Constant or entirely saturated scenes use a small nonzero color span
within those caps. Blue is the cold end and red the warm end; the white midpoint
is not necessarily 0 C. A lower/upper triangle appears only if displayed valid
temperatures are strictly below -20 / above +20 C, respectively. Values exactly
at the limits do not trigger triangles. Saturation is for display only: the full
native values, conversion and contour calculation remain unchanged.
Terrain is drawn as a thick green solid line with a white halo; the 0 C isotherm
is a thinner dark line with a narrow white halo. A legend above the panel replaces
inline contour labels. Coincident lines retain their true coordinates rather
than being artificially separated.

`--fov-average` replaces the old comparison with screened CPR means per existing
assigned ATMS FOV at 1000 m, including valid zeros, plus individual CPR points,
NOAA and ERA5. It is not a moving-average filter. The CPR-mean legend explicitly
states the selected height (currently 1000 m AGL). The companion FOV CSVs retain
members, valid/missing counts and rate-based snowy/non-snowy fractions. This
scene diagnostic uses the frame's members only, not neighboring-frame members.
The legacy five-figure behavior remains available without these new flags.

`earthcare_fixed_height.extract` now includes:

- `temperature_at_selected_bin_k`, units K.
- `temperature_at_selected_bin_c`, units degree_Celsius; K minus 273.15.
- Full native temperature attributes and sampling/units diagnostics in the audit.

Temperature is sampled at exactly the same geometric native bin selected for
mass flux, without interpolation or searching for a usable/positive value.
Keep `selected_bin_index`, actual AGL height and `geometry_valid` when using it.
Temperature remains available even when snowfall is rejected by quality/classes.
Missing temperature/unknown units remain missing, not zero, and do not change
the independent snowfall-validity mask. Temperature at 1000 m must not be
interpreted as surface or 2 m temperature.

The existing native columns remain available for testing fixed heights, layers,
whole-column diagnostics and freezing/melting-layer structure. 1000 m AGL is a
provisional reference, not a proven optimal or ATMS-equivalent height. Any best
height identified from January should subsequently be checked on other scenes
or months instead of being treated as independent validation.

## Enrich Existing Scenes Without Rematching

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -m earthcare_snowfall.extract_earthcare_fixed_height \
  --frame 09283B --input-dir collocation_datasets/2026/01 \
  --target-heights-m 500 750 1000 1250 1500 \
  --height-tolerance-m 60 \
  --output-dir collocation_outputs/temperature_height_validation
```

Writes a small derived NetCDF, CSV and JSON; the source collocation file and full
native profiles remain unchanged. New temperature fields are present in these
derived files and in newly constructed integrated collocations, not retroactively
in the older `ANALYSIS_FIXED_HEIGHT` groups (whose full native temperature is
already present separately). The original scalar monthly statistics database
does not acquire new heights or temperature merely by changing this extractor;
that evaluation/export requires a separate rerun or enrichment.

## Optional Fresh Monthly Construction

Matching is unchanged: nearest eligible ATMS center, 25 km, +/-60 min. New
`earthcare_atms_temperature_config.json` adds targets 500, 750, 1000, 1250,
1500 m AGL with the existing 60 m tolerance and unchanged quality policy.
Use a separate output directory to preserve January results:

```bash
nohup python -u -m earthcare_snowfall.run_earthcare_month \
  --config configs/earthcare_atms_temperature_config.json \
  --input-dir earthcare_data/ACM_CAP_2B \
  --start 2026-01-01 --end 2026-01-31 --workers 24 \
  --output-dir collocation_datasets/2026/01_temperature \
  > earthcare_collocation_temperature_202601.log 2>&1 < /dev/null &
echo $! > earthcare_collocation_temperature_202601.pid
```

This fresh run duplicates full native columns and repeats matching; it is **not
necessary just to access temperature or other altitudes**. It has not been
submitted. Existing matches are sufficient for the current <=60 min comparison.
Wider time windows or a different association algorithm would require rematching.

FOV averages should remain derived analysis: average only the valid CPR members
at the chosen height, retain zeros, counts, quality diagnostics and temperature
coverage. For temperature-conditioned evaluation, record temperature ranges and
how mixed-temperature FOVs are handled; averaging temperature alone can conceal
crossing a freezing layer. Surface-temperature stratification is a separate
definition that must not be substituted with selected-bin temperature.
