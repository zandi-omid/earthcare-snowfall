# Fixed-Height EarthCARE Estimates

This is our **provisional analysis definition**, not an exact instruction from
the advisor. Each profile is sampled at the native bin center geometrically
nearest 500 m AGL and, separately, 1000 m AGL. This is not a layer mean, the
lowest valid bin, or confirmed surface snowfall.

## Datum Verification

Actual AC-TC `height.definition` and `elevation.definition` both specify heights
above the WGS84 ellipsoid. The supplied `papers/AC-TC_PDD_v11.6.pdf` coordinate
table and CDL agree. Before every extraction we require those explicit native
definitions, metre units, identical ACM-CAP/AC-TC height and elevation arrays,
and identical decoded observation times and latitude/longitude arrays.
Only then do we compute `AGL = height - elevation`. An absent definition or
coordinate mismatch produces missing estimates and `datum_unverified`.

Both inputs already use the same datum; **no geoid correction is applied**.
The geoid-offset sign is not inferred and is unnecessary for this subtraction.
The downloaded processors report 11.50, baseline BC; the PDD is 11.60. We rely
on actual file attributes, verify each scene, and retain this version caveat.
This does not establish a conversion for arbitrary EarthCARE products.

## Selection and Validity

Default tolerance: **60 m**, inclusive absolute deviation from the target.
Scene 09078B has approximately 102.89 m lower-atmosphere bin spacing; half
that spacing is about 51.45 m. Sixty metres allows modest grid variation while
remaining tighter than one local bin spacing. This is configurable and is not
automatically enlarged for coarser grids. Full-grid min/median/max spacing is
recorded in every audit; upper-level spacing can approach 496 m.

Select the bin using geometry alone, before looking at flux or flags. Exact
ties select the first native bin index. Record the selected index and height
even when outside tolerance. No finite AGL grid yields index -1. Never move to
another bin because the selected flux is zero, missing, clutter, or unusable.

Separate masks are retained:

- `geometry_valid`: finite AGL, at/above ground, within target tolerance.
- `retrieval_valid`: finite nonnegative decoded flux, verified units, and
  configured ACM-CAP quality selection (default code 0).
- `classification_valid`: resolved native AC-TC classification and confidence,
  excluding unknown/ground/subsurface/clutter and extinguished/no-data
  confidence definitions; optional code lists add further restrictions.
- `validity_status`: intersection of all three; each mask has its own reason.

Raw flux, uncertainty, and codes are retained even if screening excludes them.
`native_snowfall_rate` is decoded finite nonnegative flux multiplied by 3600
only when units are exactly `kg m-2 s-1`; `snowfall_rate` is the screened
estimate. Both use liquid-water-equivalent `mm h-1`. Valid zero values remain
zero. Missing, excluded, nonsnow and clutter observations are never replaced
by zeros. There is no 0.01 plotting threshold in this numerical extraction.

`ice_mass_flux_error` is preserved without conversion, with its original units
and long name. The inspected files describe one-sigma uncertainty in
**ln(ice_mass_flux)**, not mm/h. No uncertainty is manufactured for missing data.
Unresolved codes are unavailable rather than guessed. AC-TC confidence codes
are not interpreted using ACM-CAP quality definitions. Nonzero ACM-CAP flags
can be explicitly included without declaring every nonzero status unusable.

No binary snow-class restriction is applied by default: usable clear or other
atmospheric classifications retain their retrieved values. Code 6 is not
automatically called snow. To analyze directly classified snow, explicitly
select codes 13-17 after reviewing that file's definitions; optionally include
12 for melting snow. Source codes and unfiltered values remain unchanged.

## Commands and Outputs

Extract one existing completed collocation without rerunning matching:

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -m earthcare_snowfall.extract_earthcare_fixed_height --frame 09078B
```

Configurable example:

```bash
python -m earthcare_snowfall.extract_earthcare_fixed_height --frame 09078B \
  --target-heights-m 500 1000 --height-tolerance-m 60 \
  --acm-quality-codes 0,1 --ac-tc-quality-codes 2,3,8 \
  --classification-codes 13,14,15,16,17
```

Use `--scene path/to/completed_scene.nc` instead of `--frame` to select an exact
saved version. `all` disables an optional code-list restriction; inherent
missing/unknown/clutter/obscured checks still apply. Strict quality 0 is the
default. `--output-dir` controls the output root.

Outputs under `collocation_outputs/fixed_height/09078B/`:

- Small `FRAME_fixed_height_vNNN.nc`: `ANALYSIS_FIXED_HEIGHT`, profile x target arrays;
  original scene/digest/manifest references and software provenance.
- Corresponding CSV: one row per original profile per target, including
  selected index, actual AGL height, signed/absolute target deviation, native
  flux, unfiltered/screened rates, uncertainty, codes, masks, and reasons.
- JSON: datum evidence, configuration, source attributes, spacing, validity
  counts, and selected-code counts before and after filtering.

All profiles, including unmatched profiles, are retained. Match status remains
in the referenced source scene; this step does not change spatial/temporal
collocation or average CPR profiles assigned to a shared ATMS FOV.

Future `earthcare_atms_pipeline.py ... run` outputs include this group in the
same atomic NetCDF as collocation. Configure the `fixed_height` object in
`earthcare_atms_config.json`; new software/configuration fingerprints create
new products without overwriting old scenes. No batch rerun is necessary to
inspect existing scenes with the extraction command above. Saved maps and
vertical curtains remain unchanged by extraction.

## ATMS/CPR Comparison Plot

```bash
python -m earthcare_snowfall.plot_saved_earthcare_scene --frame 09078B --sfr-only
```

The current `FRAME_sfr_comparison.png` overlays ATMS (red), CPR 500 m AGL (blue),
CPR 1000 m AGL (green dashed), CPR column mean (purple dotted), and CPR
0-1000 m AGL mean (orange dash-dot). The y-axis is logarithmic, with a five-series
legend above the axes, enlarged labels, and no large title. Other figures
remain legend-free. Only geometrically matched profiles are plotted. The CPR curves
use screened fixed-height estimates, not surface snowfall or FOV averages.
Zeros, missing estimates and rates below 0.01 mm/hr appear as gaps, not an
artificial positive floor; native values remain unchanged. No line-value cap
is applied: `--sfr-color-cap` affects map/curtain colorbars only.

If a scene includes `ANALYSIS_FIXED_HEIGHT`, its estimates and selections are
used. For older scenes extraction is performed on read with the stored
fixed-height configuration, or the documented defaults if absent. To use a
separately extracted file with different quality/tolerance settings, add
`--fixed-height-file path/to/scene_fixed_height.nc`. The source processing
digest must agree. The regular five-figure plotting command includes the same
comparison; `--sfr-only` leaves the other figures untouched.

A categorical strip beneath the curves shows one row per series, aligned to
the same EarthCARE profile indices. Its colors distinguish displayed rates
(green, >=0.01), small positive rates (gold, <0.01), valid zeros (blue), missing
or excluded estimates (dark gray), and no ATMS match (near-white). No-match
takes precedence: a CPR value may exist there, but is outside this comparison.
Missing/excluded combines retrieval, screening, and geometric/coverage
failures; use the fixed-height and vertical-mean diagnostics for exact reasons.
These are derived display categories, not native quality/classification codes.
Codes 0-4 in that order are saved per profile/series in
`_sfr_display_status.csv`; the vertical-mean JSON records their labels/counts.
The native values and all screening rules remain unchanged.

### Exploratory Vertical Means

Means are per individual CPR profile, **not** averages across ATMS FOVs.
Because native vertical spacing is nonuniform, these are **thickness-weighted
means**, not simple arithmetic means of bins. Cell boundaries are inferred
from adjacent height-center midpoints; end cells extend by half the adjacent
spacing. No snowfall values or codes are interpolated.

- Column mean: usable native bins with centers at/above ground, to the
  uppermost native cell boundary (the actual top varies by profile).
- Lower-layer mean: usable native bin centers within 0-1000 m AGL, with their
  thicknesses clipped to this interval. Centers above 1000 m are not used.
- Formula: `sum(SFR * usable intersecting thickness) / sum(usable thickness)`.
- The same ACM-CAP/AC-TC screening configuration as the fixed-height curves
  applies to every included bin. Flags themselves are never averaged.
- Valid zeros are included; missing/unknown/clutter bins are omitted, never
  substituted with zeros. The 0.01 display threshold is applied after averaging.
- Default uses any positive usable thickness. Thus partial-layer estimates
  are **available-bin means**, not fully observed layer means. Each profile's
  usable thickness, fraction, bin/zero counts, unthresholded mean, domain top,
  and validity reason are saved in `_sfr_vertical_means.csv` beside the figure.
  The JSON companion records configuration, definitions and provenance.
- To require at least 50% usable thickness, add `--mean-min-coverage 0.5`.
  Coverage is measured against 1000 m for the lower layer and against the
  ground-to-top span for the column, including gaps due to excluded bins.
  A failed coverage threshold gives missing; the raw available-bin mean is
  still recorded for diagnosis. Nonmonotonic, duplicate, or missing height
  grids yield missing rather than a silently repaired grid.

These exploratory vertical means are neither confirmed surface snowfall nor
ATMS-equivalent retrievals. No uncertainty in the mean is inferred from the
native log-flux errors; their vertical covariance is unknown. Existing native
NetCDFs and fixed-height estimates remain unchanged.

## Tests

```bash
python -B -m unittest test_earthcare_fixed_height test_earthcare_atms_pipeline
```
