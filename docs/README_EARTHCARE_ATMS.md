# Individual-Profile EarthCARE/ATMS Coincidences

The current construction command includes AC-TC classes/confidence in each
NetCDF file; plotting is separate. See [current workflow](README_CURRENT_WORKFLOW.md).
Historical `--quicklooks` examples below are superseded by that guide.

For documented detailed/overview AC-TC classes, independent confidence panels,
and optional evaluation selections, see [AC-TC groups](README_AC_TC_GROUPINGS.md).
These derived groups are included during construction.

This is the primary dataset-construction pipeline. It preserves every native
ACM-CAP profile in a granule, aligns AC-TC, and attaches the nearest spatial
ATMS observation among time/distance-eligible candidates. Multiple profiles
may share an ATMS observation. No footprint averaging, positive-snow scene
selection, retrieval-quality filtering, or vertical interpolation occurs during
geometric matching. Fixed-height diagnostic groups are added
after matching without removing native profiles. Use the separate saved-scene
plotter described in the [main README](../README.md).

## Environment and Inputs

Use the existing `gdal_py_2` environment. Required modules: numpy, scipy,
pyproj, netCDF4, h5py, pandas, and xarray. Optional quick looks also use
matplotlib and cartopy. No authentication is needed for local processing.
Original files are never modified. Dependency versions are stored in outputs.

- ACM-CAP: finalized `.h5` files in `earthcare_data/ACM_CAP_2B/`.
- AC-TC: exactly one same-baseline, same-orbit/frame file in
  `earthcare_data/AC__TC__2B/`; ambiguous versions fail explicitly.
- NOAA SFR: finalized `.nc` granules in `box_data/`.

The inspected product is NOAA-20 (`platform=N20`, `instrument=ATMS`), not
NOAA-21. Platform names come from each file's metadata. Its native dimensions
are 12 scans x 96 pixels x 22 channels. `AT` contains file-labelled brightness
temperatures in Kelvin. Native SFR, SD, dqf, FLAGS, IWP, De, PROB, surface type,
viewing angles, satellite height/range, and scan calendar fields are retained.
Channel-specific geolocation, spectral labels, and reliable footprint polygons
are not supplied; none are fabricated. BeamTime is scan-level seconds from
1958-01-01 UTC, checked from its own metadata; pixels share a scan time.

SFR's declared valid_range excludes zero and values above 10. Raw fields and
attributes are preserved, but `ATMS/SFR_decoded` explicitly retains zeros and
outliers, masking only declared fills and applying packing exactly once.
`ATMS/SD_code` similarly retains unresolved native codes (including -17).
Do not let a default NetCDF valid_range mask turn them into missing silently.
The FLAGS attribute names two conditions as bit0; its bits are not guessed.

## Run

Run from `/scratch/omidzandi/NOAA_CPT`; relative configuration paths resolve
against the working directory. CLI settings override the JSON configuration.

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT

# Discovery index: inclusive UTC dates; adds the configured time margin.
python -u -m earthcare_snowfall.earthcare_atms_pipeline --config configs/earthcare_atms_config.json \
  index --start 2026-01-02 --end 2026-01-02

# One representative granule, all its profiles, no snow/quality selection.
python -u -m earthcare_snowfall.earthcare_atms_pipeline --config configs/earthcare_atms_config.json run \
  earthcare_data/ACM_CAP_2B/2026/01/02/ECA_EXBC_ACM_CAP_2B_20260102T090129Z_20260107T122414Z_09078B.h5 \
  --workers 1 --quicklooks

# All completed granules that day, including nonsnow scenes.
nohup python -u -m earthcare_snowfall.earthcare_atms_pipeline --config configs/earthcare_atms_config.json \
  run --input-dir earthcare_data/ACM_CAP_2B/2026/01/02 --workers 2 \
  > earthcare_atms_20260102.log 2>&1 < /dev/null &
echo $! > earthcare_atms_20260102.pid
disown
```

Only the two representative scenes have been run during validation, not the
whole day. Re-index the desired dates when expanding coverage, changing the
time tolerance, or adding/modifying ATMS sources. For January, use
`index --start 2026-01-01 --end 2026-01-31` before processing January scenes.
Index coverage is checked before scene processing. Unknown filename formats
are read rather than dropped; known filenames preselect granules with a
60-second rounding margin, then actual decoded scan times establish index
intervals. Failed indexing is reported and blocks matching rather than
silently omitting inputs.

The SQLite time index caches actual intervals, platform, schema, attributes,
and size/mtime fingerprints. Candidate discovery uses indexed interval
overlap, not an all-pairs file comparison. Observation matching separately
tests each pair's actual time and WGS84 distance.

## Matching and Scientific Choices

- `max_abs_time_difference_minutes=60`: provisional +/-60-minute interpretation
  of a 120-minute total window. Signed differences are EarthCARE minus ATMS.
- `max_distance_km=25`: provisional center-distance cutoff, not containment.
- Spherical unit-vector cKDTree with a conservative WGS84 radius finds spatial
  candidates; exact pyproj WGS84 geodesic distances determine eligibility/rank.
- Rank eligible observations by distance, absolute time difference,
  lexicographic source filename, scan index, pixel index. No combined score or
  one-to-one assignment. Invalid geolocation/time is ineligible; quality or
  snowfall values do not influence association.
- Native ATMS sampling measured on three scans/granules near this scene:
  cross-track center spacing ~16.1-16.4 km near nadir and ~66.9-69.1 km at
  edges; along-track ~17.3-17.8 km. A 25-km limit is generous near nadir and
  may reject valid edge associations. It is not scientifically validated as
  a universal cutoff. Per-match center spacings, viewing angles, scan/pixel
  indices and range are saved for later sensitivity tests.
- NOAA reports channel-dependent nadir footprints of approximately 16, 32,
  and 75 km. These are not interchangeable, nor a specification of the
  retrieval's effective footprint. Without polygons/channel registration,
  containment mode is unavailable; nearest-center mode remains operational.

The saved within_15/30/60-minute flags permit post-filtering the assigned
pairs. Filtering a 60-minute assignment is NOT equivalent to selecting the
nearest observation under a stricter window: a different eligible center may
be selected. Reprocess with a tighter configured window for that experiment.

## Scenes, Reruns, and Outputs

One scene is one full completed ACM-CAP granule, including native margins and
unmatched rows. It is not a GMI-swath crossing. Adjacent granules may overlap;
this is intentional, recorded in metadata, and recognizable through stable
EarthCARE profile keys. Do not pool overlapping scene rows without checking
these keys. Duplicate input copies/ambiguous AC-TC versions are rejected.

Filename:
`EARTHCARE_ATMS_COIN_<platforms>_<firstUTC>_<lastUTC>_<frame>_<digest12>_v001.nc`.
Times come from observations, never the processing timestamp in filenames.
The digest covers schema, processing software, scientific configuration, and
source fingerprints/metadata. Different settings or source/software revisions
produce distinct products. Native units, flags and packing are preserved;
`ice_mass_flux * 3600` is added as a vertical liquid-equivalent snowfall rate,
not surface snowfall. Log-space uncertainty is unchanged.

Outputs are written to `.nc.part`, checked, and atomically renamed. Reruns
skip only complete, configuration-compatible files with required native
variables, consistent counts, and valid matching records. One output-directory
lock prevents concurrent batch writers. Failed scenes enter the manifest and
do not stop other scenes. Any failure yields a nonzero batch exit status.

`scene_manifest.json` is an atomic JSON array, one record per output product
(or failed scene attempt), with sources, platform, frame/orbit, baseline,
actual time coverage, dateline-safe bounds, counts, threshold summaries,
15/30/60-minute subset counts, processing digest, status, and failure reason.
Input fingerprints use source filename, size and nanosecond mtime, not full
input-file content hashes. Processing software uses SHA256; package versions
are recorded. See `EARTHCARE_ATMS_SCHEMA.md` for groups/variables.

Optional quick looks read the saved file, not original matching candidates:
native vertical snowfall, raw categorical AC-TC, native quality status, ATMS
SFR along individual CPR records, and scene-centered stereographic context.
Actual EarthCARE/ATMS times are labelled separately. Display-only SFR masking
does not remove any records or zeros from the dataset.

## Definitions and Remaining Uncertainties

The inspected ACM-CAP processor is 11.50, baseline BC; the supplied PDD was
11.60. Product headers and actual classification definitions are preserved.
File code 12 is melting snow; 17 is snow and supercooled liquid, NOT clutter.
Code 3 is possible snow in clutter; 6 is heavy mixed-phase precipitation,
not automatically snow. No binary snow mask is applied. Unresolved codes are
listed in the classification audit. Native missing values, unknown=-1,
ground=0, clear=1, and clutter classes remain separate raw codes.

ACM-CAP attributes alone do not establish the elevation datum. Fixed-height
extraction now verifies the explicit WGS84-ellipsoid definitions in the actual
AC-TC file and exact coordinate agreement with ACM-CAP before deriving AGL.
No geoid correction is needed for those same-datum operands. The 11.50/11.60
version caveat remains recorded. New pipeline products include
`ANALYSIS_FIXED_HEIGHT` with separate 500/1000-m estimates and diagnostics;
existing products can be read without rerunning collocation. No footprint
means or confirmed surface snowfall are derived. See [README_FIXED_HEIGHT.md](README_FIXED_HEIGHT.md).

ERA5 remains optional and separate: `collocate_era5_snowfall.py` still provides
hourly snowfall along saved profile tables. Its nearest-grid/hour-interval
sampling is not horizontal/temporal interpolation. Pressure/model-level
temperature, humidity, geopotential, and compatible vertical references are
not available in our current single-level downloads. A future environment
group can attach profile-level fields without changing MATCH or native bins;
TPW must remain a column variable. No unsupported vertical extrapolation is
introduced.

## References Versus Adaptations

Turk's ATBD (Sections 2-5) and 2021 paper (Section 2, Appendix A) motivate
profile-reference nearest neighbors, repeated assignments, native measurements
and indices, separate swath context, source provenance, and NetCDF grouping.
Their +/-15-minute orbital coincidences, GMI S1/S2 registration, and DPR
vertical remapping are not copied as EarthCARE/ATMS rules. Our +/-60 minutes,
25 km, granule scene boundaries, 50-scan context default, groups/schema,
WGS84 ranking, and resumability are documented adaptations.

- Local references: `papers/CSATGPM_COIN_ATBD.pdf`,
  `papers/remotesensing-13-02264-v2.pdf`.
- ATMS instrument: https://www.star.nesdis.noaa.gov/cris/ATMS_background.php
- EarthCARE classification/retrieval context:
  https://amt.copernicus.org/articles/16/3459/2023/

Tests: `python -m unittest test_earthcare_atms_pipeline -v`.
Real-scene validation is recorded in `collocation_datasets/validation_report.json`.
