# EARTHCARE_ATMS_COIN Schema v001

Current construction includes `ANALYSIS_CLASSIFICATION` in the same atomic
scene product, with `analysis_classification_complete=1`. Independent extension
version/completion/digest attributes are retained for validation compatibility;
the integrated classification digest equals the parent processing digest.
No separate enriched product is needed. See `README_CURRENT_WORKFLOW.md`.

NetCDF4, separate source-product groups and matching/context groups. Numeric
native arrays retain their original dtype, fill values, units, scale/offset,
definitions and metadata. Native arrays are copied packed with automatic
scaling disabled, then compared with the written values in profile blocks.
Decoding convenience fields apply packing once. No height or profile
reordering is applied. Compression is configurable (default deflate level 2)
with profile chunks up to 256 and bin chunks up to 242.

## ACM_CAP_2B

`profile` = all native along_track records, including unmatched/margins.
`bin` = native JSG_height. Other dimensions retain their source names.
All ScienceData variables are copied, including time/geolocation, height,
elevation, geoid_offset, ice_mass_flux, ice_mass_flux_error, thermodynamic
profiles, radar/lidar/MSI measurements, diagnostics and quality flags.

Added variables:

| Name | Dimensions | Meaning |
|---|---|---|
| original_along_track_index | profile | Original zero-based ACM-CAP index |
| snowfall_rate | profile, bin | ice_mass_flux * 3600, mm h-1; vertical estimate, not surface snowfall |

Native ice_mass_flux_error remains uncertainty in ln(ice_mass_flux), not mm/h.
The copied native time uses its actual source units/calendar.

## AC__TC__2B

`profile` corresponds exactly to the ACM-CAP record after exact-time joining.
`bin` retains the verified compatible native height grid. All ScienceData
variables and definitions are copied. original_along_track_index identifies
the original AC-TC row, including its differing frame-margin offset.

Alignment checks header orbit/frame, time units/calendar or decoded UTC,
unique times, latitude, longitude, height dimensions and height values.
Extra AC-TC margin rows are reported, not mistaken for matching ACM rows.
Raw synergetic_target_classification distinguishes unknown=-1, ground=0,
clear=1, clutter=2/3/4, and all other file-defined categories. No binary snow
mask or categorical interpolation is applied.

## MATCH

Each variable below has dimension `profile`:

| Name | Units / meaning |
|---|---|
| earthcare_time | UTC seconds since 1970-01-01; decoded from original |
| atms_time | Same UTC convention; scan-level time in current files |
| signed_time_difference_seconds | EarthCARE - ATMS, seconds |
| absolute_time_difference_seconds | Absolute difference, seconds |
| distance_km | WGS84 geodesic center-to-center distance |
| atms_source_index | Index in metadata.atms_sources_json; unmatched -1 |
| atms_scan_index | Original source scan, zero-based; unmatched -1 |
| atms_pixel_index | Original across-track pixel, zero-based; unmatched -1 |
| within_15_minutes / within_30_minutes / within_60_minutes | 0/1 flags for saved assigned pairs, not alternate matching results |
| earthcare_profile_key | SHA256 of UTC time/native latitude/longitude; repeated frame-margin profiles share keys |
| status | Codes below; never a retrieval-quality or snow flag |

Status values/meanings:

0 matched; 1 invalid CPR geolocation/time; 2 no observation within distance;
3 spatial candidates fail the time criterion; 4 no candidate files;
5 no valid ATMS geolocation/time. An exact match is never rejected because
another CPR profile already uses it. Floating match values are NaN/fill for
unmatched rows. Status and source index always distinguish missing matches.

## ATMS

Dimension `profile` matches EarthCARE, NOT unique ATMS FOVs. Native scan-level
values are repeated per matched record; pixel-level values are selected using
original scan/pixel indices. `AT(profile, Channel)` preserves native 22-channel
brightness temperatures when available; channel numbering/order is native
and frequency/polarization labels are not fabricated. Only compatible native
schemas may coexist in this group; differing units/packing/definitions fail
rather than silently mixing products. Unmatched rows remain fill-valued.

All source variables with leading Scanline are retained, including native
BeamTime, scan calendar fields, Latitude/Longitude, SFR, SD, dqf, FLAGS,
PROB, IWP, De, Sfc_type, viewing angles, satellite range/height, and AT.
Original source metadata for each file is also retained in metadata.

Added variables:

- `observation_id`: SHA256(source filename):scan:pixel. Repetition intentional.
- `SFR_decoded`: mm h-1 with explicit fills/packing decoded; valid zero and
  >10 outliers retained regardless of native valid_range.
- `SD_code`: native codes, including unresolved -17; explicit fills become NaN.
- `cross_track_center_spacing_km`, `along_track_center_spacing_km`:
  neighboring center spacings, NOT channel footprint sizes.

Use decoded convenience fields or disable automatic valid_range masking when
reading raw values. Native flags are not reinterpreted across products.

## ATMS_CONTEXT (Optional)

One subgroup per selected source, `source_NNNN`, using the same metadata source
index. Native Scanline/Field_of_view/Channel dimensions are retained.
Every original variable (including source scalar metadata) is copied for
scans from minimum selected scan minus margin through maximum selected scan
plus margin, inclusive, clipped to that source file. All across-track pixels
are retained. original_scan_index maps the context rows to the source.

The default margin is 50 scans but the available SFR granules have only 12;
clipping often retains the entire granule. Context does not invent missing
adjacent-file scans, change eligibility, or create extra collocation rows.
Multiple source granules have separate subgroups; their scan indices are
local to each source. Context can overlap between scenes intentionally.

## Metadata and Provenance

The metadata group stores full original ACM/AC-TC header values as JSON,
classification definitions/unresolved-code audit, AC-TC alignment details,
and the ordered ATMS source list with platform, product/global metadata,
original variable definitions, source IDs, size and mtime fingerprints.

Global attributes include schema/software hashes, library versions, creation
UTC, processing configuration and digest, scene definition, matching/ranking
methods, sign convention, scientific assumptions, optional-input limitations,
counts, manifest record, and completion flag. CF-style units and flag
attributes are used, but full CF compliance is not claimed.

Filenames include actual source platform(s), decoded scene start/end UTC,
EarthCARE frame ID, collision-resistant processing digest and schema version.
The manifest JSON records dateline-safe geographic bounds: west>east means
the minimal enclosing longitude arc crosses the dateline. It also stores
matched/unmatched/rejection counts, maximum distance/time separation,
15/30/60-minute subset counts, processing status and error.

## Subsequent Work

Native profiles, source IDs/indices, heights, uncertainty and flags permit
later quality/classification screening, fixed-height selection and footprint
averaging without rerunning the saved associations. These are not dataset
construction filters. Tighter time/distance nearest-neighbor selection itself
requires rerunning matching, since the selected nearest candidate can change.
Optional ERA5 columns/vertical environment profiles belong in an additional
environment group with documented interpolation/datum rules, not in MATCH.
# Integrated classification group

The pipeline writes `ANALYSIS_CLASSIFICATION` directly in each scene while
preserving all original source groups. The former extension CLI was removed.
Parent `schema_version` remains 001; `classification_extension_version=001`
identifies the independently versioned extension. Its software/configuration
digest, parent path, timestamp and completion marker are root attributes.

The group defines `profile` and `bin`, matching ACM-CAP exactly. Variables:
`detailed_group`, `overview_group`, four tri-state snow/clutter masks, and
`alignment_status(profile)`. Derived groups/masks also have medium/low-resolution
variants. `confidence_quality_status`, `confidence_quality_medium_resolution_status`
and `confidence_quality_low_resolution_status` separate classification confidence
from retrieval quality (names use `confidence_` plus the native quality name).
All raw fields remain in their original source groups with original attributes.

Detailed IDs 1-17 and overview IDs 1-10 are documented in
`README_AC_TC_GROUPINGS.md`. Both reserve 100 missing, 101 alignment failure,
102 unexpected/unverified code. Masks use -1 unavailable/unknown, 0 false,
1 true. Native unknown=-1 is not a valid false mask. Alignment_status codes are
0 verified, 1 failed, 2 unavailable; the CLI rejects failed scenes and records
the failure in its manifest rather than creating an interpolated join.

Each categorical field carries flag_values, flag_meanings, category_labels and
category_colors. The group records mapping_json, full source_field_audit_json
(definitions, dimensions, counts and unresolved codes), unavailable_fields_json
and alignment_audit_json. No classification/quality filter changes matches.
