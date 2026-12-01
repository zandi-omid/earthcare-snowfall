# AC-TC Classification Extension

The current `earthcare_atms_pipeline.py` now writes this analysis group directly
in its scene product. The extension CLI below is only for older products.
See [current workflow](README_CURRENT_WORKFLOW.md) for construction and plotting.

The extension processes completed coincidence NetCDF files. It does not change
the running day job, native source data, existing matches or profile population.
Use it after the day job finishes to avoid discovering an incomplete set of scenes.
Completed `.nc` files only are accepted; `.part` files are ignored by discovery.
Each enriched copy is written to `.nc.part`, verified and atomically renamed.
Different mappings/software produce distinct filenames. Original products remain.

## Run

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT

# Extend all completed scene products, sequentially, with overview quicklooks.
nohup python -u extend_earthcare_classification.py \
  --input-dir collocation_datasets \
  --output-dir collocation_datasets/classified --plot overview \
  > earthcare_classes.log 2>&1 < /dev/null &

# Any enriched output can be plotted in three modes.
python plot_earthcare_classification.py PATH_TO_ENRICHED.nc --mode detailed
python plot_earthcare_classification.py PATH_TO_ENRICHED.nc --mode overview
python plot_earthcare_classification.py PATH_TO_ENRICHED.nc --mode snow-focused

python -m unittest test_earthcare_classification test_earthcare_atms_pipeline
```

Native sources under `--source-root earthcare_data` are required to recheck
orbit/frame, exact profile times, geolocation and heights. All stored raw AC-TC
science values are compared with aligned native inputs before derivation.
Misalignment fails the extension explicitly and is recorded in
`classified/classification_manifest.json`; no categorical interpolation occurs.
Such rejected scenes are not silently assigned native unknown or clear.

## Analysis Mapping

These groupings are user analysis choices, not ESA acceptance rules. They apply
only to `synergetic_target_classification` and its medium/low-resolution variants.
CPR-only and ATLID-only variables remain untouched with their own code systems.

| Detailed ID / label | Native codes | Overview ID / label |
|---|---|---|
| 1 Snow, no liquid | 14 | 1 Snow |
| 2 Snow, possible liquid | 13 | 1 Snow |
| 3 Snow and supercooled liquid | 17 | 1 Snow |
| 4 Rimed snow, possible liquid | 15 | 2 Rimed snow |
| 5 Rimed snow and supercooled liquid | 16 | 2 Rimed snow |
| 6 Melting snow | 12 | 3 Melting snow |
| 7 Rain / heavy mixed-phase | 5,6,10,11 | 4 Other precipitation |
| 8 Liquid cloud / drizzle / possible liquid | 7,8,9,18 | 5 Other cloud |
| 9 Ice / stratospheric cloud | 19-24 | 5 Other cloud |
| 10 Clear | 1 | 6 Clear |
| 11 Possible rain in clutter | 2 | 7 Clutter/uncertain |
| 12 Possible snow in clutter | 3 | 7 Clutter/uncertain |
| 13 Possible cloud in clutter | 4 | 7 Clutter/uncertain |
| 14 Unknown | -1 | 8 Unknown |
| 15 Ground | 0 | 9 Ground |
| 16 Insects | 25 | 10 Other targets |
| 17 Aerosols | 26-34 | 10 Other targets |

Both representations reserve 100 missing input, 101 failed alignment and 102
unexpected/unverified code. Definitions must agree with the local PDD before a
native code is assigned its documented group. Native unknown remains distinct.
The API can represent failed alignment explicitly; the CLI rejects entire scenes
whose source alignment cannot be verified rather than creating partially joined
products. Completed products have alignment_status=0 for all profiles.

Use `--mapping mapping.json` to customize detailed labels, colors or code groups.
Start from `earthcare_classification.default_mapping()`; the JSON has a `groups`
list of objects with `id`, `label`, `codes`, `overview`, `color`. Each documented
native code must occur exactly once. Overview IDs remain fixed as above.
The full mapping and stable colors are embedded in each NetCDF file.

Masks are signed byte categorical fields: -1 unavailable/unknown, 0 false, 1 true.
`snow_mask`: 13-17; `melting_snow_mask`: 12;
`snow_including_melting_mask`: 12-17; `possible_snow_clutter_mask`: 3.
Native unknown, missing, unverified and failed alignment are never valid false.
Code 3 is not confirmed snow; code 6 is not automatically snow. These masks do
not establish snowfall at ground. No mask is applied to the stored population.

## Independent Quality Information

`AC__TC__2B/quality_status` is profile x bin classification confidence;
`ACM_CAP_2B/quality_status` is profile-level retrieval status. Full native
definitions, long_definitions, fill attributes, resolution comments and all
detection/assimilation/convergence/synergy fields remain in their source groups.

Derived confidence categories: 0 high (native 0-3), 1 moderate (4-9), 2 low
(10-15), 3 no data (16), plus special IDs 100-102. Code 8 describes CPR
hydrometeors while ATLID is extinguished; code 14 both extinguished/obscured.
Extinction alone does not invalidate radar retrievals. These are categories,
not a continuous score and not a blanket both-instruments filter.

`evaluation_mask(quality, valid_values, subset, definitions)` is an optional
reusable helper. Pass decoded finite values and parsed ACM-CAP definitions.
Strict: 0; expanded sensitivity: 0-7; failed retrieval diagnostic: 8-9.
The failed subset is for reporting, not quantitative reference evaluation.
Expanded results must be reported by original quality category; raw flags remain.
Zero is valid; fill/NaN is excluded. Ice-flux ln-space uncertainty is unchanged.

## References and Caveats

Read: `papers/AC-TC_PDD_v11.6.pdf`, Sections 6.2.2.4-6.2.2.7, pages 12-15,
and CDL on pages 17-21. Its synergetic and quality tables agree with the inspected
files. Its radar-LIDAR status table on page 14 gives codes 0-5, but its earlier
variable listing/CDL and actual files use -4 to 6 (subsurface/clear/target by
instrument). We preserve the actual file definition, not reinterpret it as the
conflicting 0-5 scheme. Medium/low resolution comments specify 11/101 JSG pixels.

ATLID code 103 occurs in the representative 09078B file but is absent from both
its definition and this PDD listing. It is recorded unresolved, not guessed.
The PDD warns insect detections do not yet update synergetic classification.

The requested ACM-CAP PDD and disclaimer PDFs were not found locally. Both
inspected AC-TC and ACM-CAP report processor 11.50, baseline BC, different from
the supplied version 11.60 PDD; actual quality,
convergence and synergy definitions were inspected. No claims from the missing
disclaimer are made. Native elevation/geoid datum remains unresolved.

Plots show physical categories, AC-TC confidence and ACM-CAP quality separately.
All categories/colors are stable across scenes. Snow-focused mode de-emphasizes
other precipitation/cloud/targets but retains their separate categorical labels,
unknown, missing, clutter and ground. No scene is snow/quality filtered.

Validation: 33 tests passed. Both 09078B and 09080F were enriched and plotted in
all three modes. Their 267 main source/matching variables and attributes were
compared unchanged; all native AC-TC values were checked against re-aligned
inputs. Reruns skip verified products. Results and unresolved issues are in
`collocation_datasets/classified/validation_report.json`.
Directory discovery processes every completed parent product, including older
software/configuration variants if present. Supply explicit filenames to select
one version per scene; no versions are silently discarded.
