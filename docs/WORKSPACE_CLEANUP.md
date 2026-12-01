# Code organization and migration

## Current layout

All reusable code lives in the installed `earthcare_snowfall` package under
`src/`. Tests, nonsecret JSON configurations, and methods guides live in
`tests/`, `configs/`, and `docs/`. Source modules retain their descriptive names
to keep provenance and the scientific implementation recognizable.

| Area | Modules |
|---|---|
| Acquisition | `earthcare_downloader`, `era5_downloader` |
| Native inspection | `earthcare_acm_reader`, `inspect_ac_tc` |
| Matching and batch construction | `earthcare_atms_pipeline`, `run_earthcare_month` |
| Classification | `earthcare_classification`, `earthcare_classification_io` |
| Vertical selection | `earthcare_fixed_height`, `earthcare_vertical_means`, `extract_earthcare_fixed_height` |
| ERA5 sampling and older-scene enrichment | `earthcare_era5`, `attach_era5_to_scene` |
| Scene review | `plot_saved_earthcare_scene`, `preview_atms_fov_average` |
| Plot components | `plot_earthcare_atms_scene`, `plot_earthcare_classification`, `plot_temperature_curtain`, `collocation_plot_style` |
| Profile table and metrics engine | `analyze_collocated_sfr` |
| FOV evaluation | `evaluate_atms_fov`, `evaluate_fov_both_snow`, `evaluate_fov_surface` |
| Height comparison | `analyze_height_sensitivity`, `report_height_sensitivity` |
| Reports and coverage | `report_sfr_metrics`, `plot_atms_collocation_coverage`, `plot_gridded_atms_coverage` |
| Scene paths and versioning | `scene_naming` |

`collocate_earthcare_noaa` and `collocate_era5_snowfall` remain required shared
dependencies. Their older CSV-oriented entry points are not the primary workflow.
Removing them solely because their filenames look old would break current code.

## Removed tools

- `era5_combine_period.py`: unused annual merging; the current workflow reads
  daily files. Daily request-group combination remains in the downloader.
- `rename_scene_outputs.py`: completed one-time migration of historical names.
  Version naming and optional historical alias resolution remain available.
- `extend_earthcare_classification.py`: superseded standalone enrichment.
  Integrated construction already writes the groups. Its shared verification
  function is retained in `earthcare_classification_io` and tested.

Earlier versions remain recoverable from Git history. No original data,
collocation NetCDFs, statistical outputs, logs, or figures were deleted by this
repository cleanup.

## Command migration

Install once in the existing Rain environment:

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -m pip install --no-deps --no-build-isolation -e .
```

Then replace:

```text
python SCRIPT.py ...                    -> python -m earthcare_snowfall.SCRIPT ...
--config earthcare_atms_config.json      -> --config configs/earthcare_atms_config.json
--config earthcare_atms_temperature_config.json
                                        -> --config configs/earthcare_atms_temperature_config.json
```

Commands remain rooted at the project directory, keeping existing relative data
paths unchanged. Python imports use `earthcare_snowfall.MODULE`. The local
`scene_filename_aliases.json`, if present in the working directory, remains an
optional compatibility map and is not distributed through Git.

Changing source imports and the classification-verifier module changes software
fingerprints used in future processing. Existing saved NetCDFs remain readable;
rerunning construction can create a new explicit version instead of claiming
that an older fingerprint is current. Installing the package alone never
rewrites a dataset.

See the [README](../README.md) for collocation and plotting, and the
[evaluation runbook](RUNBOOK.md) for aggregation and statistics.
