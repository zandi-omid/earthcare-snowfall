# Workspace Cleanup: 2026-10-08

Removed superseded scene search, single-file plotting and legacy multi-figure
entry points, including their search-only tests. Removed generated results in
`collocation_outputs/` and `earthcare_reader_outputs/`. The reference PowerPoint
and screenshot were moved to `papers/reference_figures/` before removal.

Kept downloaded `earthcare_data/`, `box_data/`, `era5_data/`, papers and private
authentication files unchanged. Kept the downloaders, merge utility, optional
ERA5 adapter, reusable reader and tests. Some older modules remain required
imports: `collocate_earthcare_noaa.py`, `earthcare_acm_reader.py`,
`collocation_plot_style.py` and `inspect_ac_tc.py`.

Current entry points:

1. `earthcare_atms_pipeline.py`: discover/index and construct native-profile
   NetCDF coincidences; basic map and profile quicklooks.
2. `extend_earthcare_classification.py`: enriched copy with detailed/overview
   classes and independent confidence, preserving raw records and matches.
3. `plot_earthcare_atms_scene.py`: regenerate basic map/profile quicklooks.
4. `plot_earthcare_classification.py`: detailed, overview or snow-focused panels.

Verified current products are retained so rerunning the day skips finished
scenes. Superseded development products and associated plots are removed by
comparison with the current recorded software fingerprints. Manifests are
pruned to retained products. Interrupted `.part` outputs and Python caches are
removed; no active download partials were found.

Run the current workflow yourself; no replacement batch was submitted:

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
python -u earthcare_atms_pipeline.py --config earthcare_atms_config.json run \
  --input-dir earthcare_data/ACM_CAP_2B/2026/01/02 --workers 2 --quicklooks
python -u extend_earthcare_classification.py \
  --input-dir collocation_datasets \
  --output-dir collocation_datasets/classified --plot overview
```

Run the second command only after the first succeeds. The current comprehensive
workflow is two sequential stages, not the deleted legacy plotting wrapper.
