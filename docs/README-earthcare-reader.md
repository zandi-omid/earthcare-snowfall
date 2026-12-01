# EarthCARE ACM-CAP reader

Run the reader in the existing `gdal_py_2` Conda environment. It uses xarray's
`netcdf4` backend, reads only finalized `.h5` files, and never writes into the
source data directory.

```bash
conda activate gdal_py_2
cd /scratch/omidzandi/NOAA_CPT
```

Inspect one file:

```bash
python -m earthcare_snowfall.earthcare_acm_reader --limit 1 inspect
```

Summarize a snapshot of every currently completed file:

```bash
python -m earthcare_snowfall.earthcare_acm_reader summarize
```

Create the ground-track, snowfall, and X-MET temperature plots:

```bash
python -m earthcare_snowfall.earthcare_acm_reader --limit 1 plot
```

Run all three operations:

```bash
python -m earthcare_snowfall.earthcare_acm_reader run
```

The snowfall curtain hides values below `1e-4 mm h-1` only for display so a
logarithmic color scale can be used. Stored zeros remain valid zeros in the
xarray dataset. Use `--display-threshold VALUE` to change the plot threshold
and `--quality-good-only` to apply `quality_status == 0` to the plots. The
unfiltered variables remain available from `open_acm_cap()`.

No near-surface snowfall or height-above-ground field is derived. The file
attributes inspected do not establish the height/elevation datum or the
applicable geoid-offset sign convention for these ACM-CAP files. Native
coordinates are preserved. The height-above-ground helper now requires
explicit verified shared-datum metadata and a documentation reference.
Do not transfer a convention from a different EarthCARE product automatically.

For the profile-preserving EarthCARE/ATMS dataset pipeline, see
`README_EARTHCARE_ATMS.md`. Earlier footprint-mean plots are downstream
analysis tools, not the primary collocation dataset.
