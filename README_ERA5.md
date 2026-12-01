# ERA5 Downloads

Run `era5_downloader.py` in `gdal_py_2`. It uses the private local CDS
configuration; do not put credentials in commands or project files.

The dataset is `reanalysis-era5-single-levels`, hourly reanalysis. Each UTC
day has two requests: snowfall and surface meteorology. NetCDF and split
NetCDF ZIP responses are verified before `.part` files are renamed.
The manifest contains requests, statuses, sizes, and field units/shapes.
Reruns verify existing outputs before skipping them. Request-specific
filename hashes distinguish different areas and hourly selections.

By default, each completed day also gets one `era5_combined_YYYYMMDD_HASH.nc`
with all requested variables. Original group downloads are retained.
Combining requires identical grids and coordinates and copies data one
hour at a time. Units and accumulation conventions remain unchanged.
Use `--no-combine-daily` to disable this extra output, or `--merge-only`
to combine existing downloads without contacting CDS.

After all daily files are complete, combine the entire period into one file:

```bash
python -u era5_combine_period.py --start 2026-01-01 --end 2026-09-29 \
  --output era5_data/era5_20260101_20260929.nc
```

The combiner checks every day's variables, grids, metadata, and timestamps,
and copies one hour at a time. It retains the daily files and only renames
its `.part` output after verification. It contacts no remote service.
This output covers the supplied period; a complete calendar-year file
requires downloading and including the remaining days.

## Variables

- Snowfall, convective snowfall, large-scale snowfall.
- 2 m temperature and 2 m dewpoint temperature.
- Surface pressure and total column water vapour (precipitable water).
- 10 m eastward and northward wind components.

Wet-bulb temperature is not downloaded or derived by this script. The
temperature, dewpoint, and pressure fields support a later calculation.
No surface albedo or upper-air pressure-level fields are requested.

## Commands

Inspect a global one-day request without contacting CDS:

```bash
python era5_downloader.py --start 2026-01-02 --end 2026-01-02 --dry-run
```

Download the same day:

```bash
python -u era5_downloader.py --start 2026-01-02 --end 2026-01-02
```

Optional regional subset uses CDS order: **north, west, south, east**:

```bash
python era5_downloader.py --start 2026-01-02 --end 2026-01-02 \
  --area -50 0 -70 30 --dry-run
```

All 24 hours are selected by default. `--hours 12 13` restricts the hours;
`--limit-days 1` restricts a longer date range to its first day. End dates
are inclusive. Output defaults to `era5_data/YYYY/MM/DD/`.

Use `--workers 2` to process two days concurrently. Each worker has its own
CDS client and isolated NetCDF process; the shared manifest uses file locking.
The supported range is 1 to 4 workers. CDS queueing and request limits may
limit the benefit of additional workers. Do not start duplicate downloader
instances over the same dates and output directory.

Background download for the EarthCARE period:

```bash
nohup python -u era5_downloader.py --start 2026-01-01 --end 2026-09-29 \
  --workers 2 > era5_2026.log 2>&1 < /dev/null &
echo $! > era5_2026.pid
disown
```

## Scientific Interpretation

Retain all three snowfall fields and compare `sf` with `csf + lsf` after
checking matching grids, units, and accumulation intervals in the output.
They represent liquid-water-equivalent snowfall accumulation, not snow depth.
For an accumulation in metres covering one hour, multiply by 1000 to obtain
the hourly mean rate in mm/hr. More generally, divide the converted
accumulation by its interval in hours. Verify interval metadata before use;
these quantities do not use the ACM-CAP mass-flux conversion.

## Scene Collocation

Sample the three snowfall variables along an existing scene without rerunning
EarthCARE/NOAA matching or the other figures:

```bash
python collocate_era5_snowfall.py \
  --profiles collocation_outputs/09078B/09078B_earthcare_profiles.csv \
  --surface-fovs collocation_outputs/09078B/09078B_surface_fov_means.csv \
  --era5-dir era5_data --output-dir collocation_outputs/09078B \
  --no-title --font-size 16
```

This CSV-based command is retained for compatibility with exported profile/FOV
tables. Its old scene-plot wrapper and generated example tables were removed
during cleanup. The current NetCDF workflow now attaches ERA5 directly; see
the saved-scene section below. The old CSV command is not the preferred entry
point for saved NetCDF scenes.

The reader uses the nearest great-circle ERA5 grid center (without spatial
interpolation) and the hourly accumulation interval containing each EarthCARE
observation, `(start, end]`. Exact-hour observations use the hour ending at
that instant. Hours near midnight may require the following daily file.
Hourly snowfall is converted from metres water equivalent to mm/hr by
multiplying by 1000; these are hourly means, not instantaneous rates.
No adjacent-time differencing or ERA5-Land accumulation rule is applied.
The configured NOAA collocation criterion is not applied to ERA5
interval endpoints; interval midpoint and endpoint offsets are saved instead.

Per-profile CSVs retain accumulation depths, rates, interval times, grid
centers/indices, WGS84 center distances, and per-variable source versions.
Missing/fill values and negative accumulations are not treated as zero.
Raw negative accumulations remain in CSV and are excluded from derived rates.
The summary compares total snowfall with the sum of the two components.
Per-FOV ERA5 means use all geometrically matched EarthCARE profiles,
independently of the CPR quality mask, with valid coverage recorded.
The additional figure shows all three ERA5 rates and, when `--surface-fovs`
is supplied, the existing CPR and NOAA comparison. It uses increasing
latitude, hides values below 0.01 mm/hr on its log axis by default, and
preserves zeros and smaller rates in CSV. Existing CPR height-datum caveats
remain separate from ERA5 sampling; ERA5 does not establish the CPR height datum.

## Current Saved-Scene Workflow

Attach the three snowfall fields to existing scenes without rematching NOAA:

```bash
python -u attach_era5_to_scene.py --frames 09076D 09078B 09080F --plot
```

Default inputs: `collocation_datasets/` and `era5_data/`. Outputs are new scene
copies in `collocation_datasets/era5/`, plus per-profile `.era5_profiles.csv`
and `.validation.json` companions. `--scene path.nc` selects an exact source;
`--input-dir`, `--output-dir`, and `--era5-dir` are configurable. No download
or month-wide batch is started by this command. Each output is written as
`.nc.part`, validated, then renamed. Errors return a nonzero exit status.
The parent is SHA256-checked; every original variable, group and attribute is
compared unchanged. Reruns reuse a verified attachment keyed by parent hash,
ERA5 input fingerprints and software hash. Original scenes remain untouched.

The new `ERA5` group retains every CPR profile in its native order, including
unmatched profiles. Sampling uses the actual EarthCARE time/geolocation.
Invalid coordinates/time produce missing ERA5 values and a sampling-status
flag. A missing/ambiguous source day, absent hour, or unverifiable metadata
fails scene construction instead of publishing a nominally complete output.

Fields include `sf`, `csf`, `lsf` accumulation depths (`*_accumulation_m`),
hourly-mean rates (`*_mm_hr`), negative flags and per-field `expver`, component
sum/difference, file/grid/time indices, selected grid coordinates, WGS84
distance, interval start/end/duration and signed/absolute midpoint/endpoint
offsets. NetCDF interval times and CSV time columns use Unix seconds UTC;
time differences use seconds, with ERA5 time minus CPR time as the sign.
Native depths are metres water equivalent; rates are mm h-1. Accumulations
are one-hour HRES CDS fields, not ERA5-Land running totals. Exact-hour samples
belong to the ending interval. Midnight may require the following daily file.
Metadata/ECMWF documentation establish the accumulation convention; source
files do not expose complete forecast-step bounds in every case, so that
product-specific assumption is explicitly recorded. No differencing, temporal
interpolation, 60-minute eligibility cutoff, or FOV averaging is applied.

Future `earthcare_atms_pipeline.py ... run` outputs include this same group
atomically when `era5_dir` is set. The current JSON configuration sets it to
`era5_data`; the library default remains `null` for explicit optional use.
ERA5 file fingerprints contribute to the output processing digest. No old
output is silently reinterpreted as an ERA5-enriched product.

`plot_saved_earthcare_scene.py --frame 09078B --sfr-only` selects the latest
completed scene and automatically adds a black dashed **ERA5 total (hourly
mean)** curve and a corresponding status-strip row when `ERA5` is present.
Only NOAA-matched profiles enter the comparison plot; all sampled native
values remain in NetCDF/CSV. The other curves and scientific screening are
unchanged. `csf` and `lsf` remain separate diagnostics; they are not forced to
sum to `sf`. Zeros remain zeros, missing remains missing, and only the display
omits rates below 0.01 mm/hr.

Validation of the three January 2 scenes is summarized in
`collocation_datasets/era5/VALIDATION.md`.

Timing reference: https://confluence.ecmwf.int/pages/viewpage.action?pageId=85415489

## CDS Access

If access fails, check the private `~/.cdsapirc` locally using the current
CDS account instructions and accept the dataset's terms on its web page.
The downloader reports exception types without printing server responses
or signed download URLs.

Sources:

- https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels
- https://cds.climate.copernicus.eu/how-to-api
- https://confluence.ecmwf.int/spaces/CKB/pages/76414402/ERA5+data+documentation
