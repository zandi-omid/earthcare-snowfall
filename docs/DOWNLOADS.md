# EarthCARE downloads

The downloader uses the ESA MAAP STAC collection
`EarthCAREL2Validated_MAAP` and its actual `enclosure_h5` assets. It handles
pagination, bounded retries, token renewal, streaming `.part` files, expected
sizes, HDF5 verification, and a credential-free manifest. Failed downloads cause
a nonzero exit. Completed files are verified before skipping them.

Install the package, activate the environment, and run from the repository root.
Keep credentials local. Read the official [ESA access example](https://catalog.maap.eo.esa.int/doc/examples/ESAMAAP_ecdataaccess.html)
for account/token requirements.

- Put the personal refresh token in `token_YH.txt` and use `chmod 600 token_YH.txt`.
- Set `MAAP_CLIENT_SECRET` locally using a hidden prompt, or use a private JSON
  configuration. Do not paste credentials into chat, scripts, or Git.
- A private `.maap_auth.json` with a `client_secret` field is discovered
  automatically; protect it with `chmod 600`. `--auth-config` selects another file.

```bash
read -rsp 'MAAP client secret: ' MAAP_CLIENT_SECRET
export MAAP_CLIENT_SECRET
echo

# Public catalog discovery without downloading.
python -m earthcare_snowfall.earthcare_downloader \
  --products ACM_CAP_2B AC__TC__2B \
  --start 2026-02-18 --end 2026-02-18 --dry-run

# Verify one file per product first.
python -m earthcare_snowfall.earthcare_downloader \
  --products ACM_CAP_2B AC__TC__2B \
  --start 2026-02-18 --end 2026-02-18 --limit-per-product 1 --inspect

# Then download that UTC day.
python -m earthcare_snowfall.earthcare_downloader \
  --products ACM_CAP_2B AC__TC__2B \
  --start 2026-02-18 --end 2026-02-18
```

Date-only end dates are inclusive; timestamp end values are exclusive.
`--bbox WEST SOUTH EAST NORTH` restricts the area. Use `--help` for output,
manifest, token-file, and worker options. Dataset storage remains under
`earthcare_data/PRODUCT/YYYY/MM/DD/` by default.

ERA5 uses a separate local CDS account/configuration and the optional
`cdsapi` dependency. See [ERA5 instructions](README_ERA5.md). No credentials
or input datasets are distributed with this repository.
