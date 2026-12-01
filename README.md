# EarthCARE MAAP downloader

Current collocation and plotting commands:
[README_CURRENT_WORKFLOW.md](README_CURRENT_WORKFLOW.md).

For the primary profile-preserving EarthCARE/ATMS collocation dataset,
configuration, run commands and scientific assumptions, see
[README_EARTHCARE_ATMS.md](README_EARTHCARE_ATMS.md) and
[EARTHCARE_ATMS_SCHEMA.md](EARTHCARE_ATMS_SCHEMA.md).
For documented AC-TC groupings and independent quality panels, see
[README_AC_TC_GROUPINGS.md](README_AC_TC_GROUPINGS.md). Superseded scene
plotting/search scripts were removed during workspace cleanup.

`earthcare_downloader.py` discovers and downloads EarthCARE HDF5 assets from ESA
MAAP. Discovery is public. Downloads require a personal offline token and the MAAP
client secret; neither is written to logs or the manifest.

The server already provides Python 3.12, `requests`, and `h5py`. To use an isolated
environment instead:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r requirements.txt
```

Put the personal offline token in `token_YH.txt` and protect it:

```bash
chmod 600 token_YH.txt
export MAAP_CLIENT_SECRET='value-from-your-private-MAAP-configuration'
```

Do not put either credential on a command line. A private JSON config can be used
instead of an environment variable:

```json
{"client_secret": "value-from-your-private-MAAP-configuration"}
```

Protect it with `chmod 600 .maap_auth.json`; that filename is discovered
automatically. Use `--auth-config /private/path/auth.json` for another location.

Discover the requested UTC day without downloading:

```bash
python3 earthcare_downloader.py --start 2026-02-18 --end 2026-02-18 --dry-run
```

Download and inspect one file per product:

```bash
python3 earthcare_downloader.py --start 2026-02-18 --end 2026-02-18 --limit-per-product 1 --inspect
```

After that succeeds, download and inspect the full day:

```bash
python3 earthcare_downloader.py --start 2026-02-18 --end 2026-02-18 --inspect
```

Dates include the complete UTC day. Timestamp values use an exclusive `--end`, so
an interval can also be expressed as `--start 2026-02-18T00:00:00Z --end
2026-02-19T00:00:00Z`. Add a geographic restriction with `--bbox WEST SOUTH EAST
NORTH`. The default output root is `earthcare_data`.
