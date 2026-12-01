#!/usr/bin/env python3
"""Discover, download, verify, and inspect EarthCARE HDF5 products."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import shutil
import sys
import threading
import time
from dataclasses import dataclass
from datetime import date, datetime, time as dt_time, timedelta, timezone
from pathlib import Path
from typing import Any
from urllib.parse import unquote, urlparse

import h5py
import requests


DEFAULT_CATALOG = "https://catalog.maap.eo.esa.int/catalogue/"
DEFAULT_TOKEN_URL = (
    "https://iam.maap.eo.esa.int/realms/esa-maap/protocol/openid-connect/token"
)
DEFAULT_COLLECTION = "EarthCAREL2Validated_MAAP"
DEFAULT_PRODUCTS = ("ACM_CAP_2B", "AC__TC__2B")
DEFAULT_ASSET_KEY = "enclosure_h5"
CHUNK_SIZE = 8 * 1024 * 1024
_MANIFEST_LOCK = threading.Lock()


class EarthcareError(RuntimeError):
    """A user-facing downloader error."""


@dataclass(frozen=True)
class Granule:
    item_id: str
    product: str
    item_datetime: datetime
    filename: str
    href: str
    expected_size: int | None
    asset_keys: tuple[str, ...]


def utc_datetime(value: str, *, end: bool = False) -> datetime:
    """Parse a date or ISO timestamp and normalize it to UTC."""
    try:
        if len(value) == 10:
            parsed = datetime.combine(date.fromisoformat(value), dt_time.min, timezone.utc)
            return parsed + timedelta(days=1) if end else parsed
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"invalid ISO date/time: {value}") from exc
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=timezone.utc)
    return parsed.astimezone(timezone.utc)


def iso_z(value: datetime) -> str:
    return value.astimezone(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def parse_bbox(values: list[float] | None) -> list[float] | None:
    if values is None:
        return None
    west, south, east, north = values
    if not (-180 <= west < east <= 180 and -90 <= south < north <= 90):
        raise EarthcareError("bbox must satisfy -180 <= west < east <= 180 and -90 <= south < north <= 90")
    return values


def human_size(size: int | None) -> str:
    if size is None:
        return "unknown"
    value = float(size)
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if value < 1024 or unit == "TiB":
            return f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} TiB"


def safe_filename(href: str, item_id: str) -> str:
    name = Path(unquote(urlparse(href).path)).name
    if not name:
        name = f"{item_id}.h5"
    if Path(name).name != name or name in {".", ".."}:
        raise EarthcareError(f"unsafe filename for item {item_id}")
    return name


def asset_size(asset: dict[str, Any]) -> int | None:
    for key in ("file:size", "size", "content_length", "content-length"):
        value = asset.get(key)
        if isinstance(value, int) and value >= 0:
            return value
        if isinstance(value, str) and value.isdigit():
            return int(value)
    return None


def item_datetime(feature: dict[str, Any]) -> datetime:
    properties = feature.get("properties") or {}
    raw = properties.get("datetime") or properties.get("start_datetime")
    if not raw:
        raise EarthcareError(f"item {feature.get('id', '<unknown>')} has no datetime")
    return utc_datetime(str(raw))


def page_features(payload: dict[str, Any]) -> list[dict[str, Any]]:
    features = payload.get("features")
    if not isinstance(features, list):
        raise EarthcareError("STAC response did not contain a features list")
    return features


def next_link(payload: dict[str, Any]) -> dict[str, Any] | None:
    for link in payload.get("links", []):
        if link.get("rel") == "next" and link.get("href"):
            return link
    return None


class CatalogClient:
    def __init__(self, base_url: str, timeout: tuple[float, float], retries: int):
        self.search_url = base_url.rstrip("/") + "/search"
        self.timeout = timeout
        self.session = requests.Session()
        adapter = requests.adapters.HTTPAdapter(max_retries=0)
        self.session.mount("https://", adapter)
        self.retries = retries

    def _request_json(
        self,
        url: str,
        *,
        method: str = "GET",
        params: dict[str, Any] | list[tuple[str, str]] | None = None,
        body: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        last_error: Exception | None = None
        for attempt in range(self.retries + 1):
            try:
                response = self.session.request(
                    method, url, params=params, json=body, timeout=self.timeout
                )
                if response.status_code in {429, 500, 502, 503, 504}:
                    raise requests.HTTPError(
                        f"temporary STAC HTTP {response.status_code}", response=response
                    )
                response.raise_for_status()
                return response.json()
            except (requests.RequestException, ValueError) as exc:
                last_error = exc
                if attempt == self.retries:
                    break
                time.sleep(min(2**attempt, 16))
        raise EarthcareError(f"STAC request failed after {self.retries + 1} attempts: {last_error}")

    def search(
        self,
        *,
        collection: str,
        product: str,
        start: datetime,
        end: datetime,
        bbox: list[float] | None,
        page_size: int,
    ) -> tuple[list[Granule], int | None]:
        params: list[tuple[str, str]] = [
            ("collections", collection),
            ("datetime", f"{iso_z(start)}/{iso_z(end - timedelta(microseconds=1))}"),
            ("filter", f"productType = '{product.replace(chr(39), chr(39) * 2)}'"),
            ("limit", str(page_size)),
        ]
        if bbox:
            params.append(("bbox", ",".join(str(value) for value in bbox)))

        payload = self._request_json(self.search_url, params=params)
        matched = payload.get("numberMatched")
        granules: list[Granule] = []
        seen_pages: set[str] = set()

        while True:
            for feature in page_features(payload):
                item_id = str(feature.get("id") or "")
                properties = feature.get("properties") or {}
                actual_product = properties.get("product:type") or properties.get("productType")
                if actual_product != product:
                    raise EarthcareError(
                        f"catalog returned product {actual_product!r} while requesting {product!r}"
                    )
                assets = feature.get("assets") or {}
                asset = assets.get(DEFAULT_ASSET_KEY)
                if not isinstance(asset, dict) or not asset.get("href"):
                    available = ", ".join(sorted(assets)) or "none"
                    raise EarthcareError(
                        f"item {item_id} lacks {DEFAULT_ASSET_KEY}; available assets: {available}"
                    )
                href = str(asset["href"])
                granules.append(
                    Granule(
                        item_id=item_id,
                        product=product,
                        item_datetime=item_datetime(feature),
                        filename=safe_filename(href, item_id),
                        href=href,
                        expected_size=asset_size(asset),
                        asset_keys=tuple(sorted(assets)),
                    )
                )

            link = next_link(payload)
            if not link:
                break
            href = str(link["href"])
            if href in seen_pages:
                raise EarthcareError("STAC pagination loop detected")
            seen_pages.add(href)
            method = str(link.get("method", "GET")).upper()
            payload = self._request_json(
                href,
                method=method,
                body=link.get("body") if method == "POST" else None,
            )

        unique = {granule.item_id: granule for granule in granules}
        return sorted(unique.values(), key=lambda item: (item.item_datetime, item.item_id)), (
            int(matched) if isinstance(matched, int) else None
        )


def parse_dotenv(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        values[key.strip()] = value.strip().strip("'\"")
    return values


def read_client_secret(explicit_config: Path | None, env_name: str) -> str:
    for name in (env_name, "ESA_MAAP_CLIENT_SECRET"):
        if os.environ.get(name):
            return os.environ[name].strip()

    candidates = [
        explicit_config,
        Path(".maap_auth.json"),
        Path.home() / ".config" / "esa-maap" / "auth.json",
        Path.home() / ".maap" / "auth.json",
    ]
    for path in candidates:
        if path is None or not path.is_file():
            continue
        if path.suffix.lower() == ".json":
            data = json.loads(path.read_text(encoding="utf-8"))
        else:
            data = parse_dotenv(path)
        for key in (env_name, "ESA_MAAP_CLIENT_SECRET", "client_secret"):
            value = data.get(key)
            if isinstance(value, str) and value.strip():
                return value.strip()
    raise EarthcareError(
        f"client secret is missing; set {env_name} or use --auth-config with a private JSON file"
    )


class TokenManager:
    def __init__(
        self,
        *,
        token_url: str,
        client_id: str,
        client_secret: str,
        refresh_token: str,
        scope: str,
        timeout: tuple[float, float],
        retries: int,
    ):
        self.token_url = token_url
        self.client_id = client_id
        self.client_secret = client_secret
        self.refresh_token = refresh_token
        self.scope = scope
        self.timeout = timeout
        self.retries = retries
        self._access_token: str | None = None
        self._expires_at = 0.0
        self._lock = threading.Lock()

    def access_token(self, *, force: bool = False) -> str:
        with self._lock:
            if not force and self._access_token and time.monotonic() < self._expires_at - 60:
                return self._access_token
            data = {
                "client_id": self.client_id,
                "client_secret": self.client_secret,
                "grant_type": "refresh_token",
                "refresh_token": self.refresh_token,
                "scope": self.scope,
            }
            last_error: Exception | None = None
            for attempt in range(self.retries + 1):
                try:
                    response = requests.post(self.token_url, data=data, timeout=self.timeout)
                    if response.status_code in {429, 500, 502, 503, 504}:
                        raise requests.HTTPError(
                            f"temporary token HTTP {response.status_code}", response=response
                        )
                    if not response.ok:
                        raise EarthcareError(f"token endpoint returned HTTP {response.status_code}")
                    payload = response.json()
                    access_token = payload.get("access_token")
                    if not isinstance(access_token, str) or not access_token:
                        raise EarthcareError("token response did not contain an access token")
                    self._access_token = access_token
                    expires_in = payload.get("expires_in", 300)
                    self._expires_at = time.monotonic() + max(int(expires_in), 60)
                    return access_token
                except EarthcareError:
                    raise
                except (requests.RequestException, ValueError, TypeError) as exc:
                    last_error = exc
                    if attempt == self.retries:
                        break
                    time.sleep(min(2**attempt, 16))
            raise EarthcareError(
                f"authentication failed after {self.retries + 1} attempts "
                f"({type(last_error).__name__})"
            )

    def invalidate(self, rejected_token: str) -> None:
        """Discard a rejected token without invalidating a newer token."""
        with self._lock:
            if self._access_token == rejected_token:
                self._access_token = None
                self._expires_at = 0.0


def load_token_manager(args: argparse.Namespace) -> TokenManager:
    token_path = args.refresh_token_file
    if not token_path.is_file():
        raise EarthcareError(f"refresh-token file not found: {token_path}")
    refresh_token = token_path.read_text(encoding="utf-8").strip()
    if not refresh_token:
        raise EarthcareError(f"refresh-token file is empty: {token_path}")
    client_secret = read_client_secret(args.auth_config, args.client_secret_env)
    return TokenManager(
        token_url=args.token_url,
        client_id=args.client_id,
        client_secret=client_secret,
        refresh_token=refresh_token,
        scope=args.scope,
        timeout=(args.connect_timeout, args.read_timeout),
        retries=args.retries,
    )


def verify_hdf5(path: Path, expected_size: int | None) -> tuple[bool, str | None]:
    try:
        actual_size = path.stat().st_size
        if expected_size is not None and actual_size != expected_size:
            return False, f"size mismatch: expected {expected_size}, found {actual_size}"
        with h5py.File(path, "r") as handle:
            _ = tuple(handle.keys())
        return True, None
    except (OSError, ValueError) as exc:
        return False, f"HDF5 verification failed: {exc}"


def manifest_record(
    manifest: Path,
    granule: Granule,
    destination: Path,
    status: str,
    size: int | None,
    error: str | None = None,
) -> None:
    manifest.parent.mkdir(parents=True, exist_ok=True)
    record = {
        "timestamp_utc": iso_z(datetime.now(timezone.utc)),
        "item_id": granule.item_id,
        "product": granule.product,
        "filename": destination.name,
        "file_size": size,
        "expected_size": granule.expected_size,
        "status": status,
        "error": error,
    }
    with _MANIFEST_LOCK:
        with manifest.open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(record, sort_keys=True) + "\n")


def output_path(root: Path, granule: Granule, partition_day: date | None = None) -> Path:
    stamp = (
        datetime.combine(partition_day, dt_time.min, timezone.utc)
        if partition_day is not None
        else granule.item_datetime
    )
    return root / granule.product / f"{stamp:%Y}" / f"{stamp:%m}" / f"{stamp:%d}" / granule.filename


def download_one(
    granule: Granule,
    destination: Path,
    token_manager: TokenManager,
    manifest: Path,
    timeout: tuple[float, float],
    retries: int,
    fsync: bool = True,
) -> tuple[str, int]:
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_name(destination.name + ".part")

    if destination.is_file():
        valid, error = verify_hdf5(destination, granule.expected_size)
        if valid:
            size = destination.stat().st_size
            manifest_record(manifest, granule, destination, "skipped_verified", size)
            return "skipped_verified", size
        print(f"Existing file failed verification and will be replaced: {destination} ({error})")

    last_error: Exception | None = None
    for attempt in range(retries + 1):
        try:
            token = token_manager.access_token()
            with requests.get(
                granule.href,
                headers={"Authorization": f"Bearer {token}"},
                stream=True,
                timeout=timeout,
            ) as response:
                if response.status_code in {401, 403}:
                    token_manager.invalidate(token)
                    raise requests.HTTPError(
                        f"authorization HTTP {response.status_code}", response=response
                    )
                if response.status_code in {429, 500, 502, 503, 504}:
                    raise requests.HTTPError(
                        f"temporary download HTTP {response.status_code}", response=response
                    )
                response.raise_for_status()
                response_size = response.headers.get("content-length")
                expected_size = granule.expected_size
                if expected_size is None and response_size and response_size.isdigit():
                    expected_size = int(response_size)
                with partial.open("wb") as stream:
                    for chunk in response.iter_content(chunk_size=CHUNK_SIZE):
                        if chunk:
                            stream.write(chunk)
                    stream.flush()
                    if fsync:
                        os.fsync(stream.fileno())
            valid, error = verify_hdf5(partial, expected_size)
            if not valid:
                raise EarthcareError(error or "verification failed")
            partial.replace(destination)
            size = destination.stat().st_size
            manifest_record(manifest, granule, destination, "downloaded_verified", size)
            return "downloaded_verified", size
        except (requests.RequestException, EarthcareError, OSError) as exc:
            last_error = exc
            if attempt < retries:
                time.sleep(min(2**attempt, 16))

    if isinstance(last_error, requests.HTTPError) and last_error.response is not None:
        error_text = f"HTTPError: HTTP {last_error.response.status_code}"
    elif isinstance(last_error, requests.RequestException):
        error_text = type(last_error).__name__
    else:
        error_text = f"{type(last_error).__name__}: {last_error}"
    size = partial.stat().st_size if partial.exists() else None
    manifest_record(manifest, granule, destination, "failed", size, error_text)
    print(f"  FAILED: {granule.filename}: {error_text}", file=sys.stderr)
    return "failed", size or 0


def inspect_hdf5(path: Path, max_datasets: int) -> None:
    print(f"\nHDF5 inspection: {path}")
    groups: list[str] = []
    datasets: list[tuple[str, tuple[int, ...], str]] = []
    candidate_fields: list[str] = []
    needles = ("time", "latitude", "longitude", "geolocation", "along_track")
    with h5py.File(path, "r") as handle:
        def visitor(name: str, obj: h5py.Group | h5py.Dataset) -> None:
            if isinstance(obj, h5py.Group):
                groups.append(name or "/")
            elif isinstance(obj, h5py.Dataset):
                datasets.append((name, obj.shape, str(obj.dtype)))
                leaf = name.rsplit("/", 1)[-1].lower()
                if any(needle in leaf for needle in needles):
                    candidate_fields.append(name)

        handle.visititems(visitor)
    print(f"  groups ({len(groups)}): {', '.join(groups[:30]) or '/'}")
    print(f"  datasets: {len(datasets)} total; showing up to {max_datasets}")
    for name, shape, dtype in datasets[:max_datasets]:
        print(f"    {name}: shape={shape}, dtype={dtype}")
    print("  time/geolocation candidates:")
    for name in candidate_fields[:60]:
        print(f"    {name}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--products", nargs="+", default=list(DEFAULT_PRODUCTS))
    parser.add_argument("--start", default="2026-02-18", help="inclusive UTC date/time")
    parser.add_argument("--end", default="2026-02-18", help="inclusive day, or exclusive timestamp")
    parser.add_argument("--output-dir", type=Path, default=Path("earthcare_data"))
    parser.add_argument("--bbox", nargs=4, type=float, metavar=("WEST", "SOUTH", "EAST", "NORTH"))
    parser.add_argument("--limit-per-product", type=int, help="download at most N files per product")
    parser.add_argument("--dry-run", action="store_true", help="discover and report without authenticating")
    parser.add_argument("--inspect", action="store_true", help="inspect one verified HDF5 file per product")
    parser.add_argument("--max-inspect-datasets", type=int, default=120)
    parser.add_argument("--collection", default=DEFAULT_COLLECTION)
    parser.add_argument("--catalog-url", default=DEFAULT_CATALOG)
    parser.add_argument("--asset-key", default=DEFAULT_ASSET_KEY, choices=[DEFAULT_ASSET_KEY])
    parser.add_argument("--page-size", type=int, default=100)
    parser.add_argument("--manifest", type=Path, default=Path("earthcare_data/manifest.jsonl"))
    parser.add_argument("--refresh-token-file", type=Path, default=Path("token_YH.txt"))
    parser.add_argument("--auth-config", type=Path)
    parser.add_argument("--client-secret-env", default="MAAP_CLIENT_SECRET")
    parser.add_argument("--token-url", default=DEFAULT_TOKEN_URL)
    parser.add_argument("--client-id", default="offline-token")
    parser.add_argument("--scope", default="offline_access openid")
    parser.add_argument("--connect-timeout", type=float, default=15)
    parser.add_argument("--read-timeout", type=float, default=180)
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="number of concurrent file downloads (default: 1)",
    )
    parser.add_argument(
        "--no-fsync",
        action="store_true",
        help="skip the per-file fsync; size and HDF5 verification still run",
    )
    return parser


def validate_args(args: argparse.Namespace) -> tuple[datetime, datetime, list[float] | None]:
    start = utc_datetime(args.start)
    end_is_day = len(args.end) == 10
    end = utc_datetime(args.end, end=end_is_day)
    if end <= start:
        raise EarthcareError("--end must be later than --start (a date includes that whole UTC day)")
    if args.limit_per_product is not None and args.limit_per_product < 1:
        raise EarthcareError("--limit-per-product must be at least 1")
    if not (1 <= args.page_size <= 1000):
        raise EarthcareError("--page-size must be between 1 and 1000")
    if args.retries < 0:
        raise EarthcareError("--retries cannot be negative")
    if not (1 <= args.workers <= 64):
        raise EarthcareError("--workers must be between 1 and 64")
    return start, end, parse_bbox(args.bbox)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        start, end, bbox = validate_args(args)
        client = CatalogClient(
            args.catalog_url,
            timeout=(args.connect_timeout, args.read_timeout),
            retries=args.retries,
        )
        by_product: dict[str, list[Granule]] = {}
        print(f"UTC interval: {iso_z(start)} to {iso_z(end)} (end exclusive)")
        print(f"Collection: {args.collection}")
        for product in args.products:
            items, matched = client.search(
                collection=args.collection,
                product=product,
                start=start,
                end=end,
                bbox=bbox,
                page_size=args.page_size,
            )
            by_product[product] = items
            expected = sum(item.expected_size or 0 for item in items)
            unknown = sum(item.expected_size is None for item in items)
            print(
                f"{product}: {len(items)} items fetched"
                f" (catalog matched: {matched if matched is not None else 'unknown'}), "
                f"known size {human_size(expected)}, unknown sizes {unknown}"
            )
            if items:
                print(f"  asset keys observed: {', '.join(items[0].asset_keys)}")

        all_items = [item for items in by_product.values() for item in items]
        required = sum(item.expected_size or 0 for item in all_items)
        free = shutil.disk_usage(args.output_dir.parent.resolve()).free
        print(f"Disk space: {human_size(free)} free; known requested size: {human_size(required)}")
        if required > free:
            raise EarthcareError("insufficient free disk space for known file sizes")
        if args.dry_run:
            print("Dry run complete; no authentication or downloads attempted.")
            return 0

        selected = {
            product: items[: args.limit_per_product] if args.limit_per_product else items
            for product, items in by_product.items()
        }
        requested = sum(len(items) for items in selected.values())
        if requested == 0:
            print("No matching files requested; nothing to download.")
            return 0

        token_manager = load_token_manager(args)
        partition_day = (
            start.date()
            if start.time() == dt_time.min and end - start == timedelta(days=1)
            else None
        )
        counts = {"downloaded_verified": 0, "skipped_verified": 0, "failed": 0}
        bytes_downloaded = 0
        bytes_verified = 0
        inspected: dict[str, Path] = {}
        print(
            f"Download settings: {args.workers} worker(s); "
            f"fsync {'disabled' if args.no_fsync else 'enabled'}"
        )
        jobs: dict[
            concurrent.futures.Future[tuple[str, int]],
            tuple[str, int, int, Granule, Path],
        ] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
            for product, items in selected.items():
                for index, granule in enumerate(items, start=1):
                    destination = output_path(args.output_dir, granule, partition_day)
                    future = executor.submit(
                        download_one,
                        granule,
                        destination,
                        token_manager,
                        args.manifest,
                        (args.connect_timeout, args.read_timeout),
                        args.retries,
                        not args.no_fsync,
                    )
                    jobs[future] = (product, index, len(items), granule, destination)

            for future in concurrent.futures.as_completed(jobs):
                product, index, total, granule, destination = jobs[future]
                try:
                    status, size = future.result()
                except Exception as exc:
                    status, size = "failed", 0
                    manifest_record(
                        args.manifest,
                        granule,
                        destination,
                        status,
                        None,
                        f"unexpected {type(exc).__name__}: {exc}",
                    )
                    print(
                        f"  FAILED: {granule.filename}: unexpected {type(exc).__name__}: {exc}",
                        file=sys.stderr,
                    )
                print(f"[{product} {index}/{total}] {granule.filename}: {status}")
                counts[status] += 1
                if status == "downloaded_verified":
                    bytes_downloaded += size
                if status != "failed":
                    bytes_verified += size
                if status != "failed" and product not in inspected:
                    inspected[product] = destination

        print("\nDownload summary")
        print(f"  requested: {requested}")
        print(f"  downloaded and verified: {counts['downloaded_verified']}")
        print(f"  previously verified: {counts['skipped_verified']}")
        print(f"  failures: {counts['failed']}")
        print(f"  newly downloaded size: {human_size(bytes_downloaded)}")
        print(f"  total verified size: {human_size(bytes_verified)}")
        print(f"  manifest: {args.manifest}")
        if args.inspect:
            for product in args.products:
                if product in inspected:
                    inspect_hdf5(inspected[product], args.max_inspect_datasets)
        return 1 if counts["failed"] else 0
    except (EarthcareError, OSError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
