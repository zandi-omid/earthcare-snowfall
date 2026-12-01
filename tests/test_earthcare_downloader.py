import tempfile
import unittest
from datetime import timezone
from pathlib import Path

import h5py

from earthcare_snowfall.earthcare_downloader import (
    asset_size,
    next_link,
    output_path,
    safe_filename,
    utc_datetime,
    verify_hdf5,
)


class DownloaderTests(unittest.TestCase):
    def test_date_end_is_next_midnight(self):
        value = utc_datetime("2026-02-18", end=True)
        self.assertEqual(value.isoformat(), "2026-02-19T00:00:00+00:00")
        self.assertEqual(value.tzinfo, timezone.utc)

    def test_asset_size_and_filename(self):
        self.assertEqual(asset_size({"file:size": 123}), 123)
        self.assertEqual(asset_size({"size": "456"}), 456)
        self.assertEqual(
            safe_filename("https://example.test/path/a%20file.h5", "item"), "a file.h5"
        )

    def test_next_link(self):
        payload = {"links": [{"rel": "self", "href": "a"}, {"rel": "next", "href": "b"}]}
        self.assertEqual(next_link(payload)["href"], "b")

    def test_single_day_partition_uses_requested_day(self):
        from earthcare_snowfall.earthcare_downloader import Granule

        granule = Granule(
            item_id="item",
            product="ACM_CAP_2B",
            item_datetime=utc_datetime("2026-02-17T23:59:00Z"),
            filename="item.h5",
            href="https://example.test/item.h5",
            expected_size=None,
            asset_keys=("enclosure_h5",),
        )
        path = output_path(Path("earthcare_data"), granule, utc_datetime("2026-02-18").date())
        self.assertEqual(
            path,
            Path("earthcare_data/ACM_CAP_2B/2026/02/18/item.h5"),
        )

    def test_hdf5_verification(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.h5"
            with h5py.File(path, "w") as handle:
                handle.create_dataset("x", data=[1, 2, 3])
            valid, error = verify_hdf5(path, path.stat().st_size)
            self.assertTrue(valid, error)
            valid, _ = verify_hdf5(path, path.stat().st_size + 1)
            self.assertFalse(valid)


if __name__ == "__main__":
    unittest.main()
