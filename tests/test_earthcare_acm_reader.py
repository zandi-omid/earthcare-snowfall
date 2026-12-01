import unittest
from pathlib import Path

import numpy as np

from earthcare_snowfall.earthcare_acm_reader import (
    EXPECTED_FLUX_UNITS,
    _height_order,
    completed_files,
    open_acm_cap,
    processing_baseline,
    quality_masked_copy,
)


DATA_DIR = Path("earthcare_data/ACM_CAP_2B/2026/02/18")


class ReaderTests(unittest.TestCase):
    def test_processing_baseline(self):
        path = Path("ECA_EXBC_ACM_CAP_2B_example.h5")
        self.assertEqual(processing_baseline(path), "BC")

    def test_completed_files_exclude_parts(self):
        files = completed_files(DATA_DIR, limit=2)
        self.assertLessEqual(len(files), 2)
        self.assertTrue(all(path.suffix == ".h5" for path in files))

    def test_height_order(self):
        self.assertEqual(_height_order(np.array([[3.0, 2.0, 1.0]])), "strictly descending")

    def test_real_file_decoding_and_derivation(self):
        files = completed_files(DATA_DIR, limit=1)
        if not files:
            self.skipTest("no completed EarthCARE file")
        with open_acm_cap(files[0]) as dataset:
            self.assertTrue(np.issubdtype(dataset.time.dtype, np.datetime64))
            self.assertEqual(dataset.ice_mass_flux.attrs["units"], EXPECTED_FLUX_UNITS)
            self.assertEqual(dataset.snowfall_rate.attrs["units"], "mm h-1")
            valid = np.isfinite(dataset.ice_mass_flux.values)
            np.testing.assert_allclose(
                dataset.snowfall_rate.values[valid],
                dataset.ice_mass_flux.values[valid] * 3600,
            )
            self.assertEqual(dataset.ice_mass_flux_error.attrs["units"], "1")

    def test_quality_mask_is_non_destructive(self):
        files = completed_files(DATA_DIR, limit=1)
        if not files:
            self.skipTest("no completed EarthCARE file")
        with open_acm_cap(files[0]) as dataset:
            original = dataset.ice_mass_flux.values.copy()
            masked = quality_masked_copy(dataset, ["ice_mass_flux"])
            np.testing.assert_allclose(dataset.ice_mass_flux.values, original, equal_nan=True)
            self.assertLessEqual(
                np.isfinite(masked.ice_mass_flux.values).sum(),
                np.isfinite(original).sum(),
            )
            self.assertNotIn("quality_filter", dataset.attrs)


if __name__ == "__main__":
    unittest.main()
