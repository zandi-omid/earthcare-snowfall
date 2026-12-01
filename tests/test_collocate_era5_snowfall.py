from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.collocate_era5_snowfall import FIELDS, fov_means, run, sample_profiles


class Era5CollocationTests(unittest.TestCase):
    def make_file(self, root):
        folder = root / "2026/01/02"
        folder.mkdir(parents=True)
        path = folder / "era5_combined_test.nc"
        with netCDF4.Dataset(path, "w") as dataset:
            for name, length in (("valid_time", 24), ("latitude", 2), ("longitude", 3)):
                dataset.createDimension(name, length)
            time = dataset.createVariable("valid_time", "i8", ("valid_time",))
            time.units = "seconds since 2026-01-02 00:00:00"
            time.calendar = "proleptic_gregorian"
            time[:] = np.arange(24) * 3600
            for name, values, units in (("latitude", [60, 50], "degrees_north"),
                                        ("longitude", [0, 1, 359], "degrees_east")):
                var = dataset.createVariable(name, "f8", (name,))
                var.units = units
                var[:] = values
            version = dataset.createVariable("expver_snowfall", str, ("valid_time",))
            version[:] = np.array(["0005"] * 24, dtype=object)
            for name, value in (("sf", 0.003), ("csf", 0.001), ("lsf", 0.002)):
                var = dataset.createVariable(name, "f4", ("valid_time", "latitude", "longitude"),
                                             fill_value=-9999)
                var.units = "m of water equivalent"
                var.GRIB_stepType = "accum"
                var.GRIB_stepUnits = 1
                var.GRIB_paramId = FIELDS[name]
                var.source_expver = "expver_snowfall"
                var[:] = value
            dataset["sf"][0, 0, 2] = 0
            dataset["sf"][1, 0, 2] = -9999
        return path

    def table(self):
        return pd.DataFrame({
            "earthcare_file": ["ECA_09078B.h5"] * 4,
            "earthcare_profile": [0, 1, 2, 3], "matched": [True, True, True, False],
            "earthcare_time": ["2026-01-01 23:59:00", "2026-01-02 00:00:00",
                               "2026-01-02 00:01:00", "2026-01-02 01:00:00"],
            "earthcare_latitude": [60.0] * 4, "earthcare_longitude": [-1.0] * 4,
            "noaa_file": ["test.nc"] * 4, "noaa_scanline": [0] * 4, "noaa_fov": [0] * 4,
        })

    def test_midnight_wrapping_versions_fill_and_zero(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            self.make_file(root)
            result = sample_profiles(self.table(), root)
            self.assertEqual(len(result), 3)
            self.assertEqual(list(result.era5_interval_end_utc.dt.hour), [0, 0, 1])
            self.assertTrue((result.era5_longitude == -1).all())
            self.assertTrue((result.era5_distance_km < 1e-6).all())
            self.assertEqual(result.era5_sf_mm_hr.iloc[0], 0)
            self.assertTrue(np.isnan(result.era5_sf_mm_hr.iloc[2]))
            np.testing.assert_allclose(result.era5_csf_mm_hr, 1, rtol=1e-6)
            np.testing.assert_allclose(result.era5_csf_plus_lsf_mm_hr, 3, rtol=1e-6)
            self.assertTrue((result.era5_sf_expver == "0005").all())
            grouped = fov_means(result)
            self.assertEqual(grouped.era5_sf_valid_profile_count.iloc[0], 2)
            self.assertEqual(grouped.era5_sf_mm_hr.iloc[0], 0)
            self.assertAlmostEqual(grouped.era5_sf_valid_fraction.iloc[0], 2 / 3)

    def test_unverified_units_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            path = self.make_file(root)
            with netCDF4.Dataset(path, "a") as dataset:
                dataset["sf"].units = "kg m-2 s-1"
            with self.assertRaisesRegex(ValueError, "unverified units"):
                sample_profiles(self.table(), root)

    def test_missing_hour_file_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(ValueError, "expected one combined ERA5 file"):
                sample_profiles(self.table(), Path(folder))

    def test_output_tables_summary_and_plot(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            self.make_file(root)
            table_path = root / "profiles.csv"
            self.table().to_csv(table_path, index=False)
            output = root / "outputs"
            run(SimpleNamespace(profiles=table_path, era5_dir=root, surface_fovs=None,
                                output_dir=output, display_min_sfr=0.01, no_title=True))
            for suffix in ("era5_profiles.csv", "era5_fov_means.csv", "era5_summary.json",
                           "era5_snowfall_comparison.png"):
                self.assertGreater((output / f"09078B_{suffix}").stat().st_size, 0)


if __name__ == "__main__":
    unittest.main()
