from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import netCDF4
import numpy as np

from earthcare_snowfall.era5_downloader import combine_daily


class DailyMergeTests(unittest.TestCase):
    def make_source(self, path, field, versions, latitude=50.0):
        with netCDF4.Dataset(path, "w") as dataset:
            for name, length in (("valid_time", 2), ("latitude", 1), ("longitude", 1)):
                dataset.createDimension(name, length)
            for name, values in (("valid_time", [0, 3600]), ("latitude", [latitude]),
                                 ("longitude", [10.0])):
                variable = dataset.createVariable(name, "f8", (name,))
                variable[:] = values
            version = dataset.createVariable("expver", str, ("valid_time",))
            version[:] = np.array(versions, dtype=object)
            variable = dataset.createVariable(field, "f4", ("valid_time", "latitude", "longitude"))
            variable.coordinates = "expver"
            variable[:] = np.array([1, 2]).reshape(2, 1, 1)

    def test_different_versions_preserved_and_fields_linked(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            snow, met = root / "era5_snowfall_test.nc", root / "era5_meteorology_test.nc"
            self.make_source(snow, "sf", ["0001", "0005"])
            self.make_source(met, "t2m", ["0005", "0005"])
            target = root / "combined.nc"
            with patch("earthcare_snowfall.era5_downloader.verify", return_value={}):
                status, _ = combine_daily([snow, met], target, {})
            self.assertEqual(status, "combined_verified")
            with netCDF4.Dataset(target) as dataset:
                self.assertNotIn("expver", dataset.variables)
                self.assertEqual(list(dataset["expver_snowfall"][:]), ["0001", "0005"])
                self.assertEqual(list(dataset["expver_meteorology"][:]), ["0005", "0005"])
                self.assertEqual(dataset["sf"].coordinates, "expver_snowfall")
                self.assertEqual(dataset["t2m"].source_expver, "expver_meteorology")
                np.testing.assert_array_equal(dataset["sf"][:].ravel(), [1, 2])
            self.assertFalse(target.with_name(target.name + ".part").exists())

    def test_identical_versions_keep_shared_indicator(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            snow, met = root / "era5_snowfall_test.nc", root / "era5_meteorology_test.nc"
            for path, field in ((snow, "sf"), (met, "t2m")):
                self.make_source(path, field, ["0005", "0005"])
            with patch("earthcare_snowfall.era5_downloader.verify", return_value={}):
                combine_daily([snow, met], root / "combined.nc", {})
            with netCDF4.Dataset(root / "combined.nc") as dataset:
                self.assertIn("expver", dataset.variables)
                self.assertEqual(dataset["sf"].coordinates, "expver")

    def test_grid_mismatch_still_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            snow, met = root / "era5_snowfall_test.nc", root / "era5_meteorology_test.nc"
            self.make_source(snow, "sf", ["0001", "0005"])
            self.make_source(met, "t2m", ["0005", "0005"], latitude=51.0)
            target = root / "combined.nc"
            with self.assertRaisesRegex(ValueError, "coordinate differs: latitude"):
                combine_daily([snow, met], target, {})
            self.assertFalse(target.exists())


if __name__ == "__main__":
    unittest.main()
