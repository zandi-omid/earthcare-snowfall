from pathlib import Path
import tempfile
import unittest

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_vertical_means import extract_vertical_means, weighted_means


class VerticalMeanTests(unittest.TestCase):
    def test_variable_spacing_thickness_weights_and_zero(self):
        heights = np.array([[0., 500., 1000., 2000.]])
        rates = np.array([[0., 2., 4., 8.]])
        fields = weighted_means(heights, rates, np.ones_like(rates, dtype=bool))
        self.assertAlmostEqual(fields['column_mean_sfr'][0], 4.8)
        self.assertAlmostEqual(fields['below_1000m_mean_sfr'][0], 2.)
        self.assertEqual(fields['below_1000m_valid_thickness_fraction'][0], 1.)
        self.assertEqual(fields['below_1000m_valid_zero_bin_count'][0], 1)
        reversed_fields = weighted_means(heights[:, ::-1], rates[:, ::-1], np.ones_like(rates, dtype=bool))
        for name in fields:
            np.testing.assert_array_equal(fields[name], reversed_fields[name])

    def test_missing_coverage_threshold_and_no_positive_only_selection(self):
        heights = np.array([[0., 500., 1000., 2000.]])
        rates = np.array([[0., np.nan, 4., 8.]])
        valid = np.isfinite(rates)
        fields = weighted_means(heights, rates, valid)
        self.assertEqual(fields['below_1000m_mean_sfr'][0], 2.)
        self.assertEqual(fields['below_1000m_valid_thickness_fraction'][0], .5)
        excluded = weighted_means(heights, rates, valid, .6)
        self.assertTrue(np.isnan(excluded['below_1000m_mean_sfr'][0]))
        self.assertEqual(excluded['below_1000m_available_bin_mean_sfr'][0], 2.)
        missing = weighted_means(heights, rates, np.zeros_like(valid))
        self.assertTrue(np.isnan(missing['column_mean_sfr'][0]))
        zeros = weighted_means(heights, np.zeros_like(rates), np.ones_like(valid))
        self.assertEqual(zeros['column_mean_sfr'][0], 0.)

    def test_invalid_grid_and_below_ground_are_not_used(self):
        fields = weighted_means(np.array([[0., 1000., 500.], [-100., 500., 1000.]]),
                                np.array([[1., 1., 1.], [999., 1., 1.]]), np.ones((2, 3), dtype=bool))
        self.assertTrue(np.isnan(fields['column_mean_sfr'][0]))
        self.assertEqual(fields['column_mean_sfr'][1], 1.)
        self.assertLess(fields['below_1000m_valid_thickness_fraction'][1], 1.)
        outside = weighted_means(np.array([[500., 1100., 2000.]]),
                                 np.array([[1., 999., 999.]]), np.ones((1, 3), dtype=bool))
        self.assertEqual(outside['below_1000m_mean_sfr'][0], 1.)
        with self.assertRaises(ValueError):
            weighted_means(np.zeros((1, 2)), np.zeros((1, 2)), np.ones((1, 2)), 1.1)

    def test_shared_quality_classification_and_datum_checks(self):
        from test_earthcare_fixed_height import FixedHeightTests
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'scene.nc'
            FixedHeightTests().scene(path)
            with netCDF4.Dataset(path, 'a') as dataset:
                fields, _ = extract_vertical_means(dataset)
                self.assertTrue(np.isnan(fields['column_mean_sfr'][3]))
                self.assertLess(fields['below_1000m_valid_thickness_fraction'][2], 1.)
                dataset.groups['AC__TC__2B']['elevation'].definition = 'datum unknown'
                fields, audit = extract_vertical_means(dataset)
                self.assertFalse(audit['datum']['verified'])
                self.assertTrue(np.isnan(fields['column_mean_sfr']).all())


if __name__ == '__main__':
    unittest.main()
