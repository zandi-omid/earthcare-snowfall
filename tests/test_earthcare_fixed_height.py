from pathlib import Path
import tempfile
import unittest
import json

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_fixed_height import extract, nearest_bins, verify_group, write_group
from earthcare_snowfall.extract_earthcare_fixed_height import export_scene


class FixedHeightTests(unittest.TestCase):
    def scene(self, path):
        with netCDF4.Dataset(path, 'w') as dataset:
            dataset.complete = 1
            dataset.manifest_record=json.dumps(dict(frame='09078B'))
            for name in ('ACM_CAP_2B', 'AC__TC__2B'):
                group = dataset.createGroup(name)
                group.createDimension('profile', 7)
                group.createDimension('bin', 3)
                for key, values in (('time', np.arange(7)), ('latitude', np.arange(7)),
                                    ('longitude', np.arange(7)), ('elevation', np.arange(7) * 50)):
                    variable = group.createVariable(key, 'f8', ('profile',))
                    variable[:] = values
                    variable.units = 'seconds since 2026-01-02 00:00:00 UTC' if key == 'time' else 'm' if key == 'elevation' else 'degrees'
                group['elevation'].definition = 'Terrain elevation of pixel centers above WGS84 ellipsoid'
                height = group.createVariable('height', 'f8', ('profile', 'bin'))
                height.units = 'm'
                height.definition = 'Height of pixel centers above WGS84 ellipsoid'
                agl = np.tile([1000., 500., 0.], (7, 1))
                agl[5] = [1500, 850, 0]
                height[:] = agl + np.arange(7)[:, None] * 50
            acm, tc = dataset.groups.values()
            flux = acm.createVariable('ice_mass_flux', 'f8', ('profile', 'bin'), fill_value=-999.)
            flux.units = 'kg m-2 s-1'
            flux[:] = .001
            flux[0, 1] = -999
            flux[1, 1] = 0
            error = acm.createVariable('ice_mass_flux_error', 'f8', ('profile', 'bin'))
            error.units = '1'
            error.long_name = 'One-sigma error in natural logarithm of ice mass flux'
            error[:] = .5
            quality = acm.createVariable('quality_status', 'i1', ('profile',))
            quality.definition = '0: Good\n1: Unconverged\n9: Convergence failed'
            quality[:] = [0, 0, 0, 1, 0, 0, 0]
            classes = tc.createVariable('synergetic_target_classification', 'i1', ('profile', 'bin'))
            classes.definition = '-1: unknown\n0: ground\n1: clear\n3: possible snow (clutter)\n6: heavy mixed-phase precipitation\n14: snow (no liquid)'
            classes[:] = 14
            classes[2, 1] = 3
            classes[6, 1] = 6
            quality = tc.createVariable('quality_status', 'i1', ('profile', 'bin'))
            quality.definition = '2: high confidence (hydrometeors)\n14: low confidence (extinguished)\n16: no data'
            quality[:] = 2
            quality[4, 1] = 14

    def test_selection_geometry_order_missing_and_ties(self):
        grid = np.array([[1000, 500, 0], [0, 500, 1000], [np.nan] * 3, [450, 550, 1200]])
        index, height, difference, valid = nearest_bins(grid, [500, 1000], 60)
        np.testing.assert_array_equal(index[:, 0], [1, 1, -1, 0])
        self.assertEqual(height[3, 0], 450)
        self.assertEqual(difference[3, 0], -50)
        self.assertFalse(valid[2].any())
        self.assertFalse(valid[3, 1])
        _, _, _, tolerance_valid = nearest_bins(np.array([[560.], [560.001]]), [500], 60)
        np.testing.assert_array_equal(tolerance_valid[:, 0], [True, False])

    def test_temperature_same_selected_bin_kelvin_conversion_and_independent_validity(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'scene.nc'
            self.scene(path)
            with netCDF4.Dataset(path,'a') as dataset:
                v=dataset['ACM_CAP_2B'].createVariable('temperature','f8',('profile','bin'),fill_value=-999.)
                v.units='K'
                v.long_name='atmospheric temperature from X-MET'
                v[:]=np.tile([260.,270.,280.],(7,1))
                v[1,0]=-999.
                fields,audit=extract(dataset)
                # At profile 0, 500 m flux is missing but temperature is retained.
                self.assertEqual(fields['temperature_at_selected_bin_k'][0,0],270)
                self.assertAlmostEqual(fields['temperature_at_selected_bin_c'][0,0],-3.15)
                self.assertTrue(np.isnan(fields['snowfall_rate'][0,0]))
                # Missing temperature does not invalidate independently valid snowfall.
                self.assertTrue(np.isnan(fields['temperature_at_selected_bin_k'][1,1]))
                self.assertEqual(fields['validity_status'][1,1],1)
                self.assertTrue(audit['temperature']['units_verified'])
                write_group(dataset,fields,audit)
                self.assertEqual(dataset['ANALYSIS_FIXED_HEIGHT/temperature_at_selected_bin_c'].units,'degree_Celsius')
                verify_group(dataset)
                v.units='unresolved'
                changed,changed_audit=extract(dataset)
                self.assertTrue(np.isnan(changed['temperature_at_selected_bin_k']).all())
                np.testing.assert_array_equal(changed['validity_status'],fields['validity_status'])
                self.assertFalse(changed_audit['temperature']['units_verified'])

    def test_packed_flux_masks_fill_before_scaling(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'scene.nc'
            self.scene(path)
            with netCDF4.Dataset(path, 'a') as dataset:
                flux = dataset.groups['ACM_CAP_2B']['ice_mass_flux']
                flux.scale_factor = .001
                flux.add_offset = 0.
                flux.set_auto_maskandscale(False)
                flux[0, 1] = -999.
                flux[1, 1] = 0.
                flux[6, 1] = 2.
                fields, _ = extract(dataset)
                self.assertTrue(np.isnan(fields['ice_mass_flux'][0, 0]))
                self.assertEqual(fields['snowfall_rate'][1, 0], 0.)
                self.assertEqual(fields['snowfall_rate'][6, 0], 7.2)

    def test_fixed_bin_no_search_zero_uncertainty_and_independent_masks(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'scene.nc'
            self.scene(path)
            with netCDF4.Dataset(path, 'a') as dataset:
                fields, audit = extract(dataset)
                self.assertTrue(audit['datum']['verified'])
                self.assertEqual(fields['selected_bin_index'][0, 0], 1)
                self.assertTrue(np.isnan(fields['snowfall_rate'][0, 0]))
                self.assertEqual(fields['snowfall_rate'][0, 1], 3.6)
                self.assertEqual(fields['snowfall_rate'][1, 0], 0)
                self.assertEqual(fields['ice_mass_flux_error'][1, 0], .5)
                np.testing.assert_array_equal(fields['validity_status'][:, 0], [0, 1, 0, 0, 0, 0, 1])
                self.assertEqual(fields['native_snowfall_rate'][2, 0], 3.6)
                self.assertEqual(fields['retrieval_valid'][2, 0], 1)
                self.assertEqual(fields['classification_valid'][2, 0], 0)
                self.assertEqual(fields['selected_height_agl_m'][5, 0], 850)
                self.assertEqual(fields['geometry_valid'][5, 0], 0)
                self.assertEqual(fields['snowfall_rate'][6, 0], 3.6)
                write_group(dataset, fields, audit)
                verify_group(dataset)

    def test_configurable_quality_snow_screen_and_tolerance(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'scene.nc'
            self.scene(path)
            with netCDF4.Dataset(path) as dataset:
                fields, _ = extract(dataset, dict(acm_quality_codes=[0, 1],
                    classification_codes=[14], tolerance_m=400))
                self.assertTrue(fields['validity_status'][3, 0])
                self.assertTrue(fields['validity_status'][5, 0])
                self.assertFalse(fields['validity_status'][6, 0])
                self.assertEqual(fields['native_snowfall_rate'][6, 0], 3.6)
                with self.assertRaises(ValueError):
                    extract(dataset, dict(classification_codes=[99]))

    def test_datum_failures_and_unverified_units_produce_missing(self):
        for failure in ('definition', 'coordinate', 'units', 'time'):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory() as folder:
                path = Path(folder) / 'scene.nc'
                self.scene(path)
                with netCDF4.Dataset(path, 'a') as dataset:
                    tc = dataset.groups['AC__TC__2B']
                    if failure == 'definition':
                        tc['elevation'].definition = 'Terrain elevation'
                    elif failure == 'coordinate':
                        tc['elevation'][0] = 1
                    elif failure == 'time':
                        tc['time'][0] = 2
                    else:
                        dataset.groups['ACM_CAP_2B']['ice_mass_flux'].units = 'unknown'
                    fields, audit = extract(dataset)
                    self.assertFalse(fields['validity_status'].any())
                    self.assertTrue(np.isnan(fields['snowfall_rate']).all())
                    if failure != 'units':
                        self.assertFalse(audit['datum']['verified'])
                        self.assertTrue((fields['selected_bin_index'] == -1).all())
                        self.assertEqual(fields['acm_quality_code'][3, 0], 1)

    def test_export_does_not_modify_source_and_roundtrips_missing(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'scene.nc'
            self.scene(path)
            original = path.read_bytes()
            outputs, _ = export_scene(path, Path(folder) / 'derived')
            self.assertEqual(path.read_bytes(), original)
            self.assertTrue(all(output.exists() for output in outputs))
            with netCDF4.Dataset(outputs[0]) as dataset:
                self.assertEqual(dataset.groups['ANALYSIS_FIXED_HEIGHT']['snowfall_rate'][1, 0], 0)
                self.assertTrue(np.ma.is_masked(dataset.groups['ANALYSIS_FIXED_HEIGHT']['snowfall_rate'][0, 0]))


if __name__ == '__main__':
    unittest.main()
