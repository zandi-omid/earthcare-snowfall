from pathlib import Path
import tempfile
import unittest
import json

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_era5 import add_group, verify_group
from earthcare_snowfall.attach_era5_to_scene import attach


class SavedEra5Tests(unittest.TestCase):
    def fixture(self, root):
        from test_collocate_era5_snowfall import Era5CollocationTests
        era5 = root / 'era5'
        Era5CollocationTests().make_file(era5)
        path = root / 'scene.nc'
        with netCDF4.Dataset(path, 'w') as dataset:
            dataset.complete = 1
            dataset.manifest_record=json.dumps(dict(frame='09078B'))
            dataset.processing_digest = 'parent'
            for name in ('MATCH', 'ACM_CAP_2B'):
                group = dataset.createGroup(name)
                group.createDimension('profile', 5)
            match, acm = dataset.groups.values()
            status = match.createVariable('status', 'i1', ('profile',))
            status[:] = [0, 0, 0, 2, 1]
            time = acm.createVariable('time', 'f8', ('profile',))
            time.units = 'seconds since 2026-01-01 00:00:00 UTC'
            time[:] = [86340, 86400, 86460, 90000, 86460]
            lat = acm.createVariable('latitude', 'f8', ('profile',), fill_value=np.nan)
            lat[:] = [60, 60, 60, 60, np.nan]
            lon = acm.createVariable('longitude', 'f8', ('profile',))
            lon[:] = -1
        return path, era5

    def test_all_profiles_midnight_zeros_fills_versions_and_offsets(self):
        with tempfile.TemporaryDirectory() as directory:
            path, era5 = self.fixture(Path(directory))
            with netCDF4.Dataset(path, 'a') as dataset:
                audit = add_group(dataset, era5)
                self.assertEqual(audit['sampled_profiles'], 4)
                self.assertEqual(audit['sampled_unmatched_profiles'], 1)
                group = dataset.groups['ERA5']
                np.testing.assert_array_equal(group['sampling_status'][:], [0, 0, 0, 0, 1])
                self.assertEqual(group['sf_mm_hr'][0], 0)
                self.assertEqual(group['sf_expver'][0], '0005')
                self.assertEqual(group['end_minus_cpr_seconds'][1], 0)
                self.assertEqual(group['midpoint_minus_cpr_seconds'][1], -1800)
                self.assertTrue(np.ma.is_masked(group['sf_mm_hr'][2]))
                self.assertEqual(group['source_file_index'][4], -1)
                report = verify_group(dataset, direct_source_checks=True)
                self.assertEqual(report['direct_source_profiles_checked'], 4)
                self.assertEqual(report['sf']['zero'], 2)
                group['sf_mm_hr'].units = 'bad'
                with self.assertRaisesRegex(ValueError, 'units'):
                    verify_group(dataset)

    def test_atomic_attachment_preserves_parent_and_rerun(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path, era5 = self.fixture(root)
            original = path.read_bytes()
            output, report = attach(path, era5, root / 'outputs')
            self.assertEqual(original, path.read_bytes())
            self.assertTrue(report['original_unchanged'])
            again, _ = attach(output, era5, root / 'outputs')
            self.assertEqual(output, again)
            self.assertFalse(list((root / 'outputs').glob('*.part')))

    def test_missing_file_failure_does_not_publish_complete_output(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path, _ = self.fixture(root)
            with self.assertRaisesRegex(ValueError, 'expected one combined'):
                attach(path, root / 'missing', root / 'outputs')
            self.assertFalse(list((root / 'outputs').glob('*.nc')))

    def test_negative_accumulations_remain_negative_not_zero(self):
        with tempfile.TemporaryDirectory() as directory:
            path, era5 = self.fixture(Path(directory))
            with netCDF4.Dataset(next(era5.rglob('era5_combined_*.nc')), 'a') as original:
                original['csf'][0, 0, 2] = -.0001
            with netCDF4.Dataset(path, 'a') as dataset:
                add_group(dataset, era5)
                group = dataset.groups['ERA5']
                self.assertLess(group['csf_accumulation_m'][0], 0)
                self.assertEqual(group['csf_negative'][0], 1)
                self.assertTrue(np.ma.is_masked(group['csf_mm_hr'][0]))
                self.assertEqual(verify_group(dataset)['csf']['negative'], 2)

    def test_pipeline_can_build_era5_in_the_same_atomic_scene(self):
        from test_earthcare_atms_pipeline import FileTests
        from test_collocate_era5_snowfall import Era5CollocationTests
        from earthcare_snowfall.earthcare_atms_pipeline import DEFAULTS, index_atms, process_scene, verify_output
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'noaa').mkdir()
            (root / 'tc').mkdir()
            acm = root / 'ECA_EXBC_ACM_CAP_2B_test_09078B.h5'
            tc = root / 'tc/ECA_EXBC_AC__TC__2B_test_09078B.h5'
            fixture = FileTests()
            fixture.ec_file(acm)
            fixture.ec_file(tc, True)
            fixture.atms_file(root / 'noaa/SFR_test.nc')
            Era5CollocationTests().make_file(root / 'era5')
            config = dict(DEFAULTS, noaa_dir=str(root / 'noaa'), ac_tc_dir=str(root / 'tc'),
                          era5_dir=str(root / 'era5'), index=str(root / 'index.sqlite'),
                          output_dir=str(root / 'outputs'))
            index_atms(config, '2026-01-02', '2026-01-02')
            record = process_scene(acm, config)
            with netCDF4.Dataset(record['output_filename']) as dataset:
                self.assertIn('ERA5', dataset.groups)
                self.assertEqual(len(dataset.groups['ERA5'].dimensions['profile']), 4)
            verify_output(record['output_filename'], record['processing_digest'])
            self.assertEqual(process_scene(acm, config)['processing_status'], 'skipped_verified')


if __name__ == '__main__':
    unittest.main()
