import unittest
import tempfile
from pathlib import Path

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_classification import (NATIVE, classification_groups, confidence_categories,
    default_mapping, evaluation_mask, validate_mapping)


class ClassificationTests(unittest.TestCase):
    def test_every_native_code(self):
        values=np.array(list(NATIVE))[None,:]
        detail,overview,masks=classification_groups(values,NATIVE)
        for group in default_mapping()['groups']:
            selected=np.isin(values,group['codes'])
            self.assertTrue((detail[selected]==group['id']).all())
            self.assertTrue((overview[selected]==group['overview']).all())
        for code in (13,14,15,16,17):
            self.assertEqual(masks['snow_mask'][values==code][0],1)
        self.assertEqual(masks['snow_mask'][values==12][0],0)
        self.assertEqual(masks['melting_snow_mask'][values==12][0],1)
        self.assertEqual(masks['snow_mask'][values==3][0],0)
        self.assertEqual(overview[values==3][0],7)
        self.assertEqual(masks['snow_mask'][values==-1][0],-1)
        self.assertEqual(masks['snow_mask'][values==6][0],0)

    def test_missing_unknown_unexpected_and_failed_are_distinct(self):
        values=np.array([[-1,np.nan,103,17],[-1,np.nan,103,17]])
        detail,overview,masks=classification_groups(values,NATIVE,alignment=[0,1])
        np.testing.assert_array_equal(detail[0],[14,100,102,3])
        np.testing.assert_array_equal(detail[1],[101]*4)
        np.testing.assert_array_equal(masks['snow_mask'][0],[-1,-1,-1,1])
        np.testing.assert_array_equal(masks['snow_mask'][1],[-1]*4)
        detail,_,masks=classification_groups(values,NATIVE,alignment=[2,1])
        np.testing.assert_array_equal(detail[0],[100]*4)
        np.testing.assert_array_equal(masks['snow_mask'][0],[-1]*4)

    def test_cpr_only_codes_not_accepted_as_synergetic(self):
        definitions={6:'melting snow',7:'rimed snow',8:'snow',17:'removed clutter, snow likely'}
        detail,_,masks=classification_groups(np.array([[6,7,8,17]]),definitions)
        np.testing.assert_array_equal(detail,[[102]*4])
        np.testing.assert_array_equal(masks['snow_mask'],[[-1]*4])

    def test_confidence_not_quality_score(self):
        defs={i:('high confidence' if i<4 else 'moderate confidence' if i<10 else 'low confidence' if i<16 else 'no data') for i in range(17)}
        values=np.array([[0,3,4,8,9,10,14,15,16,np.nan,99]])
        np.testing.assert_array_equal(confidence_categories(values,defs),[[0,0,1,1,1,2,2,2,3,100,102]])

    def test_evaluation_subsets_keep_zero_exclude_missing(self):
        q=np.array([0,1,7,8,9,np.nan])
        values=np.array([[0,1,np.nan]]*6)
        strict=evaluation_mask(q,values,'strict')
        expanded=evaluation_mask(q,values,'expanded')
        failed=evaluation_mask(q,values,'failed')
        self.assertEqual(strict.sum(),2)
        self.assertEqual(expanded.sum(),6)
        self.assertEqual(failed.sum(),4)
        self.assertTrue(strict[0,0])
        with self.assertRaises(ValueError):
            evaluation_mask(q,values,'strict',{0:'high confidence (surface)'})

    def test_configurable_mapping_checks_coverage(self):
        mapping=default_mapping()
        mapping['groups'][0]['codes']=[13,14]
        with self.assertRaises(ValueError):
            validate_mapping(mapping)

    def test_integrated_roundtrip_and_unmodified_matching(self):
        from test_earthcare_atms_pipeline import FileTests
        from earthcare_snowfall.earthcare_atms_pipeline import DEFAULTS, index_atms, process_scene
        from earthcare_snowfall.earthcare_classification_io import verify_extension
        fixture = FileTests()
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'noaa').mkdir()
            (root / 'tc').mkdir()
            acm = root / 'ECA_EXBC_ACM_CAP_2B_test_09078B.h5'
            tc = root / 'tc/ECA_EXBC_AC__TC__2B_test_09078B.h5'
            fixture.ec_file(acm)
            fixture.ec_file(tc, True)
            originals = (acm.read_bytes(), tc.read_bytes())
            fixture.atms_file(root / 'noaa/SFR_test.nc')
            config = dict(DEFAULTS, noaa_dir=str(root / 'noaa'), ac_tc_dir=str(root / 'tc'),
                          index=str(root / 'index.sqlite'), output_dir=str(root / 'scenes'))
            index_atms(config, '2026-01-02', '2026-01-02')
            target = Path(process_scene(acm, config)['output_filename'])
            with netCDF4.Dataset(target) as dataset:
                np.testing.assert_array_equal(
                    dataset.groups['ANALYSIS_CLASSIFICATION']['snow_mask'][:, 0], [1, -1, 1, 1])
                np.testing.assert_array_equal(
                    dataset.groups['ANALYSIS_CLASSIFICATION']['overview_group_medium_resolution'][:],
                    np.full((4, 3), 100))
                verify_extension(target, dataset.classification_extension_digest, dataset=dataset)
            original_output = target.read_bytes()
            self.assertEqual(process_scene(acm, config)['processing_status'], 'skipped_verified')
            self.assertEqual(target.read_bytes(), original_output)
            self.assertEqual((acm.read_bytes(), tc.read_bytes()), originals)
            # Altering native alignment must still fail integrated construction.
            with netCDF4.Dataset(tc, 'a') as dataset:
                dataset.groups['ScienceData']['longitude'][0] = 1
            with self.assertRaisesRegex(ValueError, 'longitude'):
                process_scene(acm, config)


if __name__=='__main__':
    unittest.main()
