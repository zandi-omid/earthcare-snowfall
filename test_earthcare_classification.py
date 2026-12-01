import unittest
import tempfile
from pathlib import Path

import netCDF4
import numpy as np

from earthcare_classification import (NATIVE, classification_groups, confidence_categories,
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

    def test_enriched_roundtrip_and_unmodified_matching(self):
        from test_earthcare_atms_pipeline import FileTests
        from earthcare_atms_pipeline import DEFAULTS,index_atms,process_scene
        from extend_earthcare_classification import extend,verify_extension
        fixture=FileTests()
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            (root/'noaa').mkdir();(root/'tc').mkdir()
            acm=root/'ECA_EXBC_ACM_CAP_2B_test_09078B.h5'
            tc=root/'tc/ECA_EXBC_AC__TC__2B_test_09078B.h5'
            fixture.ec_file(acm);fixture.ec_file(tc,True)
            fixture.atms_file(root/'noaa/SFR_test.nc')
            config=dict(DEFAULTS,noaa_dir=str(root/'noaa'),ac_tc_dir=str(root/'tc'),
                        index=str(root/'index.sqlite'),output_dir=str(root/'parent'))
            index_atms(config,'2026-01-02','2026-01-02')
            parent=Path(process_scene(acm,config)['output_filename'])
            result=extend(parent,root/'extended',root,default_mapping())
            with netCDF4.Dataset(parent) as a,netCDF4.Dataset(result['output_filename']) as b:
                self.assertEqual(a.total_profiles,b.total_profiles)
                self.assertEqual(a.matched_profiles,b.matched_profiles)
                for name in a.groups['MATCH'].variables:
                    np.testing.assert_array_equal(a.groups['MATCH'][name][:],b.groups['MATCH'][name][:])
                for name in a.groups['AC__TC__2B'].variables:
                    left,right=a.groups['AC__TC__2B'][name],b.groups['AC__TC__2B'][name]
                    np.testing.assert_array_equal(left[:],right[:])
                    self.assertEqual(left.ncattrs(),right.ncattrs())
                    for attr in left.ncattrs():
                        np.testing.assert_array_equal(left.getncattr(attr),right.getncattr(attr))
                np.testing.assert_array_equal(b.groups['ANALYSIS_CLASSIFICATION']['snow_mask'][:,0],[1,-1,1,1])
                np.testing.assert_array_equal(b.groups['ANALYSIS_CLASSIFICATION']['overview_group_medium_resolution'][:],np.full((4,3),100))
                verify_extension(result['output_filename'],b.classification_extension_digest,dataset=b)
            self.assertEqual(extend(parent,root/'extended',root,default_mapping())['processing_status'],'skipped_verified')
            with netCDF4.Dataset(tc,'a') as d:
                d.groups['ScienceData']['longitude'][0]=1
            with self.assertRaisesRegex(ValueError,'longitude'):
                extend(parent,root/'extended',root,default_mapping())


if __name__=='__main__':
    unittest.main()
