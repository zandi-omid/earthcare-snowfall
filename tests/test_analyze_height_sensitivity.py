import json
from pathlib import Path
import tempfile
import unittest

import netCDF4
import numpy as np
import pandas as pd

import test_earthcare_fixed_height as fixtures
from earthcare_snowfall.analyze_height_sensitivity import aggregate_heights,update_height_scores,strict_confidence,orbit_result
from earthcare_snowfall.earthcare_fixed_height import extract


class HeightTests(unittest.TestCase):
    def profiles(self):
        return pd.DataFrame(dict(atms_observation_id=['a','a','b','b'],baseline=['BC']*4,cpr_orbit=['09078']*4,
            absolute_dt_seconds=[60,1200,60,60],noaa_sfr_mm_h=[.2,.2,.1,.1],noaa_quality_eligible=[1]*4,
            era5_sf_mm_h=[.2,.4,.1,.1],era5_sampling_status=[0]*4,
            h500_native_rate=[0,.4,.2,.4],h1000_native_rate=[.2,.6,.4,.8],
            h500_actual=[510]*4,h1000_actual=[990]*4,
            h500_baseline_valid=[True,True,False,False],h1000_baseline_valid=[True]*4,
            h500_high_moderate_valid=[True,False,False,False],h1000_high_moderate_valid=[True]*4))

    def test_zeros_time_filter_and_common_members(self):
        tables=aggregate_heights(self.profiles(),[500,1000],[15,60],1,.5,['baseline','high_moderate'])
        select=lambda policy,members,w:next(t for t in tables if t.confidence_policy.iloc[0]==policy
                       and t.member_support.iloc[0]==members and t.max_abs_time_minutes.iloc[0]==w).set_index('atms_observation_id')
        own=select('baseline','height_specific',60)
        self.assertAlmostEqual(own.loc['a','h500_cpr'],.2)
        self.assertTrue(np.isnan(own.loc['b','h500_cpr']))
        self.assertEqual(select('baseline','height_specific',15).loc['a','h500_cpr'],0)
        fixed=select('high_moderate','common_profiles',60)
        self.assertEqual(fixed.loc['a','h500_cpr'],0)
        self.assertEqual(fixed.loc['a','h1000_cpr'],.2)
        self.assertEqual(fixed.loc['a','h500_era5'],fixed.loc['a','h1000_era5'])
        self.assertEqual(fixed.loc['a','h500_valid_fraction'],.5)

    def test_common_fov_and_conditional_membership_fixed_across_heights(self):
        table=next(t for t in aggregate_heights(self.profiles(),[500,1000],[60],1,.5,['baseline'])
                   if t.member_support.iloc[0]=='height_specific')
        table['surface_class']='land'
        scores={}
        update_height_scores(scores,table,[500,1000],.01)
        def n(support,subset,height):
            return scores[('baseline',support,'land',60,'NOAA','pairwise',subset,height)].n
        self.assertEqual(n('height_specific','all_valid',500),1)
        self.assertEqual(n('height_specific','all_valid',1000),2)
        self.assertEqual(n('common_fovs','all_valid',500),1)
        self.assertEqual(n('common_fovs','all_valid',1000),1)
        self.assertEqual(n('common_fovs','both_snow',500),n('common_fovs','both_snow',1000))

    def test_era5_requires_all_cpr_members_and_noaa_conflicts_fail(self):
        profiles=self.profiles()
        profiles.loc[1,'era5_sf_mm_h']=np.nan
        table=aggregate_heights(profiles,[500,1000],[60],1,.5,['baseline'])[0].set_index('atms_observation_id')
        self.assertTrue(np.isnan(table.loc['a','h500_era5']))
        self.assertAlmostEqual(table.loc['a','h500_cpr'],.2)
        profiles.loc[1,'noaa_sfr_mm_h']=5
        with self.assertRaisesRegex(ValueError,'disagree'):
            aggregate_heights(profiles,[500,1000],[60],1,.5,['baseline'])

    def test_conservative_confidence_does_not_change_baseline(self):
        fields=dict(ac_tc_quality_code=np.array([[2,8,11,13,14,16,np.nan]]))
        audit=dict(source_attributes=dict(ac_tc_quality_code=dict(definition='2: high confidence (hydrometeors)\n'
                 '8: moderate confidence (hydrometeors)\n11: low confidence (hydrometeors)\n'
                 '13: low confidence (radar artefact)\n14: low confidence (extinguished)\n16: no data')))
        mask,codes=strict_confidence(fields,audit)
        np.testing.assert_array_equal(mask,[[True,True,False,False,False,False,False]])
        self.assertEqual(codes,[2,8])

    def test_worker_writes_selected_bins_without_modifying_source(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            path=root/'09078B_scene.nc'
            fixtures.FixedHeightTests().scene(path)
            with netCDF4.Dataset(path,'a') as dataset:
                dataset.manifest_record=json.dumps(dict(frame='09078B',baseline='BC'))
                dataset.processing_digest='test'
                dataset.createDimension('profile',7)
                match=dataset.createGroup('MATCH')
                atms=dataset.createGroup('ATMS')
                era5=dataset.createGroup('ERA5')
                for name,value in [('status',0),('in_analysis_period',1),('distance_km',1),
                                   ('absolute_time_difference_seconds',60)]:
                    match.createVariable(name,'f8',('profile',))[:]=value
                match.createVariable('earthcare_profile_key',str,('profile',))[:]=np.asarray([str(i) for i in range(7)],object)
                atms.createVariable('observation_id',str,('profile',))[:]=np.asarray(['a']*7,object)
                for group,name,value in [(atms,'SFR_decoded',.2),(atms,'dqf',0),(atms,'SD_code',1),
                                         (era5,'sf_mm_hr',.3),(era5,'sampling_status',0)]:
                    variable=group.createVariable(name,'f8',('profile',))
                    variable[:]=value
                    variable.units='mm h-1'
            original=path.read_bytes()
            stat=path.stat()
            record=dict(path=str(path),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)
            config=dict(heights=[500,1000],windows=[60],tolerance_m=60,max_distance_km=25,
                        min_valid_profiles=1,min_valid_fraction=.1,policies=['baseline','high_moderate'],
                        noaa_dqf_codes=[0],noaa_sd_codes=[0,1])
            result=orbit_result(('09078',[record],config,str(root/'out')))
            self.assertEqual(result[0],'09078')
            self.assertEqual(len(result[1]),4)
            with netCDF4.Dataset(root/'out/selected_heights/BC/09078B_scene_heights.nc') as dataset:
                group=dataset['ANALYSIS_FIXED_HEIGHT']
                self.assertEqual(group['selected_bin_index'][0,0],1)
                self.assertTrue(np.ma.is_masked(group['snowfall_rate'][0,0]))
                self.assertEqual(group['snowfall_rate'][1,0],0)
                self.assertTrue(np.ma.is_masked(group['snowfall_rate'][2,0]))
                self.assertEqual(group['ice_mass_flux_error'][1,0],.5)
            self.assertEqual(path.read_bytes(),original)


if __name__=='__main__':
    unittest.main()
