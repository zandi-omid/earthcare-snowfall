from pathlib import Path
import sqlite3
import tempfile
import unittest

import netCDF4
import numpy as np

from earthcare_snowfall.earthcare_atms_pipeline import (DEFAULTS, GEOD, align_ac_tc, db_connect,
                                     index_atms, match_profiles, process_scene, verify_output)


def observations(lat, lon, time):
    return dict(latitude=np.array(lat,dtype=float), longitude=np.array(lon,dtype=float),
                time=np.array(time,dtype=float), source=np.zeros(len(lat),dtype=int),
                scan=np.arange(len(lat)), pixel=np.zeros(len(lat),dtype=int))


class MatchingTests(unittest.TestCase):
    def test_repeat_assignment_time_eligibility_sign_and_unmatched(self):
        cpr = observations([0,0,0,0,np.nan], [0,0.01,0,40,0], [100,110,10000,100,100])
        atms = observations([0,0], [0,0.05], [-4000,50])
        selected,status,distance,delta = match_profiles(cpr,atms,25,60)
        np.testing.assert_array_equal(selected,[1,1,-1,-1,-1])
        np.testing.assert_array_equal(status,[0,0,3,2,1])
        np.testing.assert_array_equal(delta[:2],[50,60])
        self.assertTrue(np.isnan(delta[2:]).all())

    def test_dateline_poles_and_deterministic_tie(self):
        cpr = observations([0,89.9,0], [179.99,179,0], [0,0,0])
        atms = observations([0,89.9,0,0], [-179.99,-179,0,0], [0,0,0,0])
        selected,status,_,_ = match_profiles(cpr,atms,25,60)
        np.testing.assert_array_equal(selected,[0,1,2])
        self.assertTrue((status==0).all())

    def test_invalid_times_and_empty_candidates(self):
        cpr=observations([0,0],[0,0],[0,np.nan])
        atms=observations([0,999,0],[0,0,999],[np.nan,0,0])
        self.assertEqual(list(match_profiles(cpr,atms,25,60)[1]),[5,1])
        empty=observations([],[],[])
        self.assertEqual(list(match_profiles(cpr,empty,25,60,False)[1]),[4,1])

    def test_search_matches_brute_force_wgs84(self):
        rng=np.random.default_rng(15)
        atms=observations(rng.uniform(-89,89,250),rng.uniform(-180,180,250),rng.uniform(-4000,4000,250))
        cpr=observations(atms['latitude'][:20]+0.01,atms['longitude'][:20]+0.01,np.zeros(20))
        selected,_,_,_=match_profiles(cpr,atms,2000,60)
        for i in range(20):
            _,_,d=GEOD.inv(np.full(250,cpr['longitude'][i]),np.full(250,cpr['latitude'][i]),atms['longitude'],atms['latitude'])
            eligible=(d<=2e6)&(np.abs(atms['time'])<=3600)
            expected=np.flatnonzero(eligible)[np.argmin(d[eligible])] if eligible.any() else -1
            self.assertEqual(selected[i],expected)


class FileTests(unittest.TestCase):
    def ec_file(self,path,tc=False):
        with netCDF4.Dataset(path,'w') as d:
            science=d.createGroup('ScienceData')
            science.createDimension('along_track',4)
            science.createDimension('JSG_height',3)
            for name,values in [('time',[0,1,2,3]),('latitude',[0,0,0,30]),('longitude',[0,.01,.02,40]),('elevation',[0,0,0,0])]:
                v=science.createVariable(name,'f8',('along_track',));v[:]=values
                v.units='seconds since 2026-01-02 00:00:00 UTC' if name=='time' else 'm' if name=='elevation' else 'degrees'
            height=science.createVariable('height','f4',('along_track','JSG_height'));height[:]=[1000,500,0];height.units='m'
            if tc:
                v=science.createVariable('synergetic_target_classification','i1',('along_track','JSG_height'))
                v.definition='-1: unknown\n0: ground\n1: clear\n17: snow and supercooled liquid'
                v[:]=[17,1,0];v[1,0]=-1
            else:
                v=science.createVariable('ice_mass_flux','f4',('along_track','JSG_height'),fill_value=-999)
                v.units='kg m-2 s-1';v[:]=0;v[0,0]=.001;v[1,1]=-999
                v=science.createVariable('ice_mass_flux_error','f4',('along_track','JSG_height'));v.units='1';v[:]=.5
                v=science.createVariable('quality_status','i1',('along_track',));v[:]=[0,1,9,0]
                v=science.createVariable('packed_test','i2',('along_track',),fill_value=-32768)
                v.scale_factor=.01;v.add_offset=20.;v.set_auto_maskandscale(False);v[:]=[0,100,-32768,500]
            header=d.createGroup('HeaderData').createGroup('VariableProductHeader').createGroup('MainProductHeader')
            for name,value in {'orbitNumber':9078,'frameID':'B','frameStartTime':'2026-01-02T00:00:00Z',
                'frameStopTime':'2026-01-02T00:00:03Z','sensingStartTime':'2026-01-02T00:00:00Z',
                'sensingStopTime':'2026-01-02T00:00:03Z','processingStartTime':'2026-01-03T00:00:00Z',
                'processorName':'AC-TC' if tc else 'ACM-CAP','processorMajorVersion':11,
                'processorMinorVersion':50,'degradedProductQualityFlag':0}.items():
                v=header.createVariable(name,str if isinstance(value,str) else 'i4',());v[...]=value

    def atms_file(self,path):
        with netCDF4.Dataset(path,'w') as d:
            d.platform='N20';d.instrument='ATMS'
            for name,size in [('Scanline',3),('Field_of_view',3),('Channel',22)]:d.createDimension(name,size)
            v=d.createVariable('BeamTime','f8',('Scanline',));v.units='seconds since 2026-01-02 00:00:00 UTC';v[:]=[0,1,2]
            for name,values in [('Latitude',np.zeros((3,3))),('Longitude',np.tile([0,.1,.2],(3,1))),
                                ('SFR',np.zeros((3,3))),('SD',np.zeros((3,3))),('dqf',np.zeros((3,3)))]:
                v=d.createVariable(name,'f4',('Scanline','Field_of_view'),fill_value=-999);v[:]=values
                v.units='mm/hr' if name=='SFR' else '1'
                if name=='SFR':v.valid_range=np.array([.02,10],dtype='f4')
                if name=='SD':
                    v.valid_range=np.array([0,1],dtype='f4');v[0,0]=-17
            v=d.createVariable('AT','f4',('Scanline','Field_of_view','Channel'));v.units='Kelvin';v[:]=250

    def test_native_roundtrip_context_fills_rerun_and_configuration(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder); noaa=root/'noaa';noaa.mkdir();tc=root/'tc';tc.mkdir()
            acm=root/'ECA_EXBC_ACM_CAP_2B_test_09078B.h5';target_tc=tc/'ECA_EXBC_AC__TC__2B_test_09078B.h5'
            self.ec_file(acm);self.ec_file(target_tc,True)
            self.atms_file(noaa/'SFR_test.nc')
            config=dict(DEFAULTS,noaa_dir=str(noaa),ac_tc_dir=str(tc),index=str(root/'index.sqlite'),output_dir=str(root/'out'))
            self.assertEqual(index_atms(config,'2026-01-02','2026-01-02'),0)
            record=process_scene(acm,config);output=Path(record['output_filename'])
            self.assertEqual(record['matched_profiles'],3)
            with netCDF4.Dataset(output) as d:
                self.assertEqual(set(d.groups),{'MATCH','ATMS','ATMS_CONTEXT','metadata','ACM_CAP_2B','AC__TC__2B','ANALYSIS_CLASSIFICATION','ANALYSIS_FIXED_HEIGHT'})
                self.assertTrue((d.groups['ANALYSIS_FIXED_HEIGHT']['selected_bin_index'][:] == -1).all())
                np.testing.assert_array_equal(d.groups['ACM_CAP_2B']['quality_status'][:],[0,1,9,0])
                self.assertTrue(np.ma.is_masked(d.groups['ACM_CAP_2B']['ice_mass_flux'][1,1]))
                self.assertTrue(np.ma.is_masked(d.groups['ACM_CAP_2B']['snowfall_rate'][1,1]))
                self.assertAlmostEqual(float(d.groups['ACM_CAP_2B']['snowfall_rate'][0,0]),3.6,places=5)
                self.assertEqual(float(d.groups['ACM_CAP_2B']['snowfall_rate'][0,1]),0)
                self.assertEqual(float(d.groups['ACM_CAP_2B']['ice_mass_flux_error'][0,0]),.5)
                self.assertEqual(float(d.groups['ATMS']['SFR_decoded'][0]),0)
                self.assertEqual(float(d.groups['ATMS']['SD_code'][0]),-17)
                np.testing.assert_array_equal(d.groups['ACM_CAP_2B']['packed_test'][:].compressed(),[20,21,25])
                self.assertTrue(np.ma.is_masked(d.groups['ATMS']['SFR'][3]))
                context=next(iter(d.groups['ATMS_CONTEXT'].groups.values()))
                np.testing.assert_array_equal(context['original_scan_index'][:],[0,1,2])
                self.assertEqual(context['AT'].shape,(3,3,22))
                self.assertEqual(int(d.groups['MATCH']['status'][3]),2)
            self.assertEqual(process_scene(acm,config)['processing_status'],'skipped_verified')
            changed=process_scene(acm,dict(config,max_abs_time_difference_minutes=30))
            self.assertNotEqual(changed['output_filename'],str(output))
            with netCDF4.Dataset(acm,'a') as d:
                d.groups['ScienceData']['longitude'][:]=40
            with netCDF4.Dataset(target_tc,'a') as d:
                d.groups['ScienceData']['longitude'][:]=40
            no_matches=process_scene(acm,config)
            self.assertEqual(no_matches['matched_profiles'],0)
            with netCDF4.Dataset(no_matches['output_filename']) as d:
                self.assertEqual(d.groups['ATMS']['AT'].shape,(4,22))
                self.assertTrue(np.ma.getmaskarray(d.groups['ATMS']['SFR'][:]).all())
            with netCDF4.Dataset(output,'a') as d:d.complete=0
            with self.assertRaisesRegex(ValueError,'completion'):
                verify_output(output,record['processing_digest'])
            with netCDF4.Dataset(no_matches['output_filename'],'a') as d:d.complete=0
            self.assertEqual(process_scene(acm,config)['processing_status'],'completed')

    def test_alignment_rejects_equal_shape_wrong_locations(self):
        with tempfile.TemporaryDirectory() as folder:
            acm=Path(folder)/'a.h5';tc=Path(folder)/'b.h5'
            self.ec_file(acm);self.ec_file(tc,True)
            with netCDF4.Dataset(tc,'a') as d:d.groups['ScienceData']['latitude'][0]=1
            with self.assertRaisesRegex(ValueError,'latitude'):
                align_ac_tc(acm,tc)


if __name__=='__main__':
    unittest.main()
