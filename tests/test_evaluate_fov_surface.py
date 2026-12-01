import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.evaluate_fov_surface import classify_codes,read_surface,run,parser


class SurfaceTests(unittest.TestCase):
    def source(self,path,codes=(0,0,1,2)):
        with netCDF4.Dataset(path,'w') as dataset:
            dataset.createDimension('profile',4)
            match=dataset.createGroup('MATCH')
            atms=dataset.createGroup('ATMS')
            ids=atms.createVariable('observation_id',str,('profile',))
            ids[:]=np.asarray(['a','a','b','c'],dtype=object)
            variable=atms.createVariable('Sfc_type','i2',('profile',),fill_value=-999)
            variable.long_name='Type of Surface: 0-ocean, 1-land, 2-coast'
            variable.valid_range=np.asarray([0,2],dtype='i2')
            variable[:]=codes
            for name,value in [('status',0),('in_analysis_period',1),
                               ('absolute_time_difference_seconds',60),('distance_km',1)]:
                match.createVariable(name,'f8',('profile',))[:]=value
        stat=path.stat()
        return dict(path=str(path),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)

    def test_native_definitions_and_unexpected_codes(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'scene.nc'
            record=self.source(path,(0,-999,7,2))
            table=read_surface((record,60,25))
            self.assertEqual(table.surface_token.tolist(),['0','missing','7','2'])
            with netCDF4.Dataset(path,'a') as dataset:
                dataset['ATMS/Sfc_type'].long_name='Undocumented categories'
            stat=path.stat()
            record.update(bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)
            with self.assertRaisesRegex(ValueError,'unverified Sfc_type'):
                read_surface((record,60,25))

    def test_conflicts_and_missing_never_use_majority_vote(self):
        result=classify_codes({'a':{'0'},'b':{'1','2'},'c':{'missing'},'d':{'7'}},
                              ['a','b','c','d','e']).set_index('atms_observation_id')
        self.assertEqual(result.loc['a','surface_class'],'ocean')
        self.assertEqual(result.loc['b','surface_status'],'conflicting_surface_type')
        self.assertEqual(result.loc['c','surface_status'],'missing_surface_type')
        self.assertEqual(result.loc['d','surface_status'],'unexpected_surface_type')
        self.assertEqual(result.loc['e','surface_status'],'missing_surface_type')
        self.assertEqual(result.loc['b','surface_class'],'unknown')

    def test_metrics_partition_and_preserve_native_source(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            record=self.source(root/'scene.nc')
            original=(root/'scene.nc').read_bytes()
            profile=root/'profiles'
            profile.mkdir()
            profile_summary=profile/'summary.json'
            profile_summary.write_text(json.dumps(dict(complete=True,sources=[record])))
            source=root/'fov'
            source.mkdir()
            summary=dict(complete=True,statistical_unit='ATMS FOV / CPR-pass encounter',
                configuration=dict(time_windows=[15,30,60],max_distance_km=25),
                source_database=dict(path=str(profile/'profiles.sqlite')),
                source_profile_summary_sha256=hashlib.sha256(profile_summary.read_bytes()).hexdigest(),
                windows=[dict(max_abs_time_minutes=w,fov_pass_records=3) for w in (15,30,60)])
            (source/'summary.json').write_text(json.dumps(summary))
            tables=[]
            for window in (15,30,60):
                tables.append(pd.DataFrame(dict(atms_observation_id=['a','b','c'],
                     max_abs_time_minutes=[window]*3,cpr_mean_1000m_mm_h=[0,.02,.03],
                     noaa_sfr_mm_h=[0,.04,.01],noaa_quality_eligible=[1]*3,
                     era5_sf_mean_mm_h=[0,.03,.04],era5_csf_mean_mm_h=[0]*3,
                     era5_lsf_mean_mm_h=[0,.03,.04])))
            pd.concat(tables).to_csv(source/'fov_samples.csv.gz',index=False)
            args=parser().parse_args(['--input-dir',str(source),'--output-dir',str(root/'output'),
                                      '--workers','1','--chunk-rows','1'])
            self.assertEqual(run(args),0)
            metrics=pd.read_csv(root/'output/metrics_by_surface.csv')
            def select(surface,product,subset):
                return metrics[(metrics.surface_class==surface)&(metrics['product']==product)
                       &(metrics['sample']=='pairwise')&(metrics['subset']==subset)
                       &(metrics.max_abs_time_minutes==60)].iloc[0]
            self.assertEqual(select('ocean','NOAA','all_valid').correct_negatives,1)
            self.assertEqual(select('land','NOAA','both_snow').n,1)
            self.assertEqual(select('coast','NOAA','both_snow').n,0)
            self.assertEqual(select('coast','ERA5_sf','both_snow').n,1)
            counts=pd.read_csv(root/'output/surface_counts.csv')
            self.assertEqual(counts.fov_pass_records.sum(),9)
            self.assertEqual(original,(root/'scene.nc').read_bytes())


if __name__=='__main__':
    unittest.main()
