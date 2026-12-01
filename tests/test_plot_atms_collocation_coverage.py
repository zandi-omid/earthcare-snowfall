from pathlib import Path
import tempfile
import unittest

import netCDF4
import numpy as np

from earthcare_snowfall.plot_atms_collocation_coverage import neighborhood_counts,read_centers,count_color_scale


class CoverageTests(unittest.TestCase):
    def test_discrete_count_bands_include_endpoints(self):
        cmap,norm,bounds,labels=count_color_scale(16)
        self.assertEqual(labels,['1-4','5-8','9-12','13-16'])
        self.assertEqual(cmap.N,4)
        np.testing.assert_array_equal(norm([1,4,5,8,9,12,13,16]),[0,0,1,1,2,2,3,3])
        self.assertEqual(count_color_scale(17)[3][-1],'17-20')

    def test_unmatched_scene_needs_no_atms_coordinate_schema(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'unmatched.nc'
            with netCDF4.Dataset(path,'w') as dataset:
                dataset.createDimension('profile',1)
                dataset.createGroup('ATMS')
                group=dataset.createGroup('MATCH')
                for name,value in [('status',2),('in_analysis_period',1),
                                   ('absolute_time_difference_seconds',np.nan),('distance_km',np.nan)]:
                    group.createVariable(name,'f8',('profile',))[:]=value
            stat=path.stat()
            record=dict(path=str(path),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)
            self.assertTrue(read_centers((record,60,25)).empty)

    def test_neighbors_cross_dateline_preserve_coincident_observations(self):
        latitude=[0,0,0,0,45]
        longitude=[179.95,-179.95,0,0,0]
        np.testing.assert_array_equal(neighborhood_counts(latitude,longitude,25),[2,2,2,2,1])
        np.testing.assert_array_equal(neighborhood_counts(latitude,longitude,1),[1,1,2,2,1])
        with self.assertRaises(ValueError):
            neighborhood_counts(latitude,longitude,0)

    def test_centers_are_atms_not_cpr_and_repeated_assignments_deduplicate(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'scene.nc'
            with netCDF4.Dataset(path,'w') as dataset:
                dataset.createDimension('profile',5)
                atms=dataset.createGroup('ATMS')
                match=dataset.createGroup('MATCH')
                ids=atms.createVariable('observation_id',str,('profile',))
                ids[:]=np.asarray(['a','a','b','c','d'],dtype=object)
                for name,values in [('Latitude',[10,10,20,30,40]),('Longitude',[1,1,2,3,4])]:
                    atms.createVariable(name,'f8',('profile',))[:]=values
                for name,values in [('status',[0,0,0,0,0]),('in_analysis_period',[1,1,1,1,0]),
                                    ('absolute_time_difference_seconds',[10,20,3600,3601,0]),
                                    ('distance_km',[1,1,25,1,1])]:
                    match.createVariable(name,'f8',('profile',))[:]=values
            stat=path.stat()
            record=dict(path=str(path),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)
            table=read_centers((record,60,25))
            self.assertEqual(table.atms_observation_id.tolist(),['a','b'])
            np.testing.assert_array_equal(table.latitude,[10,20])
            np.testing.assert_array_equal(table.longitude,[1,2])
            record['bytes']+=1
            with self.assertRaisesRegex(ValueError,'source changed'):
                read_centers((record,60,25))


if __name__=='__main__':
    unittest.main()
