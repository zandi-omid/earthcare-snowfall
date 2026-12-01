import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import netCDF4
import numpy as np

import test_earthcare_fixed_height as fixtures
from earthcare_snowfall.plot_temperature_curtain import plot_temperature,temperature_extension,temperature_limits


class TemperatureTests(unittest.TestCase):
    def test_scene_limits_are_capped_not_fixed(self):
        self.assertEqual(temperature_limits([-30,5]),(-20,5))
        self.assertEqual(temperature_limits([-10,30]),(-10,20))
        self.assertEqual(temperature_limits([-10,5]),(-10,5))
        self.assertEqual(temperature_limits([-30,30]),(-20,20))
        self.assertEqual(temperature_limits(np.ma.array([-50,-5,5,50],mask=[1,0,0,1])),(-5,5))
        for values in ([5,5],[30,40],[-40,-30]):
            lower,upper=temperature_limits(values)
            self.assertTrue(-20<=lower<upper<=20)
    def test_colorbar_extension_uses_only_finite_unmasked_exceedances(self):
        self.assertEqual(temperature_extension([-20,0,20,np.nan]),'neither')
        self.assertEqual(temperature_extension([-20.01,20]),'min')
        self.assertEqual(temperature_extension([-20,20.01]),'max')
        self.assertEqual(temperature_extension([-30,30]),'both')
        self.assertEqual(temperature_extension(np.ma.array([-100,0,100],mask=[1,0,1])),'neither')
        with self.assertRaises(ValueError):
            temperature_extension([np.nan])
    def scene(self,path):
        fixtures.FixedHeightTests().scene(path)
        with netCDF4.Dataset(path,'a') as dataset:
            dataset.processing_digest='test'
            for name in ('ACM_CAP_2B','AC__TC__2B'):
                dataset[name]['height'][:,0]=40000+np.arange(7)*50
            group=dataset['ACM_CAP_2B']
            v=group.createVariable('temperature','f8',('profile','bin'),fill_value=-999.)
            v.units='K'
            v.long_name='atmospheric temperature from X-MET'
            v[:]=np.tile([220.,273.15,280.],(7,1))
            v[0,0]=-999.
            match=dataset.createGroup('MATCH')
            match.createDimension('profile',7)
            match.createVariable('status','i1',('profile',))[:]=[0,0,2,0,0,0,0]

    def test_visible_column_conversion_and_masks_without_snow_filter(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            path=root/'scene.nc'
            self.scene(path)
            original=path.read_bytes()
            def check(figure,*args,**kwargs):
                figure.canvas.draw()
                axis=figure.axes[0]
                self.assertEqual(axis.get_ylim(),(0,20))
                self.assertIn('WGS84 ellipsoid',axis.get_ylabel())
                field=np.ma.asarray(axis.collections[0].get_array()).reshape(7,3)
                self.assertTrue(field.mask[0,0])
                self.assertTrue(field.mask[2].all())
                self.assertTrue(field.mask[:,0].all())  # Above 20 km is not displayed.
                self.assertFalse(field.mask[3,2])  # ACM quality 1 does not mask temperature.
                self.assertAlmostEqual(float(field[1,2]),6.85)
                image=axis.collections[0]
                np.testing.assert_allclose([image.norm.vmin,image.norm.vmax],[0,6.85],atol=1e-10)
                self.assertEqual(image.colorbar.extend,'neither')
                terrain=axis.lines[0]
                self.assertEqual(terrain.get_color(),'#198754')
                self.assertEqual(terrain.get_linewidth(),3)
                labels=[text.get_text() for text in axis.get_legend().get_texts()]
                self.assertEqual(labels,['Terrain elevation'])
                self.assertEqual(len(axis.texts),0)  # No inline contour labels over terrain.
                self.assertIn('X-MET',figure.axes[1].get_ylabel())
            with patch('matplotlib.figure.Figure.savefig',autospec=True,side_effect=check):
                output=plot_temperature(path,root/'plots')
            audit=json.loads(output.with_suffix('.json').read_text())
            self.assertEqual(audit['height_upper_km'],20)
            np.testing.assert_allclose(audit['color_limits_c'],[0,6.85],atol=1e-10)
            self.assertEqual(audit['color_scale'],'linear')
            self.assertEqual(path.read_bytes(),original)

    def test_temperature_units_must_be_verified(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'scene.nc'
            self.scene(path)
            with netCDF4.Dataset(path,'a') as dataset:
                dataset['ACM_CAP_2B/temperature'].units='unknown'
            with self.assertRaisesRegex(ValueError,'Kelvin'):
                plot_temperature(path,Path(folder)/'plots')


if __name__=='__main__':
    unittest.main()
