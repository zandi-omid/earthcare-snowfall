import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import netCDF4
import numpy as np
import pandas as pd

from earthcare_snowfall.preview_atms_fov_average import display, preview
import test_evaluate_atms_fov as fixtures


class PreviewTests(unittest.TestCase):
    def test_display_never_changes_averaging_input(self):
        values=np.array([0,.005,.01,1,np.nan])
        original=values.copy()
        np.testing.assert_array_equal(display(values,'log'),[np.nan,np.nan,.01,1,np.nan])
        np.testing.assert_array_equal(display(values,'linear'),values)
        np.testing.assert_array_equal(values,original)

    def test_preview_and_source_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            scene=root/'scene.nc'
            with netCDF4.Dataset(scene,'w') as dataset:
                dataset.manifest_record=json.dumps(dict(frame='09001A'))
                dataset.processing_configuration=json.dumps(dict(max_abs_time_difference_minutes=60))
            original=scene.read_bytes()
            profiles=fixtures.FovTests().profiles()
            from matplotlib.figure import Figure
            original_savefig=Figure.savefig
            def check_legend(figure,*args,**kwargs):
                labels=[text.get_text() for text in figure.axes[0].get_legend().get_texts()]
                self.assertIn('CPR 1000 m AGL mean per assigned ATMS FOV',labels)
                return original_savefig(figure,*args,**kwargs)
            with patch('earthcare_snowfall.preview_atms_fov_average.profile_table',return_value=(profiles,dict(
                    processing_digest='test',fixed_height={}))),patch(
                        'matplotlib.figure.Figure.savefig',autospec=True,side_effect=check_legend):
                report=preview(scene,root/'plots')
                self.assertEqual(report['assigned_atms_fovs'],4)
                self.assertEqual(report['valid_cpr_fov_means'],4)
                self.assertEqual(report['valid_zero_fov_means'],1)
                saved=pd.read_csv(root/'plots/09001A/09001A_fov_averages.csv')
                a=saved[(saved.atms_observation_id=='a')&(saved.cpr_orbit.astype(str)=='09001')]
                # CSV readers may parse a zero-padded orbit as an integer.
                if a.empty:
                    a=saved[(saved.atms_observation_id=='a')&(saved.cpr_orbit==9001)]
                self.assertEqual(float(a.cpr_mean_1000m_mm_h.iloc[0]),1)
                self.assertEqual(scene.read_bytes(),original)
                with self.assertRaisesRegex(ValueError,'cannot expand'):
                    preview(scene,root/'plots',window=120)


if __name__=='__main__':
    unittest.main()
