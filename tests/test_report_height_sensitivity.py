from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from earthcare_snowfall.report_height_sensitivity import charts


class HeightReportTests(unittest.TestCase):
    def test_height_axes_negative_values_and_undefined_metrics(self):
        table=pd.DataFrame(dict(max_abs_time_minutes=[60]*4,target_height_m=[500,1000,500,1000],
             product=['NOAA','NOAA','ERA5_sf','ERA5_sf'],kge_2009=[-.5,.2,np.nan,.1]))
        def check(figure,*args,**kwargs):
            figure.canvas.draw()
            axis=figure.axes[0]
            self.assertEqual(axis.get_xlabel(),'CPR target height AGL (m)')
            self.assertEqual([t.get_text() for t in axis.get_xticklabels()],['500','1000'])
            self.assertEqual(len(axis.patches),3)
            self.assertTrue(any(p.get_height()<0 for p in axis.patches))
            self.assertIn('N/A',[t.get_text() for t in axis.texts])
        with patch('matplotlib.figure.Figure.savefig',autospec=True,side_effect=check):
            charts(table,['kge_2009'],Path('not_written.png'))


if __name__=='__main__':
    unittest.main()
