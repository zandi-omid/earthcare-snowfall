import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from earthcare_snowfall.evaluate_fov_both_snow import parser,run


class SavedFovTests(unittest.TestCase):
    def test_chunked_pairwise_metrics_and_source_preservation(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            source=root/'source'
            source.mkdir()
            (source/'summary.json').write_text(json.dumps(dict(complete=True,
                 statistical_unit='ATMS FOV / CPR-pass encounter')))
            table=pd.DataFrame(dict(max_abs_time_minutes=[60]*5,
                 cpr_mean_1000m_mm_h=[.01,.02,.03,.04,np.nan],
                 noaa_sfr_mm_h=[1,.03,.01,.08,1],noaa_quality_eligible=[1,1,1,1,1],
                 era5_sf_mean_mm_h=[1,.04,.06,np.nan,1],
                 era5_csf_mean_mm_h=[0]*5,era5_lsf_mean_mm_h=[0]*5))
            data=source/'fov_samples.csv.gz'
            table.to_csv(data,index=False)
            original=data.read_bytes()
            args=parser().parse_args(['--input-dir',str(source),'--output-dir',str(root/'output'),
                                     '--chunk-rows','1'])
            self.assertEqual(run(args),0)
            metrics=pd.read_csv(root/'output/metrics.csv').set_index('product')
            self.assertEqual(metrics.loc['NOAA','n'],2)
            self.assertAlmostEqual(metrics.loc['NOAA','reference_mean_mm_h'],.03)
            self.assertEqual(metrics.loc['ERA5_sf','n'],2)
            self.assertAlmostEqual(metrics.loc['ERA5_sf','reference_mean_mm_h'],.025)
            self.assertTrue((metrics['subset']=='both_snow').all())
            self.assertTrue((metrics['sample']=='pairwise').all())
            self.assertEqual(original,data.read_bytes())


if __name__=='__main__':
    unittest.main()
