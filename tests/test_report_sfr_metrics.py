import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from earthcare_snowfall.analyze_collocated_sfr import Scores
from earthcare_snowfall.report_sfr_metrics import parser, run, bar_charts


class ReportTests(unittest.TestCase):
    def fixture(self, root):
        records=[]
        for window in (15,30,60):
            for product, values in [('NOAA',[0,.2,1]),('ERA5_sf',[0,.1,.5])]:
                score=Scores(.01)
                score.update([0,.1,1],values)
                records.append(dict(product=product,max_abs_time_minutes=window,
                                    sample='common_total',subset='all_valid',
                                    snow_threshold_mm_h=.01,**score.result()))
        pd.DataFrame(records).to_csv(root/'metrics.csv',index=False)
        (root/'summary.json').write_text(json.dumps(dict(complete=True,configuration={})))
        return parser().parse_args(['--input-dir',str(root)])

    def test_outputs_and_source_preservation(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            args=self.fixture(root)
            original=(root/'metrics.csv').read_bytes()
            self.assertEqual(run(args),0)
            report=root/'reports/common_total_all_valid'
            self.assertEqual(len(list(report.glob('*.png'))),8)
            self.assertEqual(len(pd.read_csv(report/'categorical_metrics.csv')),6)
            self.assertEqual(len(pd.read_csv(report/'quantitative_metrics.csv')),6)
            text=(report/'report.md').read_text()
            self.assertIn('POD',text)
            self.assertIn('correct_negatives',text)
            self.assertEqual((root/'metrics.csv').read_bytes(),original)

    def test_incomplete_and_missing_products_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            args=self.fixture(root)
            (root/'summary.json').write_text('{"complete": false}')
            with self.assertRaisesRegex(ValueError,'not complete'):
                run(args)
            (root/'summary.json').write_text('{"complete": true}')
            table=pd.read_csv(root/'metrics.csv').iloc[:-1]
            table.to_csv(root/'metrics.csv',index=False)
            with self.assertRaisesRegex(ValueError,'missing requested product'):
                run(args)

    def test_both_snow_has_only_quantitative_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            args=self.fixture(root)
            table=pd.read_csv(root/'metrics.csv')
            table['sample']='pairwise'
            table['subset']='both_snow'
            table.to_csv(root/'metrics.csv',index=False)
            args.sample='pairwise'
            args.subset='both_snow'
            self.assertEqual(run(args),0)
            output=root/'reports/pairwise_both_snow'
            self.assertEqual(len(list(output.glob('*.png'))),2)
            self.assertFalse((output/'categorical_metrics.csv').exists())
            self.assertIn('Both CPR and product SFR > 0.01',(output/'report.md').read_text())

    def test_count_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            args=self.fixture(root)
            table=pd.read_csv(root/'metrics.csv')
            table.loc[0,'n']=10
            table.to_csv(root/'metrics.csv',index=False)
            with self.assertRaisesRegex(ValueError,'do not sum'):
                run(args)

    def test_negative_kge_and_undefined_bars_not_replaced_with_zero(self):
        values=pd.DataFrame(dict(product=['NOAA','ERA5_sf'],max_abs_time_minutes=[60,60],
                                 kge_2009=[-5,np.nan]))
        def check(figure,*args,**kwargs):
            axis=figure.axes[0]
            self.assertEqual(len(axis.patches),1)
            self.assertEqual(axis.patches[0].get_height(),-5)
            self.assertLess(axis.get_ylim()[0],-5)
            self.assertIn('N/A',[text.get_text() for text in axis.texts])
        with patch('matplotlib.figure.Figure.savefig',autospec=True,side_effect=check):
            bar_charts(values,['NOAA','ERA5_sf'],['kge_2009'],Path('not_written.png'))


if __name__=='__main__':
    unittest.main()
