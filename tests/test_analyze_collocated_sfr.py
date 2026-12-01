import argparse
import gzip
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import netCDF4

from earthcare_snowfall.analyze_collocated_sfr import Scores, compute_metrics, parser, run, store


class MetricsTests(unittest.TestCase):
    def test_perfect(self):
        score = Scores(.01)
        score.update([0, .01, 1, 3], [0, .01, 1, 3])
        result = score.result()
        self.assertAlmostEqual(result['cc'], 1)
        self.assertAlmostEqual(result['kge_2009'], 1)
        self.assertEqual(result['rmse_mm_h'], 0)
        self.assertEqual(result['hits'], 3)
        self.assertEqual(result['correct_negatives'], 1)

    def test_chunked_moments(self):
        x = np.array([0, 1, 4, 2, 6.])
        y = np.array([1, 3, 2, 4, 8.])
        score = Scores(.01)
        score.update(x[:2], y[:2])
        score.update(x[2:], y[2:])
        result = score.result()
        r = np.corrcoef(x, y)[0, 1]
        alpha, beta = np.std(y)/np.std(x), y.mean()/x.mean()
        self.assertAlmostEqual(result['cc'], r)
        self.assertAlmostEqual(result['kge_2009'], 1-np.sqrt((r-1)**2+(alpha-1)**2+(beta-1)**2))
        self.assertAlmostEqual(result['rmse_mm_h'], np.sqrt(np.mean((y-x)**2)))

    def test_categorical_and_missing(self):
        score = Scores(.01)
        score.update([.01, .1, 0, 0, np.nan, -1], [.02, 0, .1, 0, 1, 1])
        result = score.result()
        self.assertEqual([result[k] for k in ('hits', 'misses', 'false_alarms', 'correct_negatives')], [1]*4)
        self.assertEqual(result['n'], 4)
        self.assertAlmostEqual(result['pod'], .5)
        self.assertAlmostEqual(result['far'], .5)
        self.assertAlmostEqual(result['csi'], 1/3)
        self.assertAlmostEqual(result['hss'], 0)
        self.assertAlmostEqual(result['ets'], 0)

    def test_constant_and_empty(self):
        for x, y in (([], []), ([0, 0], [0, 0]), ([1, 1], [2, 2])):
            score = Scores(.01)
            score.update(x, y)
            result = score.result()
            self.assertTrue(np.isnan(result['cc']))
            self.assertTrue(np.isnan(result['kge_2009']))
        self.assertEqual(result['rmse_mm_h'], 1)

    def test_dedup_and_conflict(self):
        with sqlite3.connect(':memory:') as con:
            conflicts = []
            table = pd.DataFrame(dict(profile_key=['a', 'b'], source_scene=['one']*2,
                                      source_profile=[0, 1], frame=['F']*2,
                                      cpr_1000m_sfr_mm_h=[0., 2.], conflict=[0]*2))
            self.assertEqual(store(con, table, conflicts), 0)
            other = table.copy()
            other.source_scene = 'two'
            other.source_profile += 10
            other.frame = 'G'
            self.assertEqual(store(con, other, conflicts), 2)
            other.loc[0, 'cpr_1000m_sfr_mm_h'] = 1
            store(con, other, conflicts)
            self.assertEqual(con.execute('SELECT COUNT(*) FROM samples').fetchone()[0], 2)
            self.assertEqual(con.execute("SELECT conflict FROM samples WHERE profile_key='a'").fetchone()[0], 1)
            self.assertEqual(len(conflicts), 1)

    def test_matching_and_quality_subsets(self):
        table = pd.DataFrame(dict(
            cpr_1000m_sfr_mm_h=[0., 1, 2, 3, 4, 5, 6], validity_status=[1]*7,
            noaa_sfr_mm_h=[0., 2, 2, 3, 4, 5, 6],
            noaa_quality_eligible=[True, True, False, True, True, True, True],
            era5_sf_mm_h=[0., 1, 2, 3, 4, 5, 6], era5_csf_mm_h=[0.]*7,
            era5_lsf_mm_h=[0., 1, 2, 3, 4, 5, 6], era5_sampling_status=[0]*7,
            match_status=[0, 0, 0, 1, 0, 0, 0], in_analysis_period=[1, 1, 1, 1, 0, 1, 1],
            conflict=[0, 0, 0, 0, 0, 1, 0], absolute_dt_seconds=[0, 1200, 0, 0, 0, 0, 0],
            distance_km=[1, 1, 1, 1, 1, 1, 26]))
        args = argparse.Namespace(time_windows=[15, 30], max_distance_km=25, snow_threshold=.01)
        with sqlite3.connect(':memory:') as con, tempfile.TemporaryDirectory() as directory:
            table.to_sql('samples', con, index=False)
            compute_metrics(con, args, Path(directory))
            metrics = pd.read_csv(Path(directory)/'metrics.csv')
        def n(product, window, sample='pairwise'):
            return int(metrics[(metrics['product']==product) & (metrics.max_abs_time_minutes==window)
                               & (metrics['sample']==sample) & (metrics['subset']=='all_valid')].n.iloc[0])
        self.assertEqual(n('NOAA', 15), 1)
        self.assertEqual(n('NOAA', 30), 2)
        self.assertEqual(n('ERA5_sf', 30), 3)
        self.assertEqual(n('ERA5_sf', 30, 'common_total'), 2)

    def test_saved_scene_end_to_end(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = root/'inputs'
            inputs.mkdir()
            path = inputs/'09078B_earthcare_atms_era5_v001.nc'
            with netCDF4.Dataset(path, 'w') as d:
                d.complete = 1
                d.creation_time_utc = '2026-10-15T00:00:00Z'
                d.manifest_record = json.dumps(dict(frame='09078B', baseline='BC', platforms=['N20']))
                d.processing_digest = 'test'
                d.processing_configuration = '{}'
                def group(name, fields):
                    g = d.createGroup(name)
                    g.createDimension('profile', 3)
                    for name, values in fields.items():
                        if isinstance(values[0], str):
                            v = g.createVariable(name, str, ('profile',))
                            v[:] = np.array(values, dtype=object)
                        else:
                            v = g.createVariable(name, 'f8', ('profile',), fill_value=np.nan)
                            v[:] = values
                            v.units = 'seconds since 1970-01-01 00:00:00 UTC' if 'time' in name or 'interval' in name else 'mm h-1'
                    return g
                times = [1767350400., 1767350401., 1767350402.]
                group('MATCH', dict(earthcare_time=times, status=[0, 0, 0],
                    earthcare_profile_key=['a', 'b', 'c'], signed_time_difference_seconds=[0, 1, 2],
                    absolute_time_difference_seconds=[0, 1, 2], distance_km=[1, 1, 1]))
                group('ACM_CAP_2B', dict(latitude=[1, 2, 3], longitude=[4, 5, 6]))
                group('ATMS', dict(observation_id=['x', 'y', 'z'], SFR_decoded=[0, 1, 2],
                                   SD_code=[0, 1, -17], dqf=[0, 0, 0]))
                group('ERA5', dict(sf_mm_hr=[0, 1, 2], csf_mm_hr=[0, 0, 0], lsf_mm_hr=[0, 1, 2],
                    sampling_status=[0]*3, interval_start_utc=times, interval_end_utc=times,
                    grid_distance_km=[1]*3))
                fixed = d.createGroup('ANALYSIS_FIXED_HEIGHT')
                fixed.createDimension('profile', 3)
                fixed.createDimension('target', 1)
                fixed.audit_json = json.dumps(dict(configuration={'target_heights_m': [1000]}, datum={'verified': True}))
                fixed.createVariable('target_height_agl_m', 'f8', ('target',))[:] = [1000]
                for name, values in dict(snowfall_rate=[0, 1, np.nan], validity_status=[1, 1, 0]).items():
                    v = fixed.createVariable(name, 'f8', ('profile', 'target'), fill_value=np.nan)
                    v[:] = np.array(values)[:, None]
                    v.units = 'mm h-1'
            args = parser().parse_args(['--input-dir', str(inputs), '--output-dir', str(root/'output'),
                                        '--start', '2026-01-02', '--end', '2026-01-02'])
            self.assertEqual(run(args), 0)
            with gzip.open(root/'output/profiles.csv.gz', 'rt') as stream:
                rows = pd.read_csv(stream)
            self.assertEqual(len(rows), 3)
            self.assertEqual(rows.cpr_1000m_sfr_mm_h.iloc[0], 0)
            self.assertTrue(np.isnan(rows.cpr_1000m_sfr_mm_h.iloc[2]))
            self.assertFalse(rows.noaa_quality_eligible.iloc[2])
            metrics = pd.read_csv(root/'output/metrics.csv')
            self.assertTrue((metrics[metrics['subset']=='all_valid'].n == 2).all())
            self.assertTrue(json.loads((root/'output/summary.json').read_text())['complete'])
            args.workers = 2
            args.chunk_rows = 1
            args.output_dir = root/'parallel_output'
            self.assertEqual(run(args), 0)
            pd.testing.assert_frame_equal(pd.read_csv(root/'output/metrics.csv'),
                                          pd.read_csv(root/'parallel_output/metrics.csv'))
            pd.testing.assert_frame_equal(pd.read_csv(root/'output/profiles.csv.gz'),
                                          pd.read_csv(root/'parallel_output/profiles.csv.gz'))


if __name__ == '__main__':
    unittest.main()
