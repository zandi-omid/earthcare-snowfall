import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

import numpy as np
import pandas as pd

from earthcare_snowfall.evaluate_atms_fov import aggregation_sql, screen_fovs, update_scores, parser, run
from earthcare_snowfall.report_sfr_metrics import parser as report_parser, run as report_run


class FovTests(unittest.TestCase):
    def profiles(self):
        return pd.DataFrame(dict(
            atms_observation_id=['a','a','a','b','b','a','c'],
            frame=['09001A','09001B','09001B','09001C','09001C','09002A','09001A'],
            baseline=['BC']*7, match_status=[0]*7, in_analysis_period=[1]*7,
            conflict=[0]*7, absolute_dt_seconds=[60,1200,60,60,60,60,60],
            signed_dt_seconds=[60]*7, distance_km=[1]*7,
            validity_status=[1,1,0,1,0,1,1],
            cpr_1000m_sfr_mm_h=[0.,2,np.nan,0,np.nan,3,1],
            selected_height_agl_m=[1000]*7, earthcare_time_seconds=np.arange(7)+1767350400.,
            latitude=[45]*7, longitude=[-80]*7,
            noaa_sfr_mm_h=[1,1,1,0,0,1,.2], noaa_sd=[1,1,1,0,0,1,-17],
            noaa_dqf=[0]*7, noaa_quality_eligible=[1,1,1,1,1,1,0],
            era5_sampling_status=[0]*7, era5_sf_mm_h=[0,2,0,0,0,3,1],
            era5_csf_mm_h=[0]*7, era5_lsf_mm_h=[0,2,0,0,0,3,1]))

    def aggregate(self, profiles, window=60, coverage=.5):
        with sqlite3.connect(':memory:') as con:
            profiles.to_sql('samples',con,index=False)
            result=pd.read_sql_query(aggregation_sql(),con,params=(window*60,25))
        return screen_fovs(result,1,coverage)

    def test_cross_frame_mean_zeros_missing_and_pass_separation(self):
        result=self.aggregate(self.profiles())
        self.assertEqual(len(result),4)
        a=result[(result.atms_observation_id=='a')&(result.cpr_orbit=='09001')].iloc[0]
        self.assertEqual(a.assigned_profile_count,3)
        self.assertEqual(a.valid_profile_count,2)
        self.assertEqual(a.valid_zero_profile_count,1)
        self.assertEqual(a.cpr_mean_1000m_mm_h,1)
        self.assertEqual(a.era5_sf_mean_mm_h,1)
        b=result[result.atms_observation_id=='b'].iloc[0]
        self.assertEqual(b.cpr_mean_1000m_mm_h,0)
        self.assertAlmostEqual(b.valid_profile_fraction,.5)
        self.assertEqual(a.snowy_profile_count_ge_0p1,1)
        self.assertEqual(a.nonsnowy_profile_count_below_0p1,1)
        self.assertEqual(a.snowy_profile_fraction_valid_ge_0p1,.5)
        self.assertAlmostEqual(a.unavailable_profile_fraction,1/3)

    def test_profile_fraction_threshold_edge_missing_and_coverage(self):
        profiles=self.profiles().iloc[:3].copy()
        profiles.cpr_1000m_sfr_mm_h=[0,.1,np.nan]
        result=self.aggregate(profiles,60,.9)
        row=result.iloc[0]
        self.assertEqual(row.snowy_profile_fraction_valid_ge_0p1,.5)
        self.assertEqual(row.nonsnowy_profile_fraction_valid_below_0p1,.5)
        self.assertTrue(np.isnan(row.cpr_mean_1000m_mm_h))
        profiles.validity_status=0
        row=self.aggregate(profiles).iloc[0]
        self.assertEqual(row.snowy_profile_count_ge_0p1,0)
        self.assertEqual(row.nonsnowy_profile_count_below_0p1,0)
        self.assertTrue(np.isnan(row.snowy_profile_fraction_valid_ge_0p1))
        self.assertTrue(np.isnan(row.nonsnowy_profile_fraction_valid_below_0p1))
        self.assertEqual(row.unavailable_profile_fraction,1)

    def test_time_filter_precedes_averaging_and_coverage(self):
        result=self.aggregate(self.profiles(),15)
        a=result[(result.atms_observation_id=='a')&(result.cpr_orbit=='09001')].iloc[0]
        self.assertEqual(a.assigned_profile_count,2)
        self.assertEqual(a.cpr_mean_1000m_mm_h,0)
        stricter=self.aggregate(self.profiles(),60,.8)
        a=stricter[(stricter.atms_observation_id=='a')&(stricter.cpr_orbit=='09001')].iloc[0]
        self.assertTrue(np.isnan(a.cpr_mean_1000m_mm_h))
        self.assertEqual(a.cpr_available_mean_mm_h,1)

    def test_threshold_after_averaging(self):
        profiles=self.profiles().iloc[:2].copy()
        profiles.cpr_1000m_sfr_mm_h=[0,.15]
        profiles.noaa_sfr_mm_h=.1
        result=self.aggregate(profiles)
        scores={}
        update_scores(scores,result,60,[.01,.1])
        low=scores[(.01,'NOAA',60,'pairwise','all_valid')].result()
        high=scores[(.1,'NOAA',60,'pairwise','all_valid')].result()
        self.assertEqual(low['hits'],1)
        self.assertEqual(high['false_alarms'],1)

    def test_both_snow_is_strict_and_pairwise(self):
        table=pd.DataFrame(dict(cpr_mean_1000m_mm_h=[0,.01,.02,.03,.04,.05],
              noaa_sfr_mm_h=[1,1,.01,.02,.03,.04],noaa_quality_eligible=[1,1,1,1,0,1],
              era5_sf_mean_mm_h=[1,1,.02,.01,.02,np.nan],
              era5_csf_mean_mm_h=[0]*6,era5_lsf_mean_mm_h=[0]*6))
        scores={}
        update_scores(scores,table,60,[.01])
        noaa=scores[(.01,'NOAA',60,'pairwise','both_snow')].result()
        era5=scores[(.01,'ERA5_sf',60,'pairwise','both_snow')].result()
        self.assertEqual(noaa['n'],2)
        self.assertAlmostEqual(noaa['reference_mean_mm_h'],.04)
        self.assertEqual(era5['n'],2)
        self.assertAlmostEqual(era5['reference_mean_mm_h'],.03)
        self.assertNotIn((.01,'NOAA',60,'common_total','both_snow'),scores)

    def test_inconsistent_noaa_values_and_incomplete_era5(self):
        profiles=self.profiles()
        profiles.loc[1,'noaa_sfr_mm_h']=4
        result=self.aggregate(profiles)
        a=result[(result.atms_observation_id=='a')&(result.cpr_orbit=='09001')].iloc[0]
        self.assertFalse(a.source_values_consistent)
        self.assertTrue(np.isnan(a.cpr_mean_1000m_mm_h))
        profiles=self.profiles()
        profiles.loc[1,'era5_sf_mm_h']=np.nan
        result=self.aggregate(profiles)
        a=result[(result.atms_observation_id=='a')&(result.cpr_orbit=='09001')].iloc[0]
        self.assertEqual(a.cpr_mean_1000m_mm_h,1)
        self.assertTrue(np.isnan(a.era5_sf_mean_mm_h))

    def test_all_null_orbit_aggregates_remain_numeric_missing(self):
        profiles=self.profiles()
        profiles.validity_status=0
        profiles.cpr_1000m_sfr_mm_h=np.nan
        for column in ('noaa_sfr_mm_h','noaa_sd','noaa_dqf','noaa_quality_eligible'):
            profiles[column]=None
        result=self.aggregate(profiles)
        self.assertFalse(np.isfinite(result.cpr_mean_1000m_mm_h).any())
        self.assertTrue((result.cpr_validity_reason=='no_valid_cpr').all())
        self.assertTrue((result.valid_profile_count==0).all())
        self.assertTrue(result.snowy_profile_fraction_valid_ge_0p1.isna().all())
        for name in ('sf','csf','lsf'):
            self.assertTrue(result['era5_'+name+'_mean_mm_h'].isna().all())
        scores={}
        update_scores(scores,result,60,[.01,.1])
        self.assertTrue(all(score.result()['n']==0 for score in scores.values()))

    def test_end_to_end_report_and_readonly_source(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            source=root/'profiles'
            source.mkdir()
            db=source/'profiles.sqlite'
            with sqlite3.connect(db) as con:
                self.profiles().to_sql('samples',con,index=False)
            original=db.read_bytes()
            (source/'summary.json').write_text(json.dumps(dict(complete=True,configuration=dict(
                time_windows=[15,30,60],max_distance_km=25))))
            args=parser().parse_args(['--input-dir',str(source),'--output-dir',str(root/'fov'),
                                      '--chunk-rows','1'])
            self.assertEqual(run(args),0)
            self.assertEqual(original,db.read_bytes())
            table=pd.read_csv(root/'fov/fov_samples.csv.gz')
            self.assertEqual(len(table),12)
            metrics=pd.read_csv(root/'fov/threshold_0p1/metrics.csv')
            selected=metrics[(metrics['product']=='NOAA')&(metrics['sample']=='pairwise')
                             &(metrics['subset']=='all_valid')&(metrics.max_abs_time_minutes==60)]
            self.assertEqual(int(selected.n.iloc[0]),3)
            # Existing report writer recognizes FOV/pass counts, not profile weighting.
            report_args=report_parser().parse_args(['--input-dir',str(root/'fov/threshold_0p1')])
            self.assertEqual(report_run(report_args),0)
            text=(root/'fov/threshold_0p1/reports/common_total_all_valid/report.md').read_text()
            self.assertIn('ATMS FOV / CPR-pass encounter',text)
            args.output_dir=root/'too_wide'
            args.time_windows=[120]
            with self.assertRaisesRegex(ValueError,'exceed stored'):
                run(args)

    def test_parallel_matches_serial_with_interleaved_orbits(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            source=root/'profiles'
            source.mkdir()
            profiles=self.profiles()
            missing=profiles.iloc[:2].copy()
            missing.frame='09003A'
            missing.validity_status=0
            missing.cpr_1000m_sfr_mm_h=np.nan
            profiles=pd.concat([profiles,missing],ignore_index=True)
            with sqlite3.connect(source/'profiles.sqlite') as connection:
                profiles.to_sql('samples',connection,index=False)
            original=(source/'profiles.sqlite').read_bytes()
            (source/'summary.json').write_text(json.dumps(dict(complete=True,configuration=dict(
                time_windows=[15,30,60],max_distance_km=25))))
            for workers in (1,2):
                args=parser().parse_args(['--input-dir',str(source),'--output-dir',str(root/str(workers)),
                                          '--workers',str(workers)])
                self.assertEqual(run(args),0)
            keys=['max_abs_time_minutes','atms_observation_id','baseline','cpr_orbit']
            tables=[pd.read_csv(root/str(w)/'fov_samples.csv.gz').sort_values(keys).reset_index(drop=True)
                    for w in (1,2)]
            pd.testing.assert_frame_equal(*tables)
            for threshold in ('0p01','0p1'):
                metrics=[pd.read_csv(root/str(w)/('threshold_'+threshold)/'metrics.csv') for w in (1,2)]
                pd.testing.assert_frame_equal(*metrics,atol=1e-12,rtol=1e-12)
            self.assertEqual(original,(source/'profiles.sqlite').read_bytes())


if __name__=='__main__':
    unittest.main()
