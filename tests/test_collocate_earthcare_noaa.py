import unittest

import numpy as np
import pandas as pd

from earthcare_snowfall.collocate_earthcare_noaa import collocate, scene_sfr_metrics, summary_text


class EmptyMatchTests(unittest.TestCase):
    def test_no_matches_preserve_schema_and_report_missing_mean(self):
        earthcare = pd.DataFrame({
            "earthcare_file": ["test.h5"],
            "earthcare_profile": [0],
            "earthcare_time": [pd.Timestamp("2026-01-02")],
            "earthcare_latitude": [0.0],
            "earthcare_longitude": [0.0],
            "earthcare_quality_status": [0],
        })
        noaa = pd.DataFrame({
            "noaa_file": ["test.nc"], "noaa_scanline": [0], "noaa_fov": [0],
            "noaa_time": [pd.Timestamp("2026-01-02")],
            "noaa_latitude": [60.0], "noaa_longitude": [0.0],
            "noaa_dqf": [0], "noaa_sd": [1], "noaa_sfr": [0.5],
            "noaa_cross_spacing_km": [10.0], "noaa_along_spacing_km": [10.0],
        })
        for source in (noaa, noaa.iloc[:0]):
            with self.subTest(empty_noaa=source.empty):
                candidates, best = collocate(earthcare, source, 25, 30)
                self.assertTrue(candidates.empty)
                self.assertIn("noaa_dqf", candidates.columns)
                self.assertEqual(len(best), 1)
                self.assertFalse(best["matched"].any())
                self.assertTrue(best["noaa_dqf"].isna().all())
                metrics = scene_sfr_metrics(best)
                self.assertEqual(metrics["unique_matched_footprints"], 0)
                self.assertTrue(np.isnan(metrics["mean_sfr_mm_h"]))
                report = summary_text(earthcare, source, candidates, best, 25, 30, 0.1)
                self.assertIn("Scene accepted for plotting: False", report)


if __name__ == "__main__":
    unittest.main()
