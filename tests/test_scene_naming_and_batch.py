from pathlib import Path
import json
import shutil
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import netCDF4
import numpy as np

from earthcare_snowfall.scene_naming import versioned_path, resolve_scene_path
from earthcare_snowfall.run_earthcare_month import input_plan, run_batch


class NamingTests(unittest.TestCase):
    def test_identity_reuse_and_explicit_versions(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            first=versioned_path(root,'09078B_earthcare_atms_era5','a')
            self.assertEqual(first.name,'09078B_earthcare_atms_era5_v001.nc')
            with netCDF4.Dataset(first,'w') as dataset:
                dataset.processing_digest='a'
            self.assertEqual(versioned_path(root,'09078B_earthcare_atms_era5','a'),first)
            self.assertEqual(versioned_path(root,'09078B_earthcare_atms_era5','b').name,
                             '09078B_earthcare_atms_era5_v002.nc')

    def test_historical_alias_resolution(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            old, target = root / 'old.nc', root / 'new.nc'
            target.touch()
            alias = root / 'aliases.json'
            alias.write_text(json.dumps({'old_to_new': {str(old): str(target)}}))
            with patch('earthcare_snowfall.scene_naming.ALIASES', alias):
                self.assertEqual(resolve_scene_path(old), target)


class BatchTests(unittest.TestCase):
    def fixture(self,root):
        from test_earthcare_atms_pipeline import FileTests
        fixture=FileTests()
        acm=root/'acm'
        tc=root/'tc'
        acm.mkdir()
        tc.mkdir()
        old=acm/'ECA_EXBC_ACM_CAP_2B_20260102T000000Z_20990101T000000Z_09078B.h5'
        newer=acm/'ECA_EXBC_ACM_CAP_2B_20260102T000000Z_20260105T000000Z_09078B.h5'
        fixture.ec_file(old)
        shutil.copyfile(old,newer)
        with netCDF4.Dataset(newer,'a') as dataset:
            dataset.groups['HeaderData'].groups['VariableProductHeader'].groups['MainProductHeader']['processingStartTime'][...]='UTC=2026-01-05T00:00:00'
        fixture.ec_file(tc/'ECA_EXBC_AC__TC__2B_20260102T000000Z_20260103T000000Z_09078B.h5',True)
        return old,newer,acm,tc

    def test_latest_header_selection_not_filename_processing_token(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            old,newer,acm,tc=self.fixture(root)
            plan=input_plan(acm,tc,'2026-01-02','2026-01-02')
            self.assertFalse(plan['errors'])
            self.assertEqual(plan['selected'][0]['acm'],str(newer))
            self.assertEqual(len(plan['selected'][0]['all_acm_versions']),2)
            outside=input_plan(acm,tc,'2026-01-03','2026-01-03')
            self.assertEqual(outside['selected'],[])
            self.assertEqual(len(outside['excluded']),1)

    def test_bad_candidate_does_not_silently_fall_back(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            old,newer,acm,tc=self.fixture(root)
            newer.unlink()
            newer.touch()
            plan=input_plan(acm,tc,'2026-01-02','2026-01-02')
            self.assertEqual(plan['selected'],[])
            self.assertEqual(len(plan['errors']),1)

    def test_small_batch_progress_manifest_era5_and_period_mask(self):
        from earthcare_snowfall.earthcare_atms_pipeline import DEFAULTS,process_scene
        from test_earthcare_atms_pipeline import FileTests
        from test_collocate_era5_snowfall import Era5CollocationTests
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            old,newer,acm,tc=self.fixture(root)
            (root/'noaa').mkdir()
            FileTests().atms_file(root/'noaa/SFR_test.nc')
            Era5CollocationTests().make_file(root/'era5')
            config=dict(DEFAULTS,noaa_dir=str(root/'noaa'),ac_tc_dir=str(tc),era5_dir=str(root/'era5'))
            config_path=root/'config.json'
            config_path.write_text(json.dumps(config))
            args=SimpleNamespace(config=config_path,workers=1,output_dir=root/'outputs',index=None,
                                 input_dir=acm,start='2026-01-02',end='2026-01-02',baseline='BC',plan_only=False)
            self.assertEqual(run_batch(args),0)
            progress=json.loads((args.output_dir/'progress.json').read_text())
            self.assertEqual((progress['done'],progress['total'],progress['phase']),(1,1,'completed'))
            target=next(args.output_dir.glob('*.nc'))
            self.assertEqual(target.name,'09078B_earthcare_atms_era5_v001.nc')
            with netCDF4.Dataset(target) as dataset:
                self.assertIn('ERA5',dataset.groups)
                np.testing.assert_array_equal(dataset.groups['MATCH']['in_analysis_period'][:],[1,1,1,1])
            self.assertEqual(run_batch(args),0)
            progress=json.loads((args.output_dir/'progress.json').read_text())
            self.assertEqual(progress['counts']['skipped_verified'],1)
            narrowed=dict(config,index=str(args.output_dir/'atms_index.sqlite'),output_dir=str(args.output_dir),
                          analysis_period_utc=['2026-01-02T00:00:01+00:00','2026-01-02T00:00:03+00:00'])
            record=process_scene(newer,narrowed)
            self.assertTrue(record['output_filename'].endswith('_v002.nc'))
            with netCDF4.Dataset(record['output_filename']) as dataset:
                np.testing.assert_array_equal(dataset.groups['MATCH']['in_analysis_period'][:],[0,1,1,0])


if __name__=='__main__':
    unittest.main()
