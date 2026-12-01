import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import netCDF4
import numpy as np

from earthcare_snowfall.plot_earthcare_atms_scene import (sfr_color_limits,display_sfr,SFR_FLOOR,log_sfr,
                                     plot_sfr_comparison,collocation_time_heading,
                                     sfr_display_status,DISPLAY_STATUSES)
from earthcare_snowfall.plot_earthcare_atms_scene import (profile_limits, matched_profile_mask,
                                     collocation_segments,draw_collocation_shading)
from earthcare_snowfall.plot_saved_earthcare_scene import select_scene, select_scenes, cpr_scene_summary


class PlotTests(unittest.TestCase):
    def test_segment_boundaries_split_gaps_and_orbits_not_granules(self):
        segments=collocation_segments([True,True,False,True,True,True],
                                     ['N20 orbit 1','N20 orbit 1',None,'N20 orbit 1','N20 orbit 2','N20 orbit 2'])
        self.assertEqual(segments,[dict(start_profile=0,end_profile=1,atms_orbit='N20 orbit 1'),
                                   dict(start_profile=3,end_profile=3,atms_orbit='N20 orbit 1'),
                                   dict(start_profile=4,end_profile=5,atms_orbit='N20 orbit 2')])
        self.assertEqual(collocation_segments([False,False]),[])
        self.assertEqual(collocation_segments([False,True,True]),
                         [dict(start_profile=1,end_profile=2,atms_orbit=None)])

    def test_shading_covers_only_matched_profiles_without_boundary_lines(self):
        import matplotlib.pyplot as plt
        fig,(axis,strip)=plt.subplots(2,1)
        try:
            draw_collocation_shading(axis,collocation_segments([False,True,False,True]))
            self.assertEqual(len(axis.patches),2)
            for patch,left,right in zip(axis.patches,[.5,2.5],[1.5,3.5]):
                bounds=patch.get_path().get_extents(patch.get_transform())
                data=axis.transData.inverted().transform([[bounds.xmin,bounds.ymin],[bounds.xmax,bounds.ymax]])
                np.testing.assert_allclose(data[:,0],[left,right])
                self.assertEqual(patch.get_linewidth(),0)
                self.assertEqual(patch.get_zorder(),0)
            self.assertEqual(len(axis.collections),0)
            self.assertEqual(len(axis.lines),0)
            self.assertEqual(len(strip.patches),0)
        finally:
            plt.close(fig)

    def test_zoom_preserves_native_indices_and_internal_gaps(self):
        mask=np.array([False,False,True,False,True,False])
        self.assertEqual(profile_limits(mask),(1.5,4.5))
        self.assertEqual(profile_limits(mask,True),(-.5,5.5))
        self.assertEqual(profile_limits([False,True,False]),(.5,1.5))
        with self.assertRaises(ValueError):
            profile_limits([False,False])
        self.assertEqual(profile_limits([False,False],True),(-.5,1.5))

    def test_zoom_respects_analysis_period(self):
        with tempfile.TemporaryDirectory() as directory:
            with netCDF4.Dataset(Path(directory)/'mask.nc','w') as dataset:
                match=dataset.createGroup('MATCH')
                match.createDimension('profile',4)
                match.createVariable('status','i1',('profile',))[:]=[0,0,1,0]
                match.createVariable('in_analysis_period','i1',('profile',))[:]=[0,1,1,1]
                np.testing.assert_array_equal(matched_profile_mask(dataset),[False,True,False,True])
    def test_cpr_scene_mean_includes_zero_but_not_missing_unmatched_or_outside(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'scene.nc'
            with netCDF4.Dataset(path,'w') as dataset:
                match=dataset.createGroup('MATCH')
                match.createDimension('profile',5)
                match.createVariable('status','i1',('profile',))[:]=[0,0,0,2,0]
                match.createVariable('in_analysis_period','i1',('profile',))[:]=[1,1,1,1,0]
            with patch('earthcare_snowfall.plot_saved_earthcare_scene.fixed_height_rates',return_value=(
                    np.array([1000]),np.array([[0],[.2],[np.nan],[10],[20]]),{})):
                result=cpr_scene_summary(path)
            self.assertAlmostEqual(result['mean_cpr_1000m_mm_h'],.1)
            self.assertEqual(result['matched_profiles'],3)
            self.assertEqual(result['valid_cpr_profiles'],2)
            self.assertEqual(result['valid_zero_profiles'],1)

    def test_random_threshold_is_strict_and_count_is_unique(self):
        with tempfile.TemporaryDirectory() as directory:
            for frame in ('09078B','09080F','09079C'):
                with netCDF4.Dataset(Path(directory)/(frame+'.nc'),'w') as dataset:
                    dataset.complete=1
                    dataset.classification_extension_complete=1
                    dataset.matched_profiles=10
                    dataset.manifest_record=json.dumps(dict(frame=frame))
                    dataset.createGroup('ANALYSIS_CLASSIFICATION')
            def summary(path,fixed_height_file):
                return dict(mean_cpr_1000m_mm_h={'09078B':.1,'09080F':.2,'09079C':.3}[path.stem],
                            valid_cpr_profiles=8,matched_profiles=10)
            with patch('earthcare_snowfall.plot_saved_earthcare_scene.cpr_scene_summary',side_effect=summary):
                selected=select_scenes(directory,seed=2,count=2,min_cpr_mean=.1)
                self.assertEqual({row[0] for row in selected},{'09080F','09079C'})
                with self.assertRaises(ValueError):
                    select_scenes(directory,seed=2,count=3,min_cpr_mean=.1)

    def test_status_strip_preserves_zero_missing_threshold_and_unmatched(self):
        values=np.array([.01,.009,0,np.nan,-1,.2])
        original=values.copy()
        np.testing.assert_array_equal(sfr_display_status(values,[0,0,0,0,0,2]),[0,1,2,3,3,4])
        np.testing.assert_array_equal(values,original)

    def test_map_time_heading_uses_only_finite_matched_differences(self):
        with tempfile.TemporaryDirectory() as directory:
            with netCDF4.Dataset(Path(directory)/'times.nc','w') as dataset:
                group=dataset.createGroup('MATCH')
                group.createDimension('profile',4)
                status=group.createVariable('status','i1',('profile',))
                status[:]=[0,0,2,0]
                dt=group.createVariable('absolute_time_difference_seconds','f8',('profile',),fill_value=np.nan)
                dt.units='s'
                dt[:]=[900,1800,7200,np.nan]
                self.assertEqual(collocation_time_heading(group,{'max_abs_time_difference_minutes':60}),
                                 'Max matched |dt|: 30.0 min; allowed: +/-60 min')
                status[:]=2
                self.assertEqual(collocation_time_heading(group,{}),'No matched profiles')
                dt.units='minutes'
                with self.assertRaises(ValueError):
                    collocation_time_heading(group,{})

    def test_log_display_keeps_missing_zero_and_unmatched_as_gaps(self):
        source=np.array([0,.005,.01,.2,np.nan,3])
        plotted=log_sfr(source,np.array([0,0,0,0,0,2]))
        np.testing.assert_array_equal(plotted,[np.nan,np.nan,.01,.2,np.nan,np.nan])
        np.testing.assert_array_equal(source,[0,.005,.01,.2,np.nan,3])

    def test_fixed_height_comparison_uses_log_axis_and_clear_legend(self):
        from test_earthcare_fixed_height import FixedHeightTests
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'scene.nc'
            FixedHeightTests().scene(path)
            with netCDF4.Dataset(path,'a') as dataset:
                match=dataset.createGroup('MATCH')
                match.createDimension('profile',7)
                v=match.createVariable('status','i1',('profile',))
                v[:]=[0,0,0,0,0,0,2]
                atms=dataset.createGroup('ATMS')
                atms.createDimension('profile',7)
                v=atms.createVariable('SFR_decoded','f8',('profile',))
                v[:]=[.1,0,.005,.2,.3,.4,1]
            original=path.read_bytes()
            def check_figure(figure,*args,**kwargs):
                axis=figure.axes[0]
                self.assertEqual(len(figure.axes),3)
                self.assertEqual(axis.get_yscale(),'log')
                self.assertEqual([text.get_text() for text in axis.get_legend().get_texts()],
                                 ['ATMS SFR','CPR 500 m AGL','CPR 1000 m AGL',
                                  'CPR column mean','CPR mean 0-1000 m AGL'])
                self.assertTrue(all(line.get_linewidth()>=1.5 for line in axis.lines))
                self.assertEqual([line.get_label() for line in axis.lines],
                                 ['ATMS SFR','CPR 500 m AGL','CPR 1000 m AGL',
                                  'CPR column mean','CPR mean 0-1000 m AGL'])
                self.assertTrue(all(np.isnan(line.get_ydata()[-1]) for line in axis.lines))
                self.assertTrue(np.isnan(axis.lines[1].get_ydata()[1]))
                self.assertEqual(axis.lines[2].get_ydata()[0],3.6)
                strip=figure.axes[1]
                codes=np.asarray(strip.images[0].get_array())
                self.assertEqual(codes.shape,(5,7))
                np.testing.assert_array_equal(codes[0,:3],[0,2,1])
                self.assertEqual(codes[1,0],3)
                self.assertEqual(codes[1,1],2)
                self.assertTrue((codes[:,-1]==4).all())
                self.assertEqual(strip.get_xlim(),axis.get_xlim())
                self.assertEqual(axis.get_xlim(),(-.5,5.5))
                self.assertEqual([label.get_text() for label in figure.axes[2].get_legend().get_texts()],
                                 [label for label,color in DISPLAY_STATUSES])
            with netCDF4.Dataset(path) as dataset,patch('matplotlib.figure.Figure.savefig',autospec=True,side_effect=check_figure):
                plot_sfr_comparison(dataset,path,Path(folder)/'plots')
            self.assertEqual(original,path.read_bytes())
            with netCDF4.Dataset(path,'a') as dataset:
                group=dataset.createGroup('ERA5')
                group.createDimension('profile',7)
                group.audit_json='{}'
                variable=group.createVariable('sf_mm_hr','f8',('profile',))
                variable.units='mm h-1'
                variable[:]=[.2,0,.005,np.nan,.1,.3,.4]
            def check_era5(figure,*args,**kwargs):
                axis=figure.axes[0]
                self.assertEqual(axis.lines[-1].get_label(),'ERA5 total (hourly mean)')
                self.assertTrue(np.isnan(axis.lines[-1].get_ydata()[-1]))
                codes=np.asarray(figure.axes[1].images[0].get_array())
                self.assertEqual(codes.shape,(6,7))
                np.testing.assert_array_equal(codes[-1,:4],[0,2,1,3])
            with netCDF4.Dataset(path) as dataset,patch('matplotlib.figure.Figure.savefig',autospec=True,side_effect=check_era5):
                plot_sfr_comparison(dataset,path,Path(folder)/'plots_era5')

    def test_scene_maximum_and_cap(self):
        self.assertEqual(sfr_color_limits([0,.2,.87,np.nan]),(.87,'neither',.87))
        self.assertEqual(sfr_color_limits([0,10]),(10,'neither',10))
        self.assertEqual(sfr_color_limits([0,12]),(10,'max',12))
        self.assertEqual(sfr_color_limits([0,12],5),(5,'max',12))
        self.assertEqual(sfr_color_limits([np.nan,-999])[1: ],('neither',0))
        with self.assertRaises(ValueError):
            sfr_color_limits([1],0)
        with self.assertRaises(ValueError):
            sfr_color_limits([1],0.01)

    def test_subthreshold_display_preserves_missing_and_original(self):
        values=np.array([0,.005,.01,.2,np.nan])
        plotted=display_sfr(values)
        np.testing.assert_array_equal(plotted[:4],[0,0,.01,.2])
        self.assertTrue(np.isnan(plotted[-1]))
        self.assertEqual(values[1],.005)
        self.assertEqual(SFR_FLOOR,.01)
        self.assertGreater(sfr_color_limits([0,np.nan])[0],SFR_FLOOR)

    def test_random_frame_latest_and_incomplete_selection(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            for frame,version,integrated,matched,complete in (
                ('09078B','old',0,4,1),('09078B','new',1,4,1),
                ('09080F','new',1,0,1),('09079C','bad',1,4,0)):
                path=root/f'COIN_{frame}_{version}.nc'
                with netCDF4.Dataset(path,'w') as ds:
                    ds.complete=complete
                    ds.classification_extension_complete=complete
                    ds.analysis_classification_complete=integrated
                    ds.matched_profiles=matched
                    ds.manifest_record=json.dumps(dict(frame=frame))
                    ds.createGroup('ANALYSIS_CLASSIFICATION')
            frame,path=select_scene(root,seed=1)
            self.assertEqual(frame,'09078B')
            self.assertEqual(path.name,'COIN_09078B_new.nc')
            self.assertEqual(select_scene(root,'09080F')[0],'09080F')
            with self.assertRaises(ValueError):
                select_scene(root,'09079C')


if __name__=='__main__':
    unittest.main()
