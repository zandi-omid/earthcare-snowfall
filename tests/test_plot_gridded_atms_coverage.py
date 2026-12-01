import unittest
from unittest.mock import patch
import numpy as np
from matplotlib.collections import QuadMesh
from matplotlib.colors import BoundaryNorm
from earthcare_snowfall.plot_gridded_atms_coverage import grid_counts,plot_grid


class GridTests(unittest.TestCase):
    def test_color_scale_is_continuous_and_zero_cells_stay_masked(self):
        def check(figure,*args,**kwargs):
            figure.canvas.draw()
            image=next(item for item in figure.axes[0].collections if isinstance(item,QuadMesh))
            self.assertNotIsInstance(image.norm,BoundaryNorm)
            self.assertEqual((image.norm.vmin,image.norm.vmax),(1,38))
            self.assertEqual(image.cmap.N,256)
            self.assertEqual(np.ma.getmaskarray(image.get_array()).sum(),1)
            self.assertIsNone(image.colorbar.boundaries)
        with patch('matplotlib.figure.Figure.savefig',autospec=True,side_effect=check):
            plot_grid(np.array([[0,10],[20,38]]),np.array([-1,0,1]),np.array([-1,0,1]),'.')

    def test_dateline_poles_edges_and_conservation(self):
        counts,lat,lon=grid_counts([-90,90,0,0,0,.9],[180,-180,-180,180,0,.9])
        self.assertEqual(counts.shape,(180,360))
        self.assertEqual(counts.sum(),6)
        self.assertEqual(counts[0,0],1)
        self.assertEqual(counts[-1,0],1)
        self.assertEqual(counts[90,0],2)
        self.assertEqual(counts[90,180],2)
        self.assertEqual((counts>0).sum(),4)

    def test_invalid_coordinates_and_resolution_rejected(self):
        for lat,lon,resolution in [([91],[0],1),([0],[181],1),([np.nan],[0],1),
                                   ([0],[0],7),([0],[0],0),([0],[0],np.nan)]:
            with self.assertRaises(ValueError):
                grid_counts(lat,lon,resolution)

    def test_configurable_grid(self):
        counts,lat,lon=grid_counts([0,1.9],[0,1.9],2)
        self.assertEqual(counts.shape,(90,180))
        self.assertEqual(counts.max(),2)


if __name__=='__main__':
    unittest.main()
