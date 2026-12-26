"""Known-answer checks for comparison metrics and interval conventions."""
import unittest
import tempfile
import h5py
import numpy as np
from scipy import sparse
from biology_metrics import effect, locus_values, normalize, positions
from zhao_cis_pairs import peak_distance
from prepare_native_designs import feature_mapping

class Metrics(unittest.TestCase):
    def test_feature_mapping_preserves_unique_symbols(self):
        with tempfile.TemporaryFile() as tmp, h5py.File(tmp, 'w') as f:
            var = f.create_group('var')
            var.create_dataset('_index', data=np.array(['A', 'A-1', 'B'], dtype='S'))
            var.create_dataset('gene_ids', data=np.array(['ENS1', 'ENS2', 'ENS3'], dtype='S'))
            self.assertEqual(feature_mapping(var), {'ENS1': 'A', 'ENS2': 'A-1', 'ENS3': 'B'})
            var['gene_ids'][1] = b'ENS1'
            with self.assertRaises(AssertionError): feature_mapping(var)
    def test_auc_ties_and_direction(self):
        target=np.array([True,True,False,False])
        self.assertEqual(effect([2,2,1,1],target,~target)['signed_auc'],1)
        self.assertEqual(effect([1,1,2,2],target,~target)['signed_auc'],-1)
        self.assertEqual(effect([1,1,1,1],target,~target)['signed_auc'],0)
        self.assertIsNone(effect([1,2,3,4],np.zeros(4,bool),target)['signed_auc'])
    def test_zero_depth_and_library_size(self):
        x=sparse.csr_matrix([[0,0],[1,3],[2,6]])
        y=normalize(x).toarray()
        np.testing.assert_array_equal(y[0],[0,0])
        np.testing.assert_array_equal(y[1],y[2])
        np.testing.assert_allclose(y[1],np.log1p([2500,7500]))
    def test_half_open_locus(self):
        x=sparse.csr_matrix([[3,5,2]])
        scores,n=locus_values(['chr1:0-10','chr1:10-20','chr1:20-30'],x,{'G':[('chr1',10,20)]})
        self.assertEqual(n['G'],1)
        self.assertAlmostEqual(scores['G'][0],np.log1p(5000))
    def test_alignment_must_be_total_and_unique(self):
        np.testing.assert_array_equal(positions(['b','a'],['a','b']),[1,0])
        with self.assertRaises(AssertionError): positions(['b','b'],['b'])
        with self.assertRaises(AssertionError): positions(['b'],['a'])
    def test_cis_coordinates_use_covered_bases(self):
        self.assertEqual(peak_distance(100,200,101),0)
        self.assertEqual(peak_distance(100,200,200),0)
        self.assertEqual(peak_distance(100,200,201),1)
        self.assertEqual(peak_distance(100,200,100),1)
        self.assertEqual(peak_distance(100,200,1000200),1000000)
        with self.assertRaises(ValueError): peak_distance(100,100,100)

if __name__=='__main__': unittest.main()
