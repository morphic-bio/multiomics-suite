import importlib.util
from pathlib import Path
import tempfile
import unittest

from scipy import sparse
from scipy.io import mmwrite

spec = importlib.util.spec_from_file_location('full_mex', Path(__file__).parents[1]/'scripts/compare_full_mex.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class FullMexComparisonTests(unittest.TestCase):
    def write(self, root, features, barcodes, matrix):
        root.mkdir()
        (root/'features.tsv').write_text('\n'.join(features)+'\n')
        (root/'barcodes.tsv').write_text('\n'.join(barcodes)+'\n')
        mmwrite(root/'matrix.mtx', sparse.coo_matrix(matrix))
        return root

    def test_reordered_axes_are_equal(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            a=self.write(root/'a', ['g1','g2'], ['b1','b2'], [[1,2],[0,3]])
            b=self.write(root/'b', ['g2','g1'], ['b2','b1'], [[3,0],[2,1]])
            result=module.compare(a,b)
            self.assertTrue(result['counts_equal'])
            self.assertEqual(result['count_weighted_jaccard'],1)

    def test_lost_and_gained_molecules_and_cells(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            a=self.write(root/'a', ['g1'], ['b1','b2'], [[2,3]])
            b=self.write(root/'b', ['g1'], ['b2','b3'], [[4,1]])
            result=module.compare(a,b)
            self.assertEqual(result['l1'],4)
            self.assertEqual(result['changed_coordinates'],3)
            self.assertAlmostEqual(result['barcode_jaccard'],1/3)
            self.assertAlmostEqual(result['count_weighted_jaccard'],3/7)

    def test_duplicate_ids_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            a=self.write(root/'a', ['g1','g1'], ['b1'], [[1],[2]])
            with self.assertRaisesRegex(ValueError,'Duplicate axis IDs'):
                module.load(a)

    def test_process_features_txt_axes(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            a=self.write(root/'a', ['ADT1','ADT2'], ['b1'], [[1],[2]])
            b=self.write(root/'b', ['ADT1','ADT2'], ['b1'], [[1],[2]])
            for directory in [a,b]:
                (directory/'features.tsv').rename(directory/'features.txt')
                (directory/'barcodes.tsv').rename(directory/'barcodes.txt')
            result=module.compare(a,b)
            self.assertTrue(result['counts_equal'])
            self.assertEqual(result['before_sum'],3)

    def test_fixed_cell_set_excludes_background_and_keeps_missing_cells(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            a=self.write(root/'a', ['g1'], ['b1','b2','background'], [[2,3,100]])
            b=self.write(root/'b', ['g1'], ['background','b1'], [[900,2]])
            result=module.compare(a,b,{'b1','b2'})
            self.assertEqual(result['before_sum'],5)
            self.assertEqual(result['after_sum'],2)
            self.assertEqual(result['l1'],3)
            self.assertEqual(result['lost_barcodes'],1)


if __name__ == '__main__':
    unittest.main()
