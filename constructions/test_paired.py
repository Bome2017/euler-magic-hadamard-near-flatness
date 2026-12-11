"""Controls for the general paired family API, independent of the order-12 fixture."""
from fractions import Fraction as Q
import unittest

from paired_rotations import paired_family, evaluate, measure, rotation_cs


class PairedTests(unittest.TestCase):
    def setUp(self):
        self.H=[[(-1)**((i & j).bit_count()) for j in range(8)] for i in range(8)]
        self.rows=[(i,i+4) for i in range(4)]
        self.cols=[(0,1),(2,3),(4,5),(6,7)]

    def test_doubled_order_eight(self):
        h,a,b,jets=paired_family(self.H,self.rows,self.cols)
        t=Q(1,10000)
        result=measure(evaluate(h,a,b,t),jets,t,Q(1,10))
        self.assertEqual(result['distinct_squares'],64)
        self.assertEqual(result['nonzero_entries'],64)
        self.assertTrue(result['strict_window'])
        for t in (0,1,-1):
            x=evaluate(h,a,b,t)
            self.assertEqual({z*z for row in x for z in row},{1})

    def test_invalid_tiles_or_colliding_frequencies(self):
        with self.assertRaisesRegex(ValueError,'rank-one'):
            paired_family(self.H,self.rows,self.rows)
        with self.assertRaisesRegex(ValueError,'frequencies'):
            paired_family(self.H,self.rows,self.cols,[1,2,1,2])
        with self.assertRaisesRegex(ValueError,'Fraction'):
            rotation_cs(3,0.125)

    def test_reject_inexact_inputs(self):
        approximate = [[float(entry) for entry in row] for row in self.H]
        with self.assertRaisesRegex(ValueError, 'exact signs'):
            paired_family(approximate, self.rows, self.cols)
        h, a, b, jets = paired_family(self.H, self.rows, self.cols)
        for eps in (0, -1, 0.25):
            with self.assertRaisesRegex(ValueError, 'epsilon'):
                measure(evaluate(h, a, b, 0), jets, 0, eps)


if __name__=='__main__':
    unittest.main()
