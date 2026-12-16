"""Negative controls for arithmetic replay."""
import json
from pathlib import Path
import unittest
from model import model, value, gram_bound, partition_bound, Q, TOL


class TestScale(unittest.TestCase):
    def setUp(self):
        self.row=json.loads(Path('records.json').read_text())[0]
        self.pair=model(self.row['n'],self.row['j'])

    def test_constant_and_gap(self):
        hi=value(self.pair,list(map(Q,self.row['point'])))
        l=gram_bound(self.pair,self.row['proof'])
        b=partition_bound(self.pair,self.row['leaves'])
        self.assertTrue(0<min(b,l)<=max(b,l)<=hi and hi-min(b,l)<=TOL)

    def test_missing_leaf(self):
        with self.assertRaises(AssertionError):
            partition_bound(self.pair,self.row['leaves'][1:])

    def test_modified_diagonal(self):
        p=self.row['proof']
        p['gram'][1][0][0]+=1
        with self.assertRaises(AssertionError):
            gram_bound(self.pair,p)

    def test_negative_pivot(self):
        p=self.row['proof']
        p['gram'][0][0][0]=-1
        with self.assertRaises(AssertionError):
            gram_bound(self.pair,p)


if __name__=='__main__':
    unittest.main()
