"""Integrity checks for the tiny branch-and-bound partitions."""
import json
from pathlib import Path
from fractions import Fraction
import unittest
try:
    from .replay_boxes import verify
except ImportError:
    from replay_boxes import verify


def record():
    return json.loads(Path(__file__).with_name('certificates.json').read_text())[0]


class BoxTest(unittest.TestCase):
    def test_exact(self):
        self.assertLessEqual(verify(record()),Fraction(1,10**6))

    def test_missing_leaf(self):
        obj=record()
        obj['leaves'].pop()
        obj['nodes']-=2
        with self.assertRaises(ValueError):
            verify(obj)

    def test_invalid_price(self):
        obj=record()
        obj['w'][0]='0'
        with self.assertRaises(ValueError):
            verify(obj)

    def test_false_incumbent(self):
        obj=record()
        obj['h'][0]='0'
        with self.assertRaises(ValueError):
            verify(obj)

    def test_false_lower_bound(self):
        obj=record()
        obj['lower']=obj['upper']
        obj['gap']='0'
        with self.assertRaises(ValueError):
            verify(obj)


if __name__=='__main__':
    unittest.main()
