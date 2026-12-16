"""Checks of archived data and deliberately damaged graph certificates."""
from pathlib import Path
import unittest
from fractions import Fraction
import csv
from verify_network import ExactGraph, read, verify, TOL

ROOT = Path(__file__).resolve().parent


class NetworkCertificateTests(unittest.TestCase):
    def setUp(self):
        self.doc = read(ROOT/'proofs/grid_0064_1.json.gz')

    def test_exact_energy_independent(self):
        doc = self.doc
        h,t = [[Fraction(x) for x in v] for v in doc['pn'][-1]]
        a,d,b,j,e = [[Fraction(x) for x in doc[key]] for key in 'adbje']
        exact = sum(A/2*(H**4+6*H**2*T**2+T**4) + D*(H**2+T**2) - 2*B*T - J*H**2
                    for A,D,B,J,H,T in zip(a,d,b,j,h,t))
        exact -= 2*sum(W*h[i]*h[k] for (i,k),W in zip(doc['edges'],e))
        value, lower, _ = ExactGraph(doc).evaluate(doc['pn'][-1], True)
        self.assertEqual(value,exact)
        self.assertTrue(0 <= value-lower <= TOL)

    def test_corrupted_sign_cycle(self):
        self.doc['e'][0] *= -1
        with self.assertRaisesRegex(ValueError, 'unbalanced'):
            verify(self.doc)

    def test_wrong_start(self):
        self.doc['pn'][0][0][0] += 0.1
        with self.assertRaisesRegex(ValueError, 'unequal start'):
            verify(self.doc)

    def test_false_endpoint(self):
        self.doc['pn'][-1][1][0] += 1
        with self.assertRaisesRegex(ValueError, 'insufficient global bound'):
            verify(self.doc)

    def test_summary(self):
        with (ROOT/'graphs.csv').open() as fp:
            rows = list(csv.DictReader(fp))
        self.assertEqual(len(rows),36)
        self.assertEqual(sum(int(row['window']) for row in rows),27)
        self.assertEqual(sum(int(row['negative_edges'])>0 for row in rows),18)
        for row in rows:
            self.assertLess(int(row['pn_first']),int(row['dca_first']))
            self.assertEqual(row['dca_first'],row['strict_objective'])
            self.assertEqual(row['dca_first'],row['strict_means'])
            self.assertLess(Fraction(row['gap_upper']), TOL)


if __name__ == '__main__':
    unittest.main()
