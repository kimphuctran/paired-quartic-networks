"""Small checks for the illustrative dense envelope solver."""
import unittest
from fractions import Fraction as Q
import numpy as np
try:
    from .envelope import transition, solve, terms, two_site, rescue, crossover
except ImportError:
    from envelope import transition, solve, terms, two_site, rescue, crossover


class EnvelopeTest(unittest.TestCase):
    def test_transition(self):
        a = np.array([1.,0.9,1.3,1.7])
        d = np.array([1.,0.7,1.2,0.5])
        b = np.array([2.,0.02,1.2,2.1])
        q,th = transition(a,d,b)
        v = terms(a,d,b,np.sqrt(q))[0]
        zero = terms(a,d,b,np.zeros(4))[0]
        np.testing.assert_allclose(v-zero,q*th,atol=1.e-13)
        self.assertEqual(q[1],0.)
        self.assertTrue(np.all(q[[0,2,3]]>0))

    def test_zero_and_contact(self):
        a,d,b,J = two_site(.5)
        v = np.ones(2)
        q,t = transition(a,d,b)
        W = np.array([[0,.1],[.1,0]])
        for offset,expected in [(-.1,'zero'),(0,'spectral_boundary'),(.1,'contact')]:
            ans=solve(a,d,b,W+np.diag(t-.1+offset))
            self.assertEqual(ans['diagnostic'],expected)
            self.assertLess(ans['residual'],2.e-13)
            self.assertAlmostEqual(ans['relaxation'],ans['feasible_at_relaxed_h'])

    def test_switch(self):
        j = crossover()
        self.assertTrue(2.79<j<2.8)
        for offset,expected in [(-.01,'gap'),(0,'contact_boundary'),(.01,'contact')]:
            ans=solve(*two_site(j+offset))
            self.assertEqual(ans['diagnostic'],expected)

    def test_rational_gap(self):
        obj=rescue()
        lo,hi = Q(obj['pair_suboptimality_lower']),Q(obj['pair_suboptimality_upper'])
        self.assertLess(Q(35798193330,10**13),lo)
        self.assertLessEqual(lo,hi)
        self.assertLess(hi,Q(35798193331,10**13))
        self.assertEqual(hi,Q(obj['exact_primal'])-Q(obj['pair_bound_lower']))
        self.assertEqual(lo,Q(obj['exact_lower'])-Q(obj['pair_bound_upper']))
        self.assertLess(Q(obj['exact_gap_upper']),Q(1,10**24))


if __name__=='__main__':
    unittest.main()
