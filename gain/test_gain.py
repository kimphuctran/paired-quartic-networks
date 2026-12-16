"""Small rational regression tests for the directed constructions."""
import unittest
from fractions import Fraction as Q
from itertools import product
from gain import site, q, prepare, check, instance, certify, positive, poly, add
import uniform


class DirectedGain(unittest.TestCase):
    def test_contact_values(self):
        for r, contacts in [(0, [(3, Q(1,8))]),
                            (Q(7,8), [(0, Q(1)), (q, Q(2,7))])]:
            p,w,d,b,c,rho = site(r)
            for y,t in contacts:
                self.assertEqual(t**3+(d+3*y)*t, b)
                if y:
                    self.assertEqual(d+y+3*t*t, w)
                self.assertEqual((y*y+6*y*t*t+t**4)/2+(d-w)*y+d*t*t-2*b*t, c)
            self.assertEqual(p*rho, contacts[-1][0])

    def test_transfer(self):
        # The path reaches either endpoint of the chosen edge.
        ri,rj=Q(64,49),Q(16,9)
        gap=rj-ri
        for a,b,k,t in product([Q(-5,7),Q(0),Q(2,3),Q(1)],repeat=4):
            ell=Q(7,5)*rj*(1-t)
            F=a**4-ri*a*a+(rj-2*ell)*b*b+ell**2+gap*(1-k*k)
            for r,other in [(a,rj),(b,ri)]:
                L=2*ell-other
                test=F-(a*a-ell)**2+(b-a)*(b+a)*L+(k-r)*gap*(k+r)
                self.assertEqual(test,gap)

    def test_path_gain(self):
        s,g=certify([0,Q(7,8),Q(3,4)],Q(1,8),Q(1,256))
        self.assertEqual(g,Q(169,388962))
        self.assertEqual(s,Q(1,256))

    def test_nonpositive_examples(self):
        self.assertFalse(positive(Q(1),poly(0),poly(-1)))
        self.assertFalse(positive(Q(1),poly(-4),poly(1)))
        self.assertTrue(positive(Q(1),poly(-2),poly(1)))
        self.assertTrue(positive(Q(1),poly(1),poly(1,0,0,0,1)))

    def test_coefficient_identity(self):
        uniform.crosscheck()
        for k in (0,1):
            for x in [Q(0),Q(1,256),Q(1,9),Q(1,4)]:
                for index,target in enumerate(uniform.coefficients(k,x)):
                    got=poly()
                    for row in reversed(uniform.power(k,index)):
                        got=add(uniform.mul(x,got),row)
                    self.assertEqual(target,got)

    def test_monotonicity_rejection(self):
        vs=instance([0,Q(3,4),Q(7,8)],[(0,1,Q(1,8)),(1,2,Q(1,8))])
        with self.assertRaises(AssertionError):
            prepare(vs,[(0,1,Q(1,8)),(1,2,Q(1,8))],1,2,[0,1],Q(1,256))


if __name__=='__main__':
    unittest.main()
