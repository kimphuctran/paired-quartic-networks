"""Small standard-library regression tests for the block bounds."""
from fractions import Fraction as F
from itertools import product
import json
import unittest
from verify_blocks import q_bounds, unpack, verify, verify_all, ROOT, TOL
from signed_path import dp, path_factors, verify_path


def read(name):
    return json.loads((ROOT/'proofs'/(name+'.json')).read_text())


class TestBlocks(unittest.TestCase):
    def test_exact_scalar_bracket(self):
        for a,d,x in ((F(1),F(1),F(0)),(F(4,3),F(2),F(-2,3)),
                      (F(6),F(1,8),F(7,4))):
            t=a*x**3+d*x
            low,high=q_bounds(a,d,t)
            value=a*x**4/2+d*x*x-2*t*x
            self.assertLessEqual(low,value)
            self.assertLessEqual(value,high)

    def test_corrupted_weight(self):
        doc=read('quad_08')
        doc['mass'][0][0]=0
        with self.assertRaises(ValueError):
            verify(doc)

    def test_bad_solution(self):
        doc=read('triple_08')
        doc['x'][1][0]+=1
        self.assertEqual(verify(doc)['status'],'price_insufficient')

    def test_two_relaxations(self):
        doc=read('conflict_08')
        initial,alternate=verify_all(doc)
        self.assertEqual(initial['status'],'price_insufficient')
        self.assertEqual(alternate['status'],'price_insufficient')
        self.assertGreater(F(initial['initial_suboptimality_lb']),F(42,100))
        self.assertLessEqual(F(verify_path(doc)['gap_upper']),TOL)

    def test_dynamic_program_vs_enumeration(self):
        doc=read('conflict_08')
        factors,upper,_,_,_=path_factors(dict(doc,x=doc['x_signed']))
        vals=[]
        for signs in product((-1,1),repeat=len(factors)):
            s=(0,*signs,0)
            vals.append(sum(c[s[i:i+3]] for i,c in enumerate(factors)))
        self.assertEqual(dp(factors),min(vals))
        self.assertTrue(0<=upper-min(vals)<=TOL)

    def test_signed_primal_independent(self):
        doc=read('conflict_12')
        doc['x']=doc['x_signed']
        value=F(0)
        h=[]
        for a,d,b,mass,x,j in zip(*(doc[k] for k in ('a','d','b','mass','x','j'))):
            mean=sum(m*F(u) for m,u in zip(mass,x))/sum(mass)
            h.append(mean)
            value+=sum(F(w,sum(mass))*(F(A)*F(X)**4/2+F(D)*F(X)**2-2*F(B)*F(X))
                       for A,D,B,w,X in zip(a,d,b,mass,x))-F(j)*mean**2
        value-=2*sum(F(w)*h[i]*h[k] for i,k,w in doc['edges'])
        self.assertEqual(sum(unpack(doc)[2]),value)


if __name__=='__main__':
    unittest.main()
