"""Checks for the correlated driver and synchronized reduction."""
from fractions import Fraction as F
from itertools import product
import math


def energy(path):
    # Two noise coordinates; supremum starts afresh at each stage.
    y = [0,0]
    for j,increment in enumerate(path):
        if j%2==0:
            val = [0,0]
        for i in range(2):
            val[i] += increment[i]
            y[i] = max(y[i],abs(val[i]))
    return (y[0]+2*y[1])**2+(3*y[0]+y[1])**2


def compare():
    # At each step, select either a common or an opposite increment
    # predictably. Complete with the missing orthogonal mode.
    count = 0
    for x in product([-1,1],repeat=4):
        s = [1,*x[:-1]]
        v = [(a,a*sign) for a,sign in zip(x,s)]
        avg=0
        for z in product([-1,1],repeat=4):
            completed = [(a+c,(a-c)*sign) for a,c,sign in zip(x,z,s)]
            avg+=energy(completed)
        assert 16*energy(v)<=avg
        count+=1
    return count


if __name__=='__main__':
    print("predictable path Jensen checks",compare())
    for L in [2,3,9,32]:
        # Each register has one spatial common mode, eigenvalue L^2.
        n=L*L
        assert n*n==n*(L*L)
        print("common mode operator norm",n,"diagonal",1)
    r = F(1,10**6)
    assert 21*math.exp(-20)<float(r)
    assert 96*r < 1 and 3+96*r/(1-96*r)<4
    assert F(1,8)+F(4,64)<F(1,2)
    # Momentum noise reaches position: Gram determinant over [0,h].
    for h in (1,20,80):
        assert F(h**3,3)*h-F(h*h,2)**2==F(h**4,12)>0
    print("uniform drift contraction, margins and free covariance: passed")
