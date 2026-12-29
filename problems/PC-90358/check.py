"""Diagnostics for the hopping CLT. Synthetic test, independent of the channel solver."""
from itertools import combinations
import numpy as np

def entries(n):
    b = np.zeros((n,n), dtype=complex)
    for i in range(n-1):
        for r in range(1,n-i):
            b[i,i+r] = (1+i%2/2)*(.35**(r-1))*np.exp(1j*.7*r*r)
    return (b+b.conj().T)/np.sqrt(n), np.exp(1-2*np.arange(n)/(n-1))

def symmetric(a,k):
    e = np.zeros(k+1,complex)
    e[0] = 1
    for x in a:
        e[1:] += x*e[:-1]
    return e[-1]

def cf(n):
    b, w = entries(n)
    d, u = np.linalg.eigh(b)
    v = (u*np.exp(1j*d))@u.conj().T
    return symmetric(np.linalg.eigvals(w[:,None]*v),n//2)/symmetric(w,n//2)

def direct(n):
    b,w = entries(n)
    configs = list(combinations(range(n), n//2))
    index = {x:i for i,x in enumerate(configs)}
    pi = np.array([np.prod(w[list(x)]) for x in configs])
    pi /= pi.sum()
    h = np.zeros((len(pi),len(pi)),complex)
    for c,x in enumerate(configs):
        variance = 0
        for j in x:
            for i in set(range(n))-set(x):
                y = tuple(sorted((set(x)-{j})|{i}))
                h[index[y],c] = b[i,j]*(-1)**sum(min(i,j)<k<max(i,j) for k in x)
                variance += abs(b[i,j])**2
        assert abs(np.vdot(h[:,c],h[:,c])-variance)<1e-12
    d,u = np.linalg.eigh(h)
    return pi@((abs(u)**2)@np.exp(1j*d))

err = abs(direct(8)-cf(8))
assert err < 1e-11
print('N=8 parity lift, second moments and characteristic function agree:',err<1e-11)
var = (1+1.5**2)/(1-.35**2)*np.tanh(.5)/2
target = np.exp(-var/2)
print('Gaussian characteristic at 1:',round(target,8))
print('N      Re phi      Im phi     abs error')
for n in (8,16,32,64,128):
    val = cf(n)
    print('%3d %11.7f %11.7f %11.7f'%(n,val.real,val.imag,abs(val-target)))
assert abs(val-target)<.02
