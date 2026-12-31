from fractions import Fraction as F
from math import factorial

e = sum(F(2**j, factorial(j)) for j in range(25))
E = e + 2*F(2**25, factorial(25))
lo, hi, sh = F('3.7621'), F('3.7622'), F('3.6269')
assert lo < (e+1/E)/2 < (E+1/e)/2 < hi
assert (E-1/E)/2 < sh
N, scale, lam = 8192, 10**10, F('1.63')
total = 0
for j in range(N):
    t, T = F(j,N), F(j+1,N)
    m = 1+2*lo*t+t*t
    a, b = m/(2*(hi+T)), lo*(1-T*T)/(2*(1+hi*T))
    y = max(0,lam-a)
    r = 1 if y >= 2*b else y/(2*b)
    val = scale*sh/m*(y*r-b*r*r)
    total += -((-val)//1)
cut = total/(N*scale*(lam-1))
print("upper cutoff", cut, float(cut))
assert cut < F('0.722')
