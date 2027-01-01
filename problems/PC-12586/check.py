"""Check normalization, FCC trial spacing and the explicit log Z comparison."""
from math import sqrt,pi,acos,log,ceil
sol = 3*acos(1/3)-pi
tau = 4*pi-20*sol
m1,m2 = 2*sqrt(2)*sol/tau,(6*sol-pi)*sqrt(2)/(6*tau)
v = 4*sqrt(2)
g = min(8*m2,v/12)
assert abs(8*m1-96*m2-v)<1e-12 and g>0
def weight(r):
    return max(0,(2.52-r)/.52)
def fcc(dilation):
    total = 0.
    for i in range(-2,3):
        for j in range(-2,3):
            for k in range(-2,3):
                if (i+j+k)%2==0 and (i,j,k)!=(0,0,0):
                    total+=weight(sqrt(2*(i*i+j*j+k*k))*dilation)
    return total
assert abs(fcc(1)-12)<1e-12
print("v, gamma, g", v,8*m2,g)
for s in (100,1000,10000,100000):
    L = ceil(s)
    score = fcc(1+1/s)
    assert abs(score-12*weight(2+2/s))<1e-10
    assert v+g*(12-score)<=v*(1+1/s)**3
    lower = ((1-6/L)/(1+1/s))**3/v*(s-3*log(s)+log(4*pi/3))
    A = 160
    cutoff = (1+6/L)**3/v-g/v*A*log(s)/s
    upper = 1+s*cutoff-lower
    assert upper<-log(s)
    print("log z, trial score, log probability bound per volume",s,round(score,7),round(upper,6))
