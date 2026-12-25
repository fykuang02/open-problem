"""Checks of the kinematics. No certified travelling-wave constants are used."""
import math

def b(x):
    u=math.exp(-2*abs(math.sinh(x)))
    return (u if x<0 else 1)/(1+u)
def db(x): return 2*math.cosh(x)*b(x)*b(-x)
def mass(v):
    return b(v)-b(v-1) if v<=0 else b(1-v)-b(-v)
def trial(N,t):
    z=[j-t for j in range(N)]
    p=[b(-t)]+[mass(j-t) for j in range(1,N)]+[b(1-N+t)]
    dp=[-db(-t)]+[db(j-t-1)-db(j-t) for j in range(1,N)]+[db(N-1-t)]
    x=[math.sqrt(z) for z in p]
    f=[db(z[j])/(2*x[j]*x[j+1]) for j in range(N)]
    assert abs(sum(p)-1)<1e-12
    for j,v in enumerate(z):
        unmerged=db(v)/(2*math.sqrt(mass(v)*mass(v+1)))
        assert f[j]<=unmerged*(1+1e-12)
    return max(abs(dp[j]-2*x[j]*((f[j-1]*x[j-1] if j else 0)-(f[j]*x[j+1] if j<N else 0))) for j in range(N+1))
for n in range(1,7):
    err=max(trial(n,t/10) for t in range(-2,10*n+3))
    print('n',n,'maximum cut derivative error %.2e'%err)
    assert err<1e-12
print('toy profile kinematics passed')
