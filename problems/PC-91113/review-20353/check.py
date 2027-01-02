import mpmath as mp
mp.mp.dps=40
c=-2*(1-1/mp.sqrt(2))*mp.zeta(mp.mpf('.5'))/mp.sqrt(mp.pi)/mp.sqrt(4/mp.pi)
B=c*c*(4/mp.pi)/64
print('leading derivative coefficient',mp.nstr(c/2,14),'log coefficient',mp.nstr(B,14))
# Finite two-mode comparison with a varying trial.
def Q(d,x,y):
    return x[0]*y[0]+(1+d**-4)*x[1]*y[1]
def H(d):return (1,1/(1+d**-4))
def K(d):return (1+d**2,d**4+d**3)
def R(d,k):return sum(k)-Q(d,K(d),k)
for d in map(mp.mpf,['.2','.05','.01']):
    e=tuple(a-b for a,b in zip(H(d),K(d)))
    dot=lambda f:d*mp.diff(f,d)
    lhs=dot(lambda t:sum(H(t))-2*sum(K(t))+Q(t,K(t),K(t)))
    rhs=2*dot(lambda t:R(t,e))-dot(lambda t:Q(t,e,e))
    assert abs(lhs-rhs)<mp.mpf('1e-30')
    print('delta',d,'error derivative / delta^2',mp.nstr(lhs/d**2,12))
