from math import log, lgamma, pi, exp

def log_volume(d):
    return d*log(pi)/2-lgamma(1+d/2)

# Per unit center volume, unit Poisson intensity. In two dimensions
# the expected determinant is 3/pi from uniform circular spacings.
d=2
old=2**1.5*4/6
upper=old*exp(log_volume(2))
exact=(3/pi)*4*exp(log_volume(2))/6
assert old<2<upper and abs(exact-2)<1e-13
print('planar intensity, omitted factor, corrected bound, exact:',*(round(v,9) for v in (old,upper,exact)))
for d in (2,3,8,21):
    # Rebuild the prefactor from the factorial measure, angular areas,
    # center volume, radial Jacobian and R^d, testing intensity cancellation.
    v=log_volume(d)
    for lam in (.2,1,41):
        a=log(lam)
        parts=(d+1)*a-lgamma(d+2)+(d+1)*(log(d)+v)+v-log(d)-d*(a+v)-(a+v)
        assert abs(parts-(d*log(d)+v-lgamma(d+2)))<1e-11
def exact_log_majorant(d,k,C,D,v):
    s=k*log(d)/2+1.5*log(log(d))+D+v
    z=d*s
    # log(m+d) without exponentiating v/2
    from math import exp
    a=log(C+1)+k*log(d)+v/2
    b=a+log(1+d*exp(-a))
    rate=d/z-1+d/(2*z*(log(z)+s))
    assert rate <= -0.5
    return (log_volume(d)+log(2)+(d+1)*log(2)/2+d*log(d)-lgamma(d+2)+
            d*log(z)-z+d/2*(log(2)+b-log(d)+log(log(z)+s)))/d
for k in (1,2,3):
    for d in (2,5,10,100,1000,1000000):
        vals=[exact_log_majorant(d,k,1,14,v)+v/4 for v in (0,1,2,5,50,1000)]
        assert max(vals)<-1
        print('k,d,max log bound/d plus v/4 on grid',k,d,round(max(vals),5))
