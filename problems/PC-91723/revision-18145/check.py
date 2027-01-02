"""Finite consistency checks for PC-91723. Requires mpmath. No threshold certification."""
import mpmath as mp
mp.mp.dps=90

def inverse_moments(a,alpha,N=24):
    # nth conditional moment of W_x divided by n!, polynomial in the seed x.
    # B(x,y) denotes the product with G included only on the child side.
    G=[mp.gamma(1+a*k)/mp.factorial(k//2) if k%2==0 else 0 for k in range(N+1)]
    P=[[1],[0,1]]
    M=[1,0]
    for n in range(2,N+1):
        p=[mp.mpf(0)]*(n+1)
        p[0]=(1-alpha)*G[n]
        for i in range(1,n):
            for j,r in enumerate(P[n-i]):
                p[j]+=r*(1-alpha)*G[i]
                for k,q in enumerate(P[i]):
                    p[j+k]+=r*q*(a if k%2 else alpha)
        for j in range(n+1):
            p[j]/=(n*a-(a if j%2 else alpha))
        P.append(p)
        M.append((G[n]-sum(p[j]*M[j] for j in range(n)))/p[-1])
        assert abs(sum(p[j]*M[j] for j in range(n+1))-G[n])<mp.mpf('1e-55')
    assert max(abs(x) for x in M[1::2])==0
    assert abs(M[2]-G[2]*(2*a-1)/a)<mp.mpf('1e-65')
    even=[M[k]/M[2]**(k//2) for k in range(0,N+1,2)]
    for shift in (0,1):
        for size in range(1,7):
            det=mp.det(mp.matrix([[even[i+j+shift] for j in range(size)]for i in range(size)]))
            assert det>0
    print('a',a,'alpha',alpha,'required variance',mp.nstr(M[2],12),'kurtosis',mp.nstr(even[2],12))

for a,alpha in [('.95','.98'),('.98','.99'),('.998','.999')]:
    inverse_moments(mp.mpf(a),mp.mpf(alpha))

# The limiting pure-copy kernel has one atom in the first inversion. Test the
# second inversion H(z) = E[z^2/(z^2+X^2)] when X is N(0,2).
for z in (mp.mpf('0.5'), mp.mpf('1'),mp.mpf('2')):
    x=mp.quad(lambda t:z*mp.exp(-z*t-t**2),[0,mp.inf])
    y=mp.quad(lambda r:z**2/(z**2+r**2)*mp.exp(-r**2/4)/mp.sqrt(mp.pi), [0,mp.inf])
    assert abs(x-y)<mp.mpf('1e-65')
print('conditional recursion through 24, necessary Hankel tests and Gaussian boundary normalization passed')
