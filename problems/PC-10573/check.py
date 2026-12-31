from math import atan, copysign, fsum
# hbar=ell=1, nu=2, uniform momentum mesh on [-1,1].
def phase(q):return -2*atan(abs(q)/2)
def H(q):return copysign(1,q)/(1+q*q/4) if q else 0.
for N in [32,64,128,256,512]:
    xi = 3.5 # shift crosses the nearest neighbor
    mesh = [-1+(2*i+1)/N for i in range(N)]
    def err(i):
        p = mesh[i]
        actual = fsum(phase(p-q-xi/N)-phase(p-q) for j,q in enumerate(mesh) if i!=j)
        expected = atan((p+1)/2)-atan((1-p)/2)
        # the integral of sign(p-q) K(p-q) dq/2
        assert abs(fsum(H(p-q) for q in mesh)/N-expected) < 2/N
        return abs(actual/xi-expected)
    error=max(err(i) for i in range(N))
    assert error < 5/N
    print('N',N,'max observed displacement error %.7f'%error)
