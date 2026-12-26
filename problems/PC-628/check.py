"""Twist, action normalization and finite tests for the square-box construction."""
import sympy as sy
import mpmath as mp

r, a, J = sy.symbols("r a J", positive=True)
V = J**2/(2*r**2)+4*r**4
def coeff(n):
    return sy.diff(V, r, n).subs({J:4*a**3, r:a}).simplify()
w2, b, c = [coeff(i) for i in (2, 3, 4)]
hII = sy.simplify(c/(8*w2)-5*b**2/(24*w2**2))
hIJ = sy.diff(sy.sqrt(w2), a)/(12*a**2)
hJJ = sy.diff(4*a, a)/(12*a**2)
D = sy.Matrix([[hII,hIJ],[hIJ,hJJ]])
assert sy.simplify(D.det()+5/(18*a**4)) == 0
assert coeff(0)==12*a**4 and coeff(1)==0
print("symbolic Hessian times radius squared:", (a**2*D).applyfunc(sy.simplify))
print("determinant times radius to fourth:", sy.simplify(a**4*D.det()))

mp.mp.dps=55
def radial_test(R):
    l = 4*R**3
    w = mp.sqrt(96)*R
    de = mp.mpf('1e-9')
    E = 12*R**4 + de
    def radicand(t):
        return 2*(E - 4*t**4) - l**2/t**2
    z = mp.sqrt(2*de)/w
    low = mp.findroot(radicand,(R-2*z,R-z/2))
    high = mp.findroot(radicand,(R+z/2,R+2*z))
    I = mp.quad(lambda t: mp.sqrt(max(mp.mpf('0'),radicand(t))),[low,R,high])/mp.pi
    approx = 2*(de-w*I)*R**2/I**2
    assert abs(approx-mp.mpf(7)/6)<mp.mpf('1e-7')
    print("radius",str(R),"quadrature h_II times radius squared",mp.nstr(approx,12))
for R in map(mp.mpf,['0.54','0.60','0.64']):
    radial_test(R)

for N in (2, 5, 12, 25):
    # Verify bordered test by solving each 2x2 Hessian block at the circular limit.
    gaps = []
    for energy in (N, N+mp.mpf('0.25'), mp.mpf('1.5')*N, 2*N):
        energies = [energy/N+(mp.mpf(2)*i/(N-1)-1)/25 for i in range(N)]
        radii = [(e/12)**mp.mpf('0.25') for e in energies]
        assert min(radii)>mp.mpf('0.5') and max(radii)<mp.mpf('0.7')
        gaps.extend(radii[i]-radii[i-1] for i in range(1,N))
        for m in range(N+1):
            border=0
            for i,R in enumerate(radii):
                sgn = 1 if i<m else -1
                H = mp.matrix([[mp.mpf(7)/6,sgn*mp.sqrt(6)/3],
                               [sgn*mp.sqrt(6)/3,mp.mpf(1)/3]])/R**2
                grad=mp.matrix([mp.sqrt(96)*R,sgn*4*R])
                border+=mp.fdot(grad,mp.lu_solve(H,grad))
            assert abs(border-4*energy)<mp.mpf('1e-45')
    print('particles',N,'minimum tested radius gap',mp.nstr(min(gaps),9),'border OK')
