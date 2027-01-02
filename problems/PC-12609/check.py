import numpy as np

def fs(n, h=.13, rz=None, mu=1.08, b=.08, s=30/165):
    x = np.cos(np.pi*(np.arange(n)+0.5)/n)
    t = 119/165
    X, Y = -mu-2*x, -mu-2*b*x
    H = (4*h)**2*(1-x*x)
    A, B, C = 4*b+H, -2*(X+b*Y), X*Y-H-s*s
    if rz is None:
        poly = [A, B, C]
    else:
        Z, W = -t*(1.48+2*x), -t*(2+4*rz*x)
        poly = [A*W, A*Z+B*W, B*Z+C*W+2*s*s*(1+b), C*Z-s*s*(X+Y+2*s)]
    deg = len(poly)-1
    companion = np.zeros((n,deg,deg))
    companion[:,1:,:-1] = np.eye(deg-1)
    companion[:,0,:] = -np.array(poly[1:]).T/poly[0][:,None]
    roots = np.linalg.eigvals(companion)
    i,j = np.where((abs(roots.imag)<1.e-9) & (abs(roots.real)<1))
    x,y = x[i],roots[i,j].real
    ex,ey = -mu-2*x-2*b*y,-mu-2*y-2*b*x
    u = 4*h*np.sqrt((1-x*x)*(1-y*y))
    p = ex*ey-u*u-s*s
    px = -2*(ey+b*ex)+2*(4*h)**2*x*(1-y*y)
    py = -2*(ex+b*ey)+2*(4*h)**2*y*(1-x*x)
    D, N = ex+ey, ey-ex
    if rz is not None:
        ez = -t*(1.48+2*(x+y)+4*rz*x*y)
        px = px*ez - 2*t*(1+2*rz*y)*p + 2*s*s*(1+b)
        py = py*ez - 2*t*(1+2*rz*x)*p + 2*s*s*(1+b)
        D, N = p+(ex+ey)*ez-2*s*s, (ey-ex)*ez
        p = p*ez-s*s*(ex+ey+2*s)
        for k in np.linspace(0,len(x)-1,31,dtype=int):
            mat = [[ex[k],u[k]-1j*s,s],[u[k]+1j*s,ey[k],-1j*s],[s,1j*s,ez[k]]]
            ev, vec = np.linalg.eigh(mat)
            m = abs(ev).argmin()
            assert abs(ev[m]) < 2.e-10
            pol = abs(vec[0,m])**2-abs(vec[1,m])**2
            assert abs(pol-N[k]/D[k]) < 1.e-8
    assert abs(p).max() < 1.e-9
    ax,ay = px*px*(1-x*x),py*py*(1-y*y)
    w = 2*abs(D)*np.sqrt(ay)/(ax+ay)/(np.pi*n)
    pol = (N/D)**2
    fd,fg = 4*x*x*y*y,4*(1-x*x)*(1-y*y)
    return np.array([(w*pol*fd).sum(), (w*pol*fg).sum(), (w*fd).sum(), (w*fg).sum()])
for rz in [None,.33,.36,.39]:
    coarse = fs(8192,rz=rz)
    v = fs(65536,rz=rz)
    print("rz, I_d, I_g, ratio, unweighted ratio, drift",rz,*v[:2],v[1]/v[0],v[3]/v[2],abs(v[:2]-coarse[:2]).max())
    assert abs(v[:2]-coarse[:2]).max() < 2e-5
    assert v[1]/v[0] > 1.41

for h in [.13,.20,.25,.253,.258,.2585,.259,.264,.26,.30]:
    v=fs(32768,h,.36)
    print("h, ratio, log(Tg/Td) at V=1.4",h,v[1]/v[0], (1/v[0]-1/v[1])/1.4)

for h in [.2496,.2497]:
    v=fs(32768,h)
    print("two orbital h, ratio",h,v[1]/v[0])
print("log scale ratio", 5*(1/(1/1.41+.13)-1/.87))
assert 5*(1/(1/1.41+.13)-1/.87) > np.log(1.10)
