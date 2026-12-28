"""PC-14523. Standard library. Optional argument: local arXiv 1703.07927 PDF.
The numeric arrays below are plot readings from Baillie et al., Fig. 2.
They are neither experimental observations nor original BdG output files.
"""
import math as m
import re
import sys
import zlib
from pathlib import Path

# Panel a. Centers of the first eight blue crosses in raw vector coordinates.
markers = [[808.157,2013.485],[1050.09,2064.64],[1224.285,2128.23],[1429.585,2201.505],[1600.32,2282.38],[1795.945,2370.17],[1967.37,2462.1],[2154.01,2558.19]]
# Panel c. Common right-wing abscissae and ordinates in the three offset traces.
rays = [
    [2931.66,643.441,942.059,1240.68],
    [2953.09,644.129,942.75,1240.68],
    [2974.52,644.82,942.75,1241.37],
    [2995.95,645.512,943.441,1241.37],
    [3016.68,646.203,944.129,1242.06],
    [3038.11,647.586,944.82,1242.06],
    [3059.54,649.66,946.203,1242.75],
    [3080.96,651.734,947.586,1244.13],
    [3102.39,654.5,948.969,1244.82],
    [3123.82,657.957,951.734,1246.89],
    [3145.25,662.102,955.191,1248.97],
    [3166.68,668.324,960.031,1252.43],
    [3188.11,675.93,966.25,1257.27],
    [3209.54,686.988,975.238,1264.87],
    [3230.96,700.813,987.68,1274.55],
    [3252.39,720.168,1004.27,1289.06],
    [3273.82,745.051,1026.39,1308.42],
    [3295.25,777.539,1055.42,1335.38],
    [3316.68,815.559,1089.98,1368.55],
    [3338.11,853.578,1126.62,1405.19],
    [3359.54,878.461,1152.89,1434.22],
    [3380.28,871.551,1150.12,1438.37],
    [3401.7,823.164,1110.03,1405.88],
    [3423.13,741.598,1036.07,1337.45],
    [3444.56,662.102,960.719,1260.72],
    [3465.99,641.367,940.676,1239.98],
    [3487.42,639.984,939.293,1237.91],
    [3508.85,639.984,938.602,1237.91]
]
base = [639.984, 938.602, 1237.91]
add_um = 80*1.63*5.29177210903e-5  # micrometres, approximate Dy benchmark


def verify_pdf(path):
    """Check readings against the PDF plotting commands, if available."""
    raw = Path(path).read_bytes()
    for hit in re.finditer(rb'\bstream\r?\n', raw):
        try:
            stream = zlib.decompress(raw[hit.end():raw.index(b'endstream',hit.end())])
        except (ValueError, zlib.error):
            continue
        if b'409.309 3764.41 m' not in stream:
            continue
        lines = stream.decode('latin1').splitlines()
        for point in ['409.309 1969.25 m','3584.19 1969.25 m',
                      '409.309 3724.32 m','2108.39 340.676 m','3602.86 340.676 m']:
            assert point in lines
        blue = [k for k,s in enumerate(lines) if s=='0 0 1 RG']
        centers = []
        for start in blue[:2]:
            i = start+1
            while lines[i].endswith(' m'):
                a,b = map(float, lines[i].split()[:2])
                c,d = map(float, lines[i+1].split()[:2])
                centers.append([(a+c)/2,(b+d)/2])
                i += 6
        for got,want in zip(sorted(centers)[:8],markers,strict=True):
            assert m.dist(got,want)<0.001
        for j,start in enumerate(blue[-3:]):
            coords = {}
            i = start+1
            while lines[i] != 'S':
                x,y = map(float, lines[i].split()[:2])
                coords[x] = y
                i += 1
            assert all(coords[row[0]]==row[j+1] for row in rays)
            assert f'2118.75 {base[j]} m' in lines
        print('PDF plot reading checks passed')
        return
    raise ValueError('Expected vector figure not found. PDF version may differ.')


def hz(y):
    return (y-1969.25)*1000/(3724.32-1969.25)


def hat(u):
    if u==0:
        return 1.0
    if abs(u)==1:
        return 0.5
    return m.sin(m.pi*u)/(m.pi*u*(1-u*u))


def beta(D):
    assert D>1
    z = (3*D**2 + m.sqrt(9*D**4-8*D**2))/4
    return (z/D**2-1)/(m.pi**2*z*(z-1)**2)


def q(nu,c,d,T):
    return sum((1-(x/d)**2)*hat(T*x)**2 for x in (nu-c,nu+c))


def quadratures(nu,c,d,T):
    # Midpoint integration in time of four real drives.
    import cmath
    n = 4096
    a = [0j]*4
    for j in range(n):
        u = (j+0.5)/n-0.5
        phase = cmath.exp(2j*m.pi*nu*T*u)/n
        for k,h in enumerate((1+m.cos(2*m.pi*u),-m.sin(2*m.pi*u)/(d*T))):
            for l,f in enumerate((m.cos(2*m.pi*c*T*u),m.sin(2*m.pi*c*T*u))):
                a[2*k+l] += h*f*phase
    return [abs(v)**2 for v in a]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def norm(x):
    return m.sqrt(dot(x,x))


def unit(x):
    return [v/norm(x) for v in x]


def blur(xs,a,sigma):
    if not sigma:
        return a
    return [sum(t*m.exp(-0.5*((x-y)/sigma)**2) for t,y in zip(a,xs))/sum(
            m.exp(-0.5*((x-y)/sigma)**2) for y in xs) for x in xs]


def run():
    if len(sys.argv)>1:
        verify_pdf(sys.argv[1])
    print('Dy a_dd (um, approximate)',add_um,'Fig.2a nominal edge/Hz',round(hz(3764.41),2))
    print('cross 1000*k*a_dd  k/(1/um)  Dy/Hz   Er/Hz  Dy first u node/um (j<=3)')
    freq = []
    for j,(x,y) in enumerate(markers,1):
        kbar = 8*(x-409.309)/(3584.19-409.309)
        k = kbar/(1000*add_um)
        f = hz(y)
        freq.append(f)
        node = m.pi/k/(1 if j==2 else 2)
        print(j, f'{kbar:.4f} {k:.4f} {f:.2f} {3.9*f:.2f}',f'{node:.3f}' if j<=3 else '-')
    D,delta,err = 1.35,2.0,0.02
    b = beta(D)
    print('D, beta, 2*beta',D,b,2*b)
    eps = 1e-3
    print('ordinary centered Hann factor at boundary, worst four-pulse L1 perturbation',
          f'{hat(D)**2:.7f}', f'{8*eps*(1+2/(m.pi*D)+eps):.7f}')
    print('j center d T_Dy/ms T_Er/ms Qcenter A sufficient core fraction at 2% error')
    specs = [(1,25,14),(2,54,14),(3,91,20),(6,228,24),(7,281,24),(8,336,24)]
    last = 0
    for j,c,d in specs:
        assert c-d>last and c+d<hz(3764.41)
        last = c+d
        T = D/d
        assert abs(freq[j-1]-c)<delta
        A = (1-(delta/d)**2)*(1-(m.pi**2/6-1)*(delta*T)**2)**2
        guaranteed = (2*b+2*err)/(A+b)
        print(j,c,d,f'{1000*T:.2f} {1000*T/3.9:.2f} {q(c,c,d,T):.6f} {A:.6f} {guaranteed:.6f}')
        for n in range(4001):
            nu = n/2
            val = q(nu,c,d,T)
            assert -2*b-1e-10 <= val <= (1.0 if abs(nu-c)<d else 0.0)+1e-10
            if abs(nu-c)<=delta:
                assert val>=A-b-1e-10
    c,d=54,14
    T=D/d
    test = [(0,0.30),(freq[1],0.12),(freq[2],0.28),(1120,0.30)]
    en = [0]*4
    for nu,p in test:
        en = [u+p*w for u,w in zip(en,quadratures(nu,c,d,T))]
    obs = 2*(en[0]+en[1]-en[2]-en[3])
    direct = sum(p*q(nu,c,d,T) for nu,p in test)
    assert abs(obs-direct)<1e-7
    print('synthetic four normalized works',*(f'{w:.9f}' for w in en))
    print('combination, exact-filter sum, lower bound with error',f'{obs:.9f} {direct:.9f} {obs-err:.9f}')
    print('one-line angular bound at normalized eigenvalue 0.4 and error 0.02 (degrees)',
          f'{m.degrees(m.asin((2*b+err)/.4)):.4f}')
    recoil = 1.054571817e-34*(0.64e6)**2/(4*m.pi*1e5*164*1.6605390666e-27)
    print('Dy recoil Hz, drift Hz at 10 um/s for q=0.64/um',f'{recoil:.8f}',f'{.64*10/(2*m.pi):.5f}')
    xs = [(row[0]-2108.39)*3000/(3602.86-2108.39)*add_um for row in rays]
    ps = [[row[j+1]-base[j] for row in rays] for j in range(3)]
    print('panel c right-wing grid um',f'{xs[0]:.4f} {xs[-1]:.4f}')
    print('peak samples um',*(f'{xs[p.index(max(p))]:.4f}' for p in ps))
    print('sigma/um cosine(1,3) angle/deg residual optimal half-angle relative error')
    for sigma in [0,0.5,1,2]:
        a,_,bvec = [unit(blur(xs,p,sigma)) for p in ps]
        corr = dot(a,bvec)
        angle = m.acos(corr)
        print(sigma, f'{corr:.6f} {m.degrees(angle):.5f} {m.sin(angle):.5f} {m.sin(angle/2):.5f}')
    print('equal displayed scales are not assumed across modes')


if __name__=='__main__':
    run()
