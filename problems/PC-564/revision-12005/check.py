"""PC-564. Python 3 standard library. Input rows from Bacova et al., Tables 1, 2, 5."""
from math import log, sqrt, pi
from itertools import product

# H,dH, tau_a,dtau, Phi,dPhi, q in simulation units
rows = {
    '881': (.066, .003, 37000, 9000, .849, .011, 1),
    '882': (.031, .001, 439000, 65000, .685, .013, 1),
    '883': (.023, .001, 2133000, 507000, .500, .023, 1),
    'Y4212': (.036, .001, 349000, 80000, .678, .009, 1),
    'comb': (.036, .002, 401000, 57000, .593, .010, 2)
}
B = 3*pi**2*1800*16


def bound(i, sign, a, h):
    H,dH,t,dt,f,df,q = rows[i]
    v = 4*a**4/(pi*(H+sign*dH)**2)-B
    assert v > 0
    return v/(2*q*(t+sign*dt)*(f+sign*df)**(2*h))


def common(a,h):
    return max(bound(i,1,a,h) for i in rows), min(bound(i,-1,a,h) for i in rows)


def window(a):
    lo,hi = 0.,float('inf')
    left,right = None,None
    for i,j in product(rows, repeat=2):
        c = log(bound(i,1,a,0)/bound(j,-1,a,0))
        m = 2*log((rows[j][4]-rows[j][5])/(rows[i][4]+rows[i][5]))
        if m < 0 and -c/m > lo:
            lo,left = -c/m,(i,j)
        elif m > 0 and -c/m < hi:
            hi,right = -c/m,(i,j)
        elif m == 0:
            assert c <= 0
    assert lo <= hi
    for h in (lo,hi,(lo+hi)/2):
        l,u = common(a,h)
        assert l <= u + 1e-10
    return lo,hi,left,right


def J(z):
    return 1-3.38/z**.5+4.17/z-1.55/z**1.5


def main():
    k = (.034/.032)**2 * (2*344/504)
    f = .583/.698
    r = k*f**2
    print('B-free coefficient, h_min, ratio at 1, H allowance',
          k, -log(k)/(2*log(f)),r,(sqrt(r)-1)/(sqrt(r)+1))
    assert r > 1.075
    for a in (8.79,8.92,9.05):
        print('a, h endpoints and active pairs, ratio at h=1',
              a,window(a),bound('882',1,a,1)/bound('comb',-1,a,1))
    print('a=8.92 h=4/3 R ranges')
    for i in rows:
        print(i,*(round(bound(i,s,8.92,4/3),6) for s in [1,-1]))
    lo,hi = common(8.92,4/3)
    print('Table 2 nominal box overlap only',lo,hi)
    assert lo < hi
    F1,F2 = (860/(860+q*M) for q,M in [(26,25.7),(29,47)])
    z = 860/16
    rlo,rhi = 7700/3900,13000/3200
    print('F1, F2, terminal ratio box',F1,F2,rlo,rhi)
    for alpha,h in [(1,1),(1,4/3),(4/3,4/3)]:
        j = J(z*F2**alpha)/J(z*F1**alpha)
        scale = (29/26)*(F2/F1)**(2*h)
        print('alpha, h, J ratio',alpha,h,j)
        for method,tmin,tmax in [('BoB',.8/.11,1/.07),
                                 ('loss',.7/.05,.9/.04),
                                 ('stress',1.3/.16,1.3/.16)]:
            s,t = scale*tmin,scale*tmax
            assert s > 1
            low = max(0,(s-rhi/j)/(s-1))
            high = min(1,(t-rlo/j)/(t-1))
            print(method,'arm-only ratio, backbone fraction',
                  *(round(x,6) for x in [s*j,t*j,low,high]))
            e1 = 3200/(3*z**3*J(z*F1**alpha))
            e2 = 3900/(3*z**3*J(z*F1**alpha))
            print('  bare tau_e interval in ms',1000*e1*low,1000*e2*high)
            assert (e1*low <= .0005*(16/13)**2 <= e2*high) == (method != 'loss')
            # Independent direct intersection of R intervals at reference tau_e.
            t1,t2 = {'loss':((.04,.05),(.7,.9)), 'BoB':((.07,.11),(.8,1.)),
                     'stress':((.16,.16),(1.3,1.3))}[method]
            def Rbox(F,q,t,d):
                c = pi**2/(z**2*J(z*F**alpha))
                b = 3*pi**2*z*.0005*(16/13)**2
                return [(c*x-b)/(2*q*y*F**(2*h)) for x,y in zip(d,t[::-1])]
            r1,r2 = Rbox(F1,26,t1,(3200,3900)),Rbox(F2,29,t2,(7700,13000))
            L,U = max(r1[0],r2[0]),min(r1[1],r2[1])
            print('  common PS R at reference (empty if reversed)',round(L,5),round(U,5))
            assert (L <= U) == (method != 'loss')
            if method == 'loss':
                bstar = .0005*(16/13)**2/e1
                smax = (rhi/j-bstar)/(1-bstar)
                hcrit = log(smax/((29/26)*tmin))/(2*log(F2/F1))
                print('  loss clock h floor at reference',hcrit)
                assert hcrit > 4/3
                assert abs(j*(bstar+(1-bstar)*smax)-rhi) < 1e-12
                assert low > 0
            else:
                assert low == 0
            assert low < high
            assert j*(low+(1-low)*s) <= rhi + 1e-10
            assert j*(high+(1-high)*t) >= rlo - 1e-10
    # Necessary arm clock slope if the terminal time is locally nondecreasing.
    for f in [F1,F2]:
        alpha = h = 4/3
        x = z*f**alpha
        g = (1.69/x**.5-4.17/x+2.325/x**1.5)/J(x)
        eps = 1e-5
        gfd = log(J(x*(1+eps))/J(x*(1-eps)))/(2*eps)
        assert abs(g-gfd) < 1e-9
        print('spacing threshold at b=0',f,(1-f)*(2*h+alpha*g)-1)

def precision_checks():
    print('Table 4 last column, then recalculation from printed Table 2, h=4/3')
    reported={'881':(13,34),'882':(19,32),'883':(17,29),'Y4212':(16,32),'comb':(10,18)}
    assert max(x for x,y in reported.values())>min(y for x,y in reported.values())
    for i,t in reported.items():
        print(i,*t,*(round(bound(i,s,8.92,4/3),5) for s in [1,-1]))
    # Separate perturbations of endpoints (reported interval), then central
    # value AND error bar (each rounded). Keep calibration and Z fixed.
    print('plateau margin, time margin, survival margin | B-free h floor | ratio at 1 | fixed h limits')
    saved=rows.copy()
    try:
        for htrim,ttrim,ptrim in [(0.,0.,0.),(.0005,0.,0.),(.0005,500,.0005),(.001,1000,.001)]:
            for i,(H,dH,t,dt,f,df,q) in saved.items():
                rows[i]=(H,dH+htrim,t,dt+ttrim,f,df+ptrim,q)
            k=((.034-htrim)/(.032+htrim))**2*2*(344000-ttrim)/(504000+ttrim)
            f=(.583-ptrim)/(.698+ptrim)
            hfloor=-log(k)/(2*log(f))
            print(htrim,ttrim,ptrim,*(round(v,7) for v in [hfloor,k*f*f,*window(8.92)[:2]]))
            assert abs(k*f**(2*hfloor)-1)<1e-12
    finally:
        rows.update(saved)
    F1,F2=(860/(860+q*M) for q,M in [(26,25.7),(29,47)])
    z=860/16
    print('loss-time endpoint expansion at fixed terminal endpoints and geometry')
    print('alpha h | t1max t2min | minimum tau_e (ms) | common R at reference (reversed if empty)')
    for alpha,h in [(1,1),(1,4/3),(4/3,4/3)]:
        j=J(z*F2**alpha)/J(z*F1**alpha)
        for t1,t2 in [((.04,.05),(.7,.9)),((.035,.055),(.65,.95))]:
            s=(29/26)*(t2[0]/t1[1])*(F2/F1)**(2*h)
            assert s>1
            tau=max(0,(3200*s-13000/j)/((s-1)*3*z**3*J(z*F1**alpha)))
            def interval(F,q,t,d):
                c=pi**2/(z**2*J(z*F**alpha))
                bv=3*pi**2*z*.0005*(16/13)**2
                return [(c*x-bv)/(2*q*y*F**(2*h)) for x,y in zip(d,t[::-1])]
            l,r=interval(F1,26,t1,(3200,3900)),interval(F2,29,t2,(7700,13000))
            print(round(alpha,4),round(h,4),t1[1],t2[0],
                  *(round(v,6) for v in (1e3*tau,max(l[0],r[0]),min(l[1],r[1]))))
            if h==alpha==4/3 and t2[0]==.65:
                assert tau==0 and max(l[0],r[0])<min(l[1],r[1])
                # At zero bare drag choose terminal endpoints and first arm time.
                clock=13000/3200/j*t1[1]*(26/29)*(F1/F2)**(2*h)
                assert t2[0] <= clock <= t2[1]
                print('sample 2 arm time for zero bare time witness (s)',clock)

if __name__ == '__main__':
    main()
    precision_checks()
    print('PASS')
