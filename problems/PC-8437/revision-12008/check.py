"""PC-8437. Atomic units. No input files. Python standard library."""
import cmath
from math import pi, sqrt, exp, sin, cos, tanh, atan2, log

au = 27.211386
kb = 8.617333262e-5
weak, strong = exp(-2.3), exp(-1.7)
ratio = weak/strong
omega = .0075
pulse = 10*pi/omega
orders = (11,13,15,17,19,21)


def splitting(M,weak=weak,strong=strong):
    # Bisect y in (0,1), excluding the formal root at 1.
    ratio = weak/strong
    lo, hi = ratio, .9
    def g(y):
        return y*(1-y**(2*M))/(1-y**(2*M+2)) - ratio
    assert g(lo) <= 0 < g(hi)
    for _ in range(60):
        y = .5*(lo+hi)
        if g(y) < 0:
            lo = y
        else:
            hi = y
    e = strong*y**M*(1-y*y)/(1-y**(2*M+2))
    # Check normalized left profile and the off-diagonal singular equation.
    L = [(-y)**j*(1-y**(2*(M-j))) for j in range(M)]
    assert max(abs(weak*L[j]+strong*(L[j+1] if j+1<M else 0)
                   -(-1)**(M-1)*e*L[-1-j]) for j in range(M)) < 2e-14*strong
    return e


def thermal(M, temperature):
    return tanh(splitting(M)*au/(kb*temperature))


def diagonalize(t):
    # Real orthogonal Jacobi rotations for the finite zero-field problem.
    n = len(t)+1
    a = [[-t[min(i,j)] if abs(i-j)==1 else 0. for i in range(n)] for j in range(n)]
    q = [[float(i==j) for i in range(n)] for j in range(n)]
    def rotate(z):
        z[i],z[j] = c*z[i]-s*z[j],s*z[i]+c*z[j]
    for sweep in range(40):
        for i in range(n):
            for j in range(i+1,n):
                if abs(a[i][j]) < 5e-17:
                    continue
                angle = .5*atan2(2*a[i][j],a[j][j]-a[i][i])
                c,s = cos(angle),sin(angle)
                for z in a:
                    rotate(z)
                for z in q:
                    rotate(z)
                for k in range(n):
                    a[i][k],a[j][k] = c*a[i][k]-s*a[j][k],s*a[i][k]+c*a[j][k]
        if max(abs(a[i][j]) for i in range(n) for j in range(n) if i!=j)<1e-15:
            break
    out = sorted((a[i][i],[z[i] for z in q]) for i in range(n))
    for en,v in out:
        assert abs(sum(x*x for x in v)-1)<1e-12
        assert max(abs(en*v[j]+(t[j-1]*v[j-1] if j else 0)
                       +(t[j]*v[j+1] if j<n-1 else 0)) for j in range(n))<1e-12
    return out


def driver(t):
    return .2*sin(pi*t/pulse)**2*sin(omega*t)


def propagate(M,topo,nt,sign=1,distort=False,edge_only=False):
    n = 2*M
    distances = [(2.3 if topo else 1.7),(1.7 if topo else 2.3)]
    ts = [exp(-distances[i%2]) for i in range(n-1)]
    if distort:
        ts[0] *= .76
    spectrum = diagonalize(ts)
    if topo and not distort:
        assert abs(spectrum[M][0]-splitting(M))<1e-13
    # First column is the upper edge, second the lower edge, then valence.
    batch = [spectrum[M][1],spectrum[M-1][1]]
    if not edge_only:
        batch.extend(v for en,v in spectrum[:M-1])
    L = len(batch)
    bonds = [[(j,j+1,ts[j]) for j in range(p,n-1,2)] for p in range(2)]
    dt = pulse/nt
    # Yoshida order-6 symmetric composition, time advanced at each stage.
    w = [.7845136104775573,.23557321335935813,-1.177679984178871]
    seq = [dt*x for x in w+[1-2*sum(w)]+w[::-1]]
    trotter = []
    shift = 0.
    for h in seq:
        for p,step in [(0,h/2),(1,h),(0,h/2)]:
            trotter.append((p,shift+h/2,[(l,r,cos(t*step),1j*sin(t*step)) for l,r,t in bonds[p]]))
        shift += h
    tr = [[0j,0j,0j] for _ in orders]
    J = [0.]*L
    for it in range(nt):
        time = dt*it
        if it:
            A = sign*driver(time)
            terms = [(l,r,-2*distances[p]*(-t)*cmath.exp(1j*distances[p]*A))
                     for p,bb in enumerate(bonds) for l,r,t in bb]
            for j,vec in enumerate(batch):
                J[j] = sum((fac*vec[l].conjugate()*vec[r]).imag for l,r,fac in terms)
            window = sin(pi*it/nt)**2/nt
            bulk = sum(J[2:])
            for order,total in zip(orders,tr):
                phase = window*cmath.exp(1j*order*omega*time)
                total[0] += phase*J[0]
                total[1] += phase*J[1]
                total[2] += phase*bulk
        for p,delta,items in trotter:
            phase = cmath.exp(1j*distances[p]*sign*driver(time+delta))
            back = phase.conjugate()
            for l,r,c,s in items:
                f,b = s*phase,s*back
                for vec in batch:
                    x,y = vec[l],vec[r]
                    vec[l],vec[r] = c*x+f*y,b*x+c*y
    assert max(abs(sum(abs(x)**2 for x in v)-1) for v in batch)<2e-10
    return tr


def calc(M,nt):
    print(f"N={2*M} steps={nt}")
    top = propagate(M,True,nt)
    trv = propagate(M,False,nt)
    assert max(abs(up+low) for up,low,_ in top)<1e-11
    out = []
    integrated = [0.]*5
    print("q   |trivial|    |filled|    |edge step|  Y1/Ytriv   Y1/Y2   Ythermal(300K)/Y2")
    for q,(up,low,B),(_,b,T) in zip(orders,top,trv):
        triv = abs(b+T)
        full = abs(B+low+up)
        signal = abs(B+low)
        row = (triv,full,abs(low),(signal/triv)**2,(signal/full)**2,
               (abs(B+thermal(M,300)*low)/full)**2)
        print(q,*(f"{x:.7g}" for x in row))
        for j,x in enumerate((triv,full,signal,abs(B+thermal(M,300)*low),abs(low))):
            integrated[j] += (q*omega*x)**2
        if q==11:
            out.extend(row[4:])
    t,f,s,r,e = integrated
    print("six-line sums trivial filled one thermal edge", *(f"{x:.8g}" for x in integrated))
    print("six-line ratios one/trivial one/filled filled/trivial thermal/filled",
          *(f"{x:.8g}" for x in (s/t,s/f,f/t,r/f)))
    out.extend(integrated)
    out.extend((s/t,s/f,f/t,r/f))
    return out


def dots(topo,nt,rate):
    # Illustrative ten-dot chain. Energies in meV, lengths in mean dot spacings.
    freq = 32/22
    length = 10*pi/freq
    n = 10
    t = [39.,55.] if topo else [55.,39.]
    d = [8/7,6/7] if topo else [6/7,8/7]
    es = diagonalize([t[j%2] for j in range(n-1)])
    # Propagate B+iD by linearity. B and D are separately Hermitian.
    rho = [[sum(v[i]*v[j] for e,v in es[:4]) + 1j*es[4][1][i]*es[4][1][j]
            for j in range(n)] for i in range(n)]
    dt = length/nt
    w = [.7845136104775573,.23557321335935813,-1.177679984178871]
    seq = [dt*x for x in w+[1-2*sum(w)]+w[::-1]]
    # Evaluate every analysis choice from the same velocity samples.
    # Changing the Fourier window never changes the pulse in field().
    cases=[(p,q) for p in (2,3,4) for q in range(11,22)]
    amp = [0j]*len(cases)
    diff = [0j]*len(cases)
    def field(time):
        return .4*sin(time*pi/length)**2*sin(freq*time)
    stages = []
    shift = 0.
    for h in seq:
        stages.append((shift+h/2,exp(-.6582119569*rate*h/2),
                       [(p,cos(t[p]*a),1j*sin(t[p]*a)) for p,a in [(0,h/2),(1,h),(0,h/2)]]))
        shift += h
    def damp(weight):
        if rate:
            for j,row in enumerate(rho):
                old = row[j]
                for i in range(n):
                    row[i] *= weight
                row[j] = old
    for it in range(nt):
        time = it*dt
        current = 0j
        for p in (0,1):
            H = -t[p]*cmath.exp(1j*d[p]*field(time))
            for j in range(p,n-1,2):
                current += 1j*d[p]*(H*rho[j+1][j]-H.conjugate()*rho[j][j+1])
        for z,(window,q) in enumerate(cases):
            pref = q*freq*sin(pi*it/nt)**window/nt*cmath.exp(1j*q*freq*time)
            amp[z] += pref*current.real
            diff[z] += pref*current.imag
        for offset,weight,rot in stages:
            damp(weight)
            A = field(time+offset)
            for p,c,s in rot:
                phase = cmath.exp(1j*d[p]*A)
                f,b = s*phase,s*phase.conjugate()
                for j in range(p,n-1,2):
                    left,right=rho[j],rho[j+1]
                    for k in range(n):
                        x,y = left[k],right[k]
                        left[k],right[k] = c*x+f*y,b*x+c*y
                    for row in rho:
                        x,y = row[j],row[j+1]
                        row[j],row[j+1] = c*x+f.conjugate()*y,b.conjugate()*x+c*y
            damp(weight)
    assert abs(sum(rho[i][i] for i in range(n))-(4+1j))<1e-9
    answer={}
    for window in (2,3,4):
        for subset in ("odd","all"):
            ix=[i for i,(p,q) in enumerate(cases)
                if p==window and (subset=="all" or q%2)]
            assert len(ix)==(11 if subset=="all" else 6)
            answer[window,subset]=[sum(abs(amp[i]+occ*diff[i])**2 for i in ix)
               for occ in (0,1,tanh(splitting(5,39,55)/(kb*1000*77)))]
    return answer


def run_dots():
    print("InAs-scale toy model: splitting meV, pulse ps",splitting(5,39,55)*2,10*pi*22/32*.6582119569)
    print("gamma steps power lines  trivial full one thermal one/trivial one/full thermal/full")
    estimates={}
    for rate in (0.,1.):
        for nt in (8192,16384):
            t0 = dots(False,nt,rate)
            f0 = dots(True,nt,rate)
            for case,(f,s,r) in f0.items():
                t=t0[case][1]
                vals=(t,f,s,r,s/t,s/f,r/f)
                estimates[rate,nt,case]=vals
                print(rate,nt,*case,*(f"{x:.8g}" for x in vals))
    err=max(abs(x/y-1) for (rate,nt,case),vals in estimates.items() if nt==8192
            for x,y in zip(vals,estimates[rate,16384,case]))
    print("max fractional step change among all dot yields and ratios",format(err,'.7g'))
    # Expose the unstable tiny zero-rate trivial denominator.
    # Only the ratios used in the paper are required to be stable.
    err2=max(abs(vals[j]/estimates[rate,16384,case][j]-1)
             for (rate,nt,case),vals in estimates.items() if nt==8192
             for j in ([4,5,6] if rate else [5,6]))
    print("max fractional change in quoted ratios: one/full, thermal/full and one/trivial at 1/ps",format(err2,'.7g'))
    print("Caution: no precision claim for trivial denominator at zero rate.")
    assert err2<3e-5
    for case in f0:
        gamma0,gamma1=(estimates[rate,16384,case][5] for rate in (0.,1.))
        print("crosses unity",*case,gamma0<1<gamma1)
        assert (gamma0<1<gamma1)==(case[0]==2 or case[1]=="all")


if __name__=="__main__":
    print("N  splitting (eV)   fixed-one contrasts at 4K/77K/300K")
    for M in (6,8,10,12,16,20,30,50):
        print(2*M,f"{2*au*splitting(M):.9g}",*(f"{thermal(M,t):.7g}" for t in [4,77,300]))
    coarse = calc(10,8192)
    fine = calc(10,16384)
    err = max(abs(x/y-1) for x,y in zip(coarse,fine))
    print(f"maximum fractional step change for H11 filling ratios and six-line figures {err:.6g}")
    plus = propagate(8,True,4096,1,True,True)
    minus = propagate(8,True,4096,-1,True,True)
    mismatch = max(abs(up-low) for (up,_,_),(_,low,_) in zip(plus,minus))
    p = max(abs(up+low) for up,low,_ in plus)
    print(f"distorted case reversal residual {mismatch:.3g}, raw pair sum peak {p:.6g}")
    assert mismatch<1e-11 and p>1e-10
    assert err<1e-4
    run_dots()
    print("PASS")
