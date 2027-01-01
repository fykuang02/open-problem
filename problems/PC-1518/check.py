from math import pi, cosh, sinh, comb
N, K = 24, 0.7
V = 4*pi*4/K**2
def area(r):
    return 2*pi*(cosh(K*r)-1)/K**2
v = area(0.55)

def response(r, law):
    W = V-area(r)
    p, m = [], []
    for k in range(N+1):
        total = moment = 0.0
        for weight, mass in law:
            u = (1-mass)*W/(V-v)
            prob = weight*comb(N,k)*u**k*(1-u)**(N-k)
            total += prob
            moment += prob*(N-k)*mass/(1-u)
        p.append(total)
        m.append(moment/total)
    mu = N*sum(w*a for w,a in law)
    q = sum(t*(x-mu)**2 for t,x in zip(p,m))
    # H_k = p_k k! / W^k. The posterior depends only on k.
    J = sum((k+1)*p[k+1]/W*(m[k+1]-m[k])**2 for k in range(N))
    loss = 2*pi*sinh(K*r)/K*J
    # Projection on the number in the concentric exterior annulus.
    f = (area(r+0.1)-area(r))/W
    mean = sum(t*k*f for k,t in enumerate(p))
    var = sum(t*(k*f*(1-f)+(k*f-mean)**2) for k,t in enumerate(p))
    cov = sum(t*(m[k]-mu)*(k*f-mean) for k,t in enumerate(p))
    assert q*var >= cov**2-1e-13
    return q,loss

for law in [[(1,v/V)],[(0.37,0.002),(0.63,0.04)]]:
    for r in (0.72,1.04,1.36,1.75):
        q, loss = response(r,law)
        h = 0.0002
        a,b,c,d = (response(r+j*h,law)[0] for j in (-2,-1,1,2))
        fd = (-a+8*b-8*c+d)/(12*h)
        assert abs(fd-loss) < 1e-8
        if len(law)==1:
            assert abs(q-N*v*v*(1/area(r)-1/V)/V) < 1e-12
        print(len(law),r,q,loss,abs(fd-loss))
