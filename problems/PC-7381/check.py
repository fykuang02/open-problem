from math import hypot, sqrt, log

def green(R, source):
    sites = [(x,y) for x in range(1-R,R) for y in range(1-R,R)
             if x*x+y*y < R*R]
    neighbors = {s:[t for t in [(s[0]+1,s[1]),(s[0]-1,s[1]),
                     (s[0],s[1]+1),(s[0],s[1]-1)] if t[0]**2+t[1]**2<R**2] for s in sites}
    def solve(rhs):
        v = dict.fromkeys(sites,0.0)
        for _ in range(20000):
            err = 0.0
            for s in sites:
                target = rhs(s)+0.25*sum(v[t] for t in neighbors[s])
                err = max(err,abs(target-v[s]))
                v[s] += 1.65*(target-v[s])
            if err < 1e-11:
                break
        assert err < 1e-11
        return v
    h = solve(lambda s:1)
    g = solve(lambda s:int(s==source))
    assert all(R*R-x*x-y*y-1e-6 <= h[x,y] <= (R+1)**2-x*x-y*y+1e-6 for x,y in sites)
    return len(sites)*min(g[s]/h[s] for s in sites)

for R in [8,16,24]:
    for y in [(0,0),(R//2,0)]:
        r = hypot(*y)/R
        print("R",R,"source",y,"minimum %.7f limit %.7f"%(green(R,y),(1-r)/(1+r)))
for d in [2,3,6]:
    for j in range(9):
        r = j/10
        for i in range(1,20):
            for c in [-1,-.5,0,.5,1]:
                z = i/20
                A,D = z*z+r*r-2*r*z*c, 1-2*r*z*c+r*r*z*z
                if A < 1e-6:
                    continue
                integral = log(D/A) if d==2 else (D**(1-d/2)-A**(1-d/2))/(1-d/2)
                assert integral/(1-z*z)+1e-11 >= (1-r)/(1+r)**(d-1)
print("Continuum ratio lower bounds passed.")
