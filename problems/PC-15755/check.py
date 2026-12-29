from math import gamma,pi,isclose,sin,cos
def sphere(j):
    return 2*pi**((j+1)/2)/gamma((j+1)/2)

def trap(g,b,n=10000):
    return b/n*(sum(g(b*j/n) for j in range(1,n))+0.5*(g(0)+g(b)))

def overlap(s):
    return pi*(4+s)*(2-s)**2/12
def base(s):
    return 4*pi*s*s*overlap(s)
target=(4*pi/3)**2
assert isclose(trap(base,2),target,rel_tol=1.e-11)
for r in [1,2,3,5]:
    d=r+3
    ratio=sphere(r-1)/sphere(d-1)
    # z=sin(theta), w/t length z.
    g=lambda th: sin(th)**2*cos(th)**(r-1)
    norm=4*pi*ratio*(4*trap(g,pi/2)-trap(g,pi/2,5000))/3
    assert isclose(norm,1.,abs_tol=1.e-10)
    for t in [8,16,32]:
        obs=trap(lambda s:base(s)*(1-s*s/(t*t))**((r-2)/2),2)
        assert abs(obs/target-1)<8/t**2
    print("r",r,"scaled limit",format(ratio*target,".8f"),"t=32",format(ratio*obs,".8f"))
for p in range(2,6):
    for m in range(2,4*p+1):
        q=2*p-(m-1)/2
        for L in [4,7,10]:
            val=sum(2**(-i*q) for i in range(L,300))
            assert isclose(val,2**(-L*q)/(1-2**(-q)),rel_tol=1e-12)
print("all subcritical shell sums passed")
