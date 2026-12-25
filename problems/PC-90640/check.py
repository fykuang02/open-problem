"""Integer certificate. Run with CPython 3. No external data or libraries."""
if not __debug__:
    raise RuntimeError("Enable assertions")
def canon(w):
    m = {}
    return tuple(m.setdefault(abs(q), (1 if q>0 else -1)*(1+len(m)))*(1 if q>0 else -1) for q in w)
def step(w):
    d=[0]*4
    for j in w[::-1]:
        d[abs(j)]+=1 if j>0 else -1
        if not any(d):return False
    return True
moves=(-1,1,-2,2,-3,3)
def extend(w):
    return [canon(w+(q,)) for q in moves if step(w+(q,))]
v={()}
for h in range(1,8):
    v={y for w in v for y in extend(w)}
assert len(v)==1832
edges={w:[canon(t[1:]) for t in extend(w)] for w in v}
z=dict.fromkeys(v,1)
for _ in range(30):
    z={w:sum(z[t] for t in edges[w]) for w in v}
assert all(50*sum(z[t] for t in edges[w]) < 239*z[w] for w in v)
print("Walk memory 7, states",len(v),"growth < 239/50")

S=10**12
def up(n,d): return (n+d-1)//d
def el(x):  # floor-rounded lower bound of S*exp(x/S)
    assert 0<=x<=S//2
    y=term=S
    for j in range(1,14):
        term=term*x//(S*j)
        y+=term
    return y
def eu(x): return el(x)+128

# 3p-p^3-1 at p=.3473
assert 3*3473*10**8-3473**3>10**12
assert 1000000*(el(444*S//1000)-S)>103*3473*el(444*S//1000)
for i,j in [(230,10000),(242,9715)]:
    e=eu(i*S//1000)
    assert (e-S)*j*239 < e*50*10000

N=2000
step=S//(2*N)
assert step*2*N==S
def gain(t,r,loss,upper):
    # product t*r is exact on the grid
    x=t*r//S
    if upper:
        Z=t*x//S
        F=2*x*S//eu(2*x)
        E=el(x)
        return up((S-2*r)*(S-Z)**8*(S-F)**2,(E-Z)**8*(E-F)**2)
    Z=up(t*x,S)
    F=up(2*x*S,el(2*x))+up(loss*S,t)
    E=eu(x)
    assert Z<S and F<S
    return (S-2*r)*(S-Z)**8*(S-F)**2//((E-Z)**8*(E-F)**2)
def bound(a,b):
    loss=up(3*(eu(b)-S),100)
    acc=integral=0
    for j in reversed(range(N)):
        r=j*step
        R=r+step
        # upper integral of K on current bin, including a full step
        g=gain(a,r,0,True)
        l=2*r*a//S
        acc+=up(10*b*b*g*(S+l//2),S*(S+l)**2*(2*N))
        # lower integral of t*g/M on current bin
        g=gain(b,R,loss,False)
        m=up(R*b*b,S*S)
        n=up(2*R*b*b,S*(b-loss))
        integral+=g*S**11//((S+m)**8*(S+n)**2*(S+acc)*(2*N))
    return integral*a*a//(S*(eu(a)-S))
for left,right,threshold in [(460,484,28500000000),(484,888,29127000000)]:
    bounds=[bound(i*S//2000,(i+1)*S//2000) for i in range(left,right)]
    print("beta grid",left,right,"/2000, guaranteed minimum",min(bounds),"/",S)
    assert min(bounds)>threshold
assert 29127*103>3000000
print("Relative margin 3/100 certified.")
