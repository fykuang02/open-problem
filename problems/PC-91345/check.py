"""Central radii certificate. Python 3, integer arithmetic only."""
from math import factorial
S=10**18
N=1024
def loglb(n,d):
    # n/d in [1,2]. Positive atanh series. S*tail < 1.
    assert d<=n<=2*d
    u=n-d
    v=n+d
    return sum((2*S*u**j)//(j*v**j) for j in range(1,40,2))
def C2(i):
    # bounds on S*c2 at i/N, with right limit at 2
    if i<=3*N:
        l=loglb(i-N,N)
        return (S-l-22)*N//i,(S-l)*N//i+1
    l=loglb(2*N,i-2*N)
    base=S*(4*N-i)//(i-2*N)
    return max(0,(base-l-22)*N//i),(base+1-l)*N//i+1
def pack(ints):
    return int.from_bytes(b''.join(i.to_bytes(16,'little') for i in ints),'little')
def convolve(a,j):
    assert max(a)<=2*S and 4*N*N*S<2**128
    poly=pack(a)*pack([2*(N-k)-1 for k in range(N)])
    at=poly.to_bytes(16*j*N,'little')
    return [int.from_bytes(at[i:i+16],'little') for i in range(0,len(at),16)]
def kernels():
    data=[[(S*N//(i+1),S*N//i+1) for i in range(N,2*N)],
          [(C2(i+1)[0],C2(i)[1]) for i in range(2*N,4*N)]]
    for j in range(3,7):
        ext=[(0,0)]+data[-1]+[(0,0)]
        l=convolve([min(a[0],b[0]) for a,b in zip(ext,ext[1:])],j)
        h=convolve([max(a[1],b[1]) for a,b in zip(ext,ext[1:])],j)
        data.append([(l[k]//(2*(i+1)*(i+1-2*N)),h[k]//(2*i*(i-2*N))+1)
                     for k,i in enumerate(range(j*N,2*j*N))])
    return data
def weights(data,p):
    # p in ten-thousandths
    assert 0<=p<=4000
    h=10000*N
    e=sum(S*p**i//(h**i*factorial(i)) for i in range(7))
    # error of exponential truncation below 1/S
    assert 2*S*p**7<h**7*factorial(7)
    ex=[(S,S)]
    for i in range(12*N):
        l,u=ex[-1]
        ex.append((l*e//S,u*(e+8)//S+1))
    terms=[]
    for j,arr in enumerate(data,1):
        terms.append([(l*ex[i][0]//(S*N),u*ex[i+1][1]//(S*N)+1)
                    for i,(l,u) in enumerate(arr,j*N)])
    return terms
def coeff(terms,k=0,m=0):
    # S*integrals x^k j^m. The tail uses e^.8 < 3.
    v=[0]*(12*N)
    L=U=0
    for j,arr in enumerate(terms,1):
        for i,(l,u) in enumerate(arr,j*N):
            l=l*i**k*j**m//N**k
            u=u*(i+1)**k*j**m//N**k+1
            v[i]+=(-1)**j*l
            L+=l
            U+=u
    tail=sum(u for l,u in terms[-1])
    # weighted mass ratio <= 3/(2 j(j-2)), j>=7. For k+m<=2
    # the envelope (2j)^k j^m increases by at most (7/6)^2.
    assert k+m<=2
    U+=tail*12**k*6**m//15+1
    return v,U-L,U
def fourier(v,y):
    # y in ten-thousandths, angle y/(2N*10000)
    d=2*N*10000
    assert 0<=y<=120000 and 2*S*y**9<d**9*factorial(9)
    a,b=[sum((-1)**(j//2)*(S*y**j//(d**j*factorial(j))) for j in range(k,9,2)) for k in (0,1)]
    c=(a*a-b*b)//S
    d=2*a*b//S
    X=Y=0
    for z in v:
        X+=z*a
        Y-=z*b
        a,b=(a*c-b*d)//S,(b*c+a*d)//S
    return X//S,Y//S
data=kernels()
terms=weights(data,4000)
v,err,U=coeff(terms)

def sup(terms,k,m):
    return coeff(terms,k,m)[2]
def bound(terms,k,m,lim100):
    assert 103*sup(terms,k,m) < lim100*S
# These include the allowance r<=1.004 via an extra 3 percent.
bound(terms,0,0,220)
bound(terms,0,1,330)
assert sup(terms,1,0)<42*S//10
tail=sum(u for z in terms[2:] for l,u in z)+sum(u for l,u in terms[-1])//15+1
assert 103*tail<12*S
def error(e,u):
    # midpoint sinc error <= 6/N^2, plus fixed-grid trigonometric rounding
    assert u<10*S
    return e+6*u//N**2+10**10
assert error(err,U)<S//200
P=[]
for y in range(0,120001,500):
    X,Y=fourier(v,y)
    P.append((S-X,-Y))
assert P[0][0]>0 and P[-1][0]>0 and not P[0][1]
assert min(max(abs(x),abs(y)) for x,y in P)>37*S//100
winding=0
for (x,y),(u,v) in zip(P,P[1:]):
    assert v and (x-u)**2+(y-v)**2<(22*S//100)**2
    if y*v<0:
        assert x*u>0
        if x<0:winding+=1 if y>0 else -1
assert winding==-1
print("Half-line winding -1, certified pole count 2 on Re(w) >= -0.4")
near=weights(data,2150)
for k,m,lim in [(0,1,220),(2,0,610),(1,1,460),(0,2,360)]:
    bound(near,k,m,lim)
central=weights(data,2043)
for k,m,x,y,radius in [(0,0,100,0,31),(1,0,175,-3,120),(0,1,132,23,100)]:
    v,e,u=coeff(central,k,m)
    X,Y=fourier(v,23487)
    r=radius*S//10000-error(e,u)
    assert r>0 and (X-x*S//100)**2+(Y-y*S//100)**2<r*r
print("Local pole disk and derivative bounds passed")
