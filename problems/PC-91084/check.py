"""Integer certificate for the quartic-root diameter cutoff."""
from math import lcm, factorial

H, S, Q = 16, 256, 100000
def barrier(delta, dist):
    # integral from 0 to delta/S of t times three linear factors
    # factors (m + sign*t) in scaled coordinates.
    a = [1]
    for m, sign in dist:
        a = [m*x + sign*y for x,y in zip(a+[0],[0]+a)]
    integral = sum((60//(j+2))*x*delta**(j+2) for j,x in enumerate(a))
    return 7*integral > 22*60*S**5

def advance(x,i,step):
    if i+step not in range(4):
        return 0
    cap = abs(x[i+step]-x[i])
    dist = [(abs(x[j]-x[i]), 1 if (j-i)*step<0 else -1)
            for j in range(4) if j!=i]
    if not barrier(cap,dist):
        return None
    lo, hi = 0,cap
    while lo+1<hi:
        mid = (lo+hi)//2
        if barrier(mid,dist):
            hi = mid
        else:
            lo = mid
    return hi

def cost(g):
    x = [0]
    for gap in g:
        x.append(x[-1]+(gap*S)//H)
    left = [advance(x,i,-1) for i in range(4)]
    right = [advance(x,i,1) for i in range(4)]
    dp=[0]+[99*Q]*4
    for i in range(4):
        for j in range(i,4):
            k=j-i+1
            if k==4 or left[i] is None or right[j] is None:
                continue
            w=1
            for l in range(i):
                w*=x[i]-x[l]-left[i]
            for l in range(j+1,4):
                w*=x[l]-x[j]-right[j]
            if w<=0:
                continue
            num = k*4**(k+1)*S**(4-k)*Q**(k+1)
            lo,hi=0,99*Q
            while lo+1<hi:
                mid=(lo+hi)//2
                if mid**(k+1)*w>=num:
                    hi=mid
                else:
                    lo=mid
            dp[j+1]=min(dp[j+1],dp[i]+hi)
    return dp[4]

def bound(n):
    return max((cost((i,n-i-k,k)),(i,n-i-k,k)) for i in range(n+1)
               for k in range(min(i,n-i)+1))

def trial():
    D, r0 = 150*10**5, 31
    # phase at (31/10)t written as t times a quadratic in t^2, divided by D
    poly = [183*r0*10**4, -170*r0**3*10**2, 30*r0**5]
    J = 118
    denom = lcm(*range(1,5*J+2))
    weight = D**J*factorial(J)
    scale = denom*weight
    total = 0
    a = [1]
    for j in range(J+1):
        if j%2==0:
            total += (-1)**(j//2)*weight*sum(x*(denom//(1+j+2*i))
                                             for i,x in enumerate(a))
        if j<J:
            weight //= D*(j+1)
            b = [0]*(len(a)+2)
            for i,x in enumerate(a):
                for k,c in enumerate(poly):
                    b[i+k]+=c*x
            a=b
    assert weight==1
    # doubled integral on [0,3.1] > 3.93 and exterior derivative > 60
    assert 620*total > 393*scale
    assert 50*31**4-170*31**2*100+61*10000>60*500000
    print("trial > 3.93 - 4/60 > 3.86")

trial()
m,g = bound(133)
print("worst upper bound",m,"/",Q,"at gap indices",g)
assert 100*m<386*Q
assert 100000*m<=384337*Q
