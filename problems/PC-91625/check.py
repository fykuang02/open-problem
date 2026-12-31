from math import comb,exp,log,pi,erfc,sqrt
for k in range(1,65):
    total=0
    for j in range(k//2+1):
        a,b=comb(2*k,k+2*j),comb(2*k,k+2*j+2)
        total+=a-b
        assert (a-b)*(k+2*j+1)*(k+2*j+2)==a*(4*j+2)*(2*k+1)
    assert total==comb(2*k,k)
def normalized(k,u):
    theta=4+u/sqrt(k)
    z=0.
    l=log(comb(2*k,k))-k*log(4)
    for j in range(k//2+1):
        d=(4*j+2)*(2*k+1)/((k+2*j+1)*(k+2*j+2))
        z+=d*exp(l+theta*j*(j+1)/k)
        if j<k//2:l+=log((k-2*j)*(k-2*j-1)/((k+2*j+1)*(k+2*j+2)))
    return z
for u in [-2,0,2]:
    limit=sqrt(6)/2*exp(3*u*u/32)*erfc(-sqrt(6)*u/8)
    vals=[normalized(k,u) for k in [256,4096,16384]]
    print('u',u,'normalized partitions',*(round(x,7) for x in vals),'limit',round(limit,7))
    assert abs(vals[-1]-limit)<abs(vals[0]-limit)
