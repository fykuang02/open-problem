from math import exp, expm1, log, log1p

# Parameterize the budget by B and compare the analytic dual to quadrature.
alpha = (.52,.28,.20)
B = 12.
s = 2*sum(log1p(B*a) for a in alpha)
ls = [log1p(B*a)/s for a in alpha]
Z = 2*B/s
w = 2*sum((expm1(s*l)-s*l)/s**2 for l in ls)/Z
c = 4*w/s
assert abs(sum(ls)-.5)<1e-14
assert all(abs(2*expm1(s*l)/(s*Z)-a)<1e-14 for a,l in zip(alpha,ls))
def distance(x,y):
    return min(abs(x-y),1-abs(x-y))
xs = [2*sum(ls[:j])+l for j,l in enumerate(ls)]
def partition(xs,n=50000):
    return sum(exp(s*max(l-distance((k+.5)/n,x) for l,x in zip(ls,xs))) for k in range(n))/n
assert abs(partition(xs)-Z)<1e-6
print('normalized budget %.8f transport %.8f'%(c,w))
print('half lengths',*(round(l,8) for l in ls))
for eps in (.01,.03,.07):
    actual = log(Z/partition([xs[0]+eps,*xs[1:]]))
    lower = s/Z*min(ls[0],ls[1],eps/2)**2
    assert actual > lower
    print('short gap %.3f dual loss %.8f floor %.8f'%(eps,actual,lower))
