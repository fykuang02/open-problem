from math import cos, pi, acos

# A nontrivial convex combination with leftover mass at zero.
components = [(0.4, 1, 0.2), (0.3, 2, 0.9), (0.25, 5, -1)]
size = 20000
angles = [2*pi*j/size for j in range(size)]
f = [sum(w*cos(n*n*t+a) for w,n,a in components) for t in angles]
for test in [lambda x:x, lambda x:x*x, lambda x:max(0,abs(x)-0.8)]:
    left = sum(map(test,f))/size
    right = sum(test(cos(t)) for t in angles)/size
    assert left <= right + 1e-7
    print('mixture and arcsine means %.7f %.7f' % (left,right))
for alpha in (0.01,0.03,0.05):
    bad = sum(abs(x)>=1-2*alpha for x in f)/size
    bound = 4*acos(1-4*alpha)/pi
    assert bad <= bound
    print('tail and upper bound %.6f %.6f' % (bad,bound))
