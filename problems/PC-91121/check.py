from math import comb

# Check the exact subset inversion and the factor in the low-order bound.
for k in range(1,11):
    values = [((i*i+17*i+9)%23)-11 for i in range(2**k)]
    z = values[:]
    for j in range(k):
        for i in range(2**k):
            if (i>>j)&1:
                z[i] -= z[i^(1<<j)]
    assert sum(z) == values[-1]
    assert sum(comb(k,t)*2**t for t in range(k+1)) == 3**k
print('Boolean inversion and majorant checked for list lengths 1 through 10')
for u in (2,5,10,25):
    r = 1
    while (u+1)**r <= (2*r+1)**3*u**r:
        r += 1
    print('delta 1/%d shell radius cap %d' % (u,r))
