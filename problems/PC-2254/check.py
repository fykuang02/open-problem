from math import isqrt,pi
def volume(R):
    return sum(2*isqrt(R*R-i*i-j*j)+1 for i in range(-R,R+1)
        for j in range(-isqrt(R*R-i*i),isqrt(R*R-i*i)+1))
def exits(R):
    # Last x in each (y,z) line. One exit per line for displacement (1,0,0).
    return sum(2*isqrt(R*R-j*j)+1 for j in range(-R,R+1))
for R in (12,36,108,324):
    q=exits(R)/R**2
    assert abs(q-pi)<6/R
    print(R,volume(R),exits(R),'scaled',round(q,6))
def energy(s,t):
    return s*(t-3)**2+t*(s-3)**2
assert energy(1,1)-energy(0,1)-energy(1,0)+energy(0,0)==-10
print('mixed energy / A = -10')
