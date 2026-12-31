from fractions import Fraction as F
for p in range(1,101):
    k=2*p+6
    q=16*(p+2)
    s=2*k+4
    assert -k+F(4+4*s,16)==-p-F(7,4)
    assert 1-F(q,16)<-p
    assert 1-F(2*q+6,2)<-q
# Exact comparison behind the Fourier-weight estimate for scaled integer modes.
# For lambda_k=c*k*k the two ratios are bounded by 2*(1+c*(k-l)**2).
c=F(5,2)
for k in range(-12,13):
    for l in range(-12,13):
        for d in [0,1,7,100]:
            upper=2*(1+c*(k-l)**2)
            assert (1+d*d+c*k*k)/(1+d*d+c*l*l)<=upper
print('powers p=1..100, finite Fourier ratio tests passed')
