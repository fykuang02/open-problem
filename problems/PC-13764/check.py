"""Test box surface counting and the asymptotic parameter balances."""
from math import ceil,log
for d in range(1,7):
    for a in range(1,30):
        for w in range(1,15):
            layer=(2*(a+w)+1)**d-max(0,2*(a-w)+1)**d
            assert layer<=4*w*d*(2*(a+w)+1)**(d-1)
    for i in [100,1000,10000,100000,10**6]:
        b=q=ceil(i*log(i))
        v=(i-1)**(2*d+1)*log(i-1)**(2*d)
        moment=(1+q)**(d-1)*b**(d+1)/v
        duhamel=(b*log(i))**(d+1)/v
        assert 1<=i*moment<1.5
        assert 1<=duhamel*i**d/log(i)**2<1.5
    print("d",d,"normalized step and cutoff",round(i*moment,6),round(duhamel*i**d/log(i)**2,6))
