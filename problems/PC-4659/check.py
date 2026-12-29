from math import log, lgamma
def exact_log_majorant(d,k,C,D,v):
    s=(k+1)*log(d)/2+1.5*log(log(d))+D+v
    z=d*s
    # log(m+d) without exponentiating v/2
    from math import exp
    a=log(C+1)+k*log(d)+v/2
    b=a+log(1+d*exp(-a))
    rate=d/z-1+d/(2*z*(log(z)+s))
    assert rate <= -0.5
    return (log(2)+(d+1)*log(2)/2+d*log(d)-lgamma(d+2)+
            d*log(z)-z+d/2*(log(2)+b-log(d)+log(log(z)+s)))/d
for k in (1,2,3):
    for d in (5,10,100,1000,1000000):
        vals=[exact_log_majorant(d,k,1,14,v)+v/4 for v in (0,1,2,5,50,1000)]
        assert max(vals)<-1
        print('k,d,max log bound/d plus v/4 on grid',k,d,round(max(vals),5))
