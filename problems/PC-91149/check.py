from math import sqrt
p=(3-sqrt(5))/2
def A(x): return (x-p*p)/(p-p*p)
for b in (.16,p,.66,.98):
    g=1.
    P=b
    ratio=A(P)
    for n in range(80):
        g*=P
        F=p+p*p-p**3/P
        P=F-(n%2+1)*1e-6
        ratio*=A(P)/A(F)
    err=abs(ratio/A(P)-g/p**80)
    assert err<1e-11
    h=lambda n:A(b)+(1-A(b))*p**n
    tot=sum(p**n/(p*h(n)*h(n+1)) for n in range(80))
    assert abs(tot-1/(b-p*p))<1e-10
    print('b %.7f perturbed product error %.3g collinear time %.9f'%(b,err,tot))
