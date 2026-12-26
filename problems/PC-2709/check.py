"""Independent full-line integration of the two finite-field mode densities. J=1."""
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad

def modes(h,order):
    b=h/2
    z,w=roots_legendre(order)
    y=np.tan(np.pi*z/2)
    dy=w*(np.pi/2)*(1+y*y)
    chi=2*np.cosh(h)+1
    weights=np.zeros(2)
    current=np.zeros(2)
    for arr in np.array_split(np.arange(1,int(20/b)+1,dtype=float),int(20/b/512)+1):
        s=arr[:,None]
        n=np.sinh(b)*np.sinh(h)/(np.sinh((s+1)*b)*np.sinh((s+2)*b))
        m=((s+1)/np.tanh((s+1)*b)+(s+2)/np.tanh((s+2)*b)
           -1/np.tanh(b)-2/np.tanh(h))/(4*(1-n))
        for a in range(2):
            l=s+a
            u=l*y
            c=np.sinh((l+2)*b)/np.sinh(l*b)
            A,B=(c,1) if a==0 else (1,1/c)
            def pair(j):
                d=u*u+(j/2)**2
                K=j/(2*np.pi*d)
                return K,-2*u*K/d
            K,dK=pair(l)
            Q,dQ=pair(l+2)
            F=(A*K-B*Q)/chi
            v=(A*dK-B*dQ)/(chi*F)
            assert np.all(F>0)
            prob=n*(1-n)*m**2*F*l*dy
            weights[a]+=np.sum(prob)
            current[a]+=np.sum(prob*v*v)
    e=np.exp(h)
    target=(e+1/e)/(4*chi)-((e-1/e)/(2*chi))**2
    assert abs(sum(weights)-target)<1e-9
    return weights,current/h**2

def main():
    for h in [.08,.02,.005,.00125,.0003125]:
        a,b=modes(h,80)
        if h==.02:
            A,B=modes(h,144)
            assert max(abs(A-a))+max(abs(B-b))<1e-8
        print('h %.7f  susceptibility %.8f %.8f  D_a/h^2 %.8f %.8f'%(h,*a,*b))
        if h<.08:
            slope=(b-prev)/np.log(4)
            print('  two-scale log slopes %.8f %.8f'%tuple(slope))
        prev=b
    assert max(abs(slope-2/27))<7e-5 and abs(sum(slope)-4/27)<1e-6
    assert max(abs(a-1/12))<1e-4
    k=quad(lambda y: (4*y)**2/(6*np.pi*(y*y+.25)**4),-np.inf,np.inf)[0]
    weight=quad(lambda x:(x/np.tanh(x)-1)**2/(np.sinh(x)**2*np.tanh(x)),0,30)[0]
    assert abs(k-16/3)<1e-10 and abs(weight-.25)<1e-10
    print('velocity integral %.9f, weight integral %.9f'%(k,weight))
if __name__=='__main__':
    main()
