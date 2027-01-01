"""Independent finite matching checks for PC-91246. Only dependency: mpmath."""
from mpmath import mp
import mpmath
mp.dps=80

def current(a,H,f):
    """Return (J,f dJ/df) from the two ODEs, without a limiting kernel."""
    k=mp.sqrt(f)
    M=mp.matrix(7); L=mp.matrix(7); rhs=mp.matrix(7,1);rhs[6]=1
    for branch,(width,F) in enumerate(((a,H/a),(1-a,-H/(1-a)))):
        c=F/k; R=mp.sqrt(c*c+6)
        theta=mp.acos((mp.mpf('4.5')*c-c**3)/R**3)/3
        # The first three rows match at the minimum and the next at the maximum.
        sign=1-2*branch
        for j in range(3):
            col=3*branch+j
            y=(2*R*mp.cos(theta+2*mp.pi*j/3)-c)/3
            assert abs(y**3+c*y*y-2*y-c)<10000*mp.eps*(1+abs(c)**3)
            dy=c*(y*y-1)/(2*(3*y*y+2*c*y-2))
            rate=abs(y)*k
            dr=rate*(mp.mpf('0.5')+dy/y)
            e=mp.exp(-rate*width);de=-dr*width*e
            for end in (0,1):
                scale,ds=(1,0) if end==int(y>0) else (e,de)
                for row,(z,dz) in enumerate(((1-y*y,-2*y*dy),(1,0),(y,dy))):
                    t=3*(end^branch)+row
                    M[t,col]=sign*scale*z
                    L[t,col]=sign*(ds*z+scale*dz)
            M[6,col]=(1-e)/rate
            L[6,col]=-de/rate-M[6,col]*dr/rate
        for t in (0,1,3,4):M[t,6]-=sign/F
        M[6,6]-=width/F
    u=mp.lu_solve(M,rhs)
    du=mp.lu_solve(M,-L*u)
    return u[6]/2,du[6]/2

def peak(a,H,guess):
    t=mp.log(guess);D=lambda t:current(a,H,mp.exp(t))[1]
    scale=abs(D(t-mp.mpf('.25')))+abs(D(t+mp.mpf('.25')))
    assert scale>0
    t0=mp.findroot(lambda y:D(y)/scale,(t-mp.mpf('.12'),t+mp.mpf('.12')),tol=mp.mpf('1e-37'),maxsteps=22)
    assert abs(D(t0))<scale*mp.mpf('1e-31')
    assert D(t0-mp.mpf('.1'))>0>D(t0+mp.mpf('.1'))
    f=mp.exp(t0)
    return f,current(a,H,f)[0]

def probe():
    print('mpmath',mpmath.__version__,'digits',mp.dps)
    for A,h,g in [('0.17','0.02','10'),('0.499999','0.001','100'),('0.025','7','800'),('1e-5','7','1e6'),('0.35','140','1e4')]:
        a,H,f=map(mp.mpf,(A,h,g))
        v,d=current(a,H,f);step=mp.mpf('1e-20')
        fd=(current(a,H,f*mp.exp(step))[0]-current(a,H,f*mp.exp(-step))[0])/(2*step)
        assert abs((fd-d)/d)<mp.mpf('1e-27')
        assert abs((current(1-a,H,f)[0]+v)/v)<mp.mpf('1e-41')
    print('Five rate-derivative and reflection tests passed')
    print('H | a | a f_peak | C0 | C1 | error after two terms | error/a | [2J_peak - two terms]/a')
    for h in ['0.001','1','4','12','30']:
        H=mp.mpf(h)
        L=mp.coth(H/2)-2/H
        mu=mp.tanh(H/4)+4/H
        c=5*H/(8*L)
        Z=H/(1-mp.exp(-H))
        T=3*H**2*mp.coth(H/4)/4-H**3*mp.csch(H/4)**2/16
        P=L/8+Z**2*mp.quad(lambda s: (1-s)*abs(1-s)*mp.exp(-H*s)*min(s,2-s),[0,1,2])/2
        y=mp.sqrt(2*c)
        c1=y*(P*y**2-T/y**2)/L
        last=None
        for av in ['1e-4','1e-6','1e-8']:
            a=mp.mpf(av);f,J=peak(a,H,c/a)
            pred=H-4/mu-4*mp.sqrt(5*H*L*a)/mu**2
            dev=a*f-c-c1*mp.sqrt(a)
            err=abs(dev)
            assert err<abs(a*f-c)
            if last is not None:assert err<last/25
            last=err
            print(h,av,*[mp.nstr(z,12) for z in (a*f,c,c1,dev,dev/a,(2*J-pred)/a)])
    print('Fixed shapes at weak and strong barriers. Columns: a, H, sampled signs.')
    for av,Hv in [('0.01','0.01'),('0.25','0.05'),('0.49999999','0.001'),('0.1','80'),('0.3','200'),('0.45','250')]:
        a=mp.mpf(av);H=mp.mpf(Hv)
        signs=''
        for i in range(-8,25):
            J,D=current(a,H,mp.power(10,mp.mpf(i)/2))
            assert J>0 and D!=0
            signs+='+' if D>0 else '-'
        print(av,Hv,signs)
        assert signs[0]=='+' and signs[-1]=='-' and '-+' not in signs
    print('Finite checks only. They cannot establish global single-peakedness.')

if __name__=='__main__':probe()
