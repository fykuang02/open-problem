"""Find trial values for the verifier. Only the verifier needs to be trusted."""
from pathlib import Path
from time import perf_counter
here=Path(__file__).resolve().parent
import gmpy2 as g

def residual(L,C,N):
    d0,d1=g.mpfr(1),g.mpfr(1)
    r=g.mpfr(0)
    f=g.mpfr(0)
    L4=4*L
    L2=48*L*L
    c=96*C-L2
    l2=24*L-20
    for k in range(N,-1,-1):
        t=6*k+3
        prev=(d0+d1-L4*d1/(t*(t+2)))/2
        G=t*(4*prev-d0)/6
        if not k:return (c+7*t**4-l2*t*t+15120*r)/96,(G+f)/d0
        d1,d0=d0,prev
        for j in [t-2,t-4]:
            d1,d0=d0,(d0+d1-L4*d1/(j*(j+2)))/2
        i,j,h=t-6,t-4,t-2
        r=6*k*(i*(i+2)-L4)*(j*(j+2)-L4)*(h*(h+2)-L4)/((t-4)*(t-2)*t*(c+7*t**4-l2*t*t+48*(k+1)*(t+2)*(t+4)*(t+6)*r))
        f=-r*(G+f)

def run():
    st=perf_counter()
    g.get_context().precision=256
    L,C=g.mpfr('5.159'),g.mpfr('17.37')
    for bits in [112,112,112,112,168,304,570,1100,2150,4250,8400,16600,33000]:
        g.get_context().precision=bits+35
        N=(bits+22)//3+30
        H,F=residual(L,C,N)
        g.get_context().precision=bits*7//8+35
        step=g.mpfr(2)**(-(bits//4))
        n=(bits*7//8+25)//3+30
        p,q=residual(L+step,C,n)
        r,s=residual(L-step,C,n)
        a,b=(p-r)/(2*step),(q-s)/(2*step)
        p,q=residual(L,C+step,n)
        r,s=residual(L,C-step,n)
        c,d=(p-r)/(2*step),(q-s)/(2*step)
        g.get_context().precision=bits+35
        det=a*d-b*c
        L,C=L-(d*H-c*F)/det,C-(a*F-b*H)/det
        print(bits,N,round(float(L),14),round(float(C),14),g.get_exp(max(abs(H),abs(F))),round(perf_counter()-st,2),flush=True)
    Q=1<<30000
    (here/'trial.txt').write_text('%x\n%x\n'%(int(L*Q),int(C*Q)),encoding='ascii')

if __name__=='__main__':run()
