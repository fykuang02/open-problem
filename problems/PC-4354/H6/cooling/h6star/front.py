"""Rational strip bounds for the extra cooling calculations."""
from pathlib import Path
import sys
path=Path(__file__).resolve().parent
sys.path.insert(0,str(path.parent/'h6audit'))
import verify_shift as v
from verify_shift import t,u,p,l,F,demand,json,repo
def check_thermal(T):
    m=F(123,1000)
    direct=v.derivative(4,return_terms=True)
    A=v.matrix(v.line_terms(direct[v.L]))
    B=v.matrix(direct[v.C])
    v.demand(sum(F(1,v.math.factorial(j)) for j in range(8))*F('.368')>1)
    v.upper([[F(w,2**69) for w in row] for row in B],F('.0461'))
    for tau in (t,T):
        X=v.thermal(F('2.304'),tau,m,-1,F('.368'))
        rows=[[F(g,12*2**69)+h for g,h in zip(r,s)] for r,s in zip(A,X)]
        v.upper(rows,F('1.2458'))
    return F('1.292')
def verify(T,L,d):
    # The previous checker validates strip geometry, high-temperature
    # interpolation and the untouched rays in the complete cover.
    v.checks(F('.24471'),F('1.0000008'),0,0)
    peaks={'f_s4.npz':F('1.2461710'),'f_s5.npz':F('1.2461865')}
    demand(F('.24')<T<t and 1<L<l*u)
    demand(L**2*v.bound(T)/(128*T)<F(99,100)**2/4)
    demand(8/l**2<16*T/(p*L))
    r=check_thermal(T)
    demand(0<=d<=F('.002'))
    bounds=json.loads((repo/'bounds.json').read_bytes())
    rows=[]
    for z in bounds:
        name=z['file']
        lower=list(map(F,z['lower']))
        if name in peaks:
            demand(lower[0]>peaks[name])
            lower[0]=peaks[name]
        a=F(z['slope'])

        for y in (T,t):
            end=[g+a*(t-y) for g in lower]
            if name=='f_s4.npz':
                end[1]+=r*d
            if name=='f_s5.npz':
                h=d
                demand(0<=h<F('.3'))
                end[0]+=(end[1]-end[0])*h/F('.3')
            for j,g in enumerate(end):
                demand(0<g and g*p*L<16*y)
                rows.append((16*y/(p*g),name,j,str(y),str(g)))
    print('minimum lambda',min(rows)[:4],flush=True)
    print('accepted T',float(T),'exponent',L/4,'shift',d,'lambda floor in 1e-12',int(min(rows)[0]*10**12),flush=True)
if __name__=='__main__':verify(F('.244700'),F('1.0000008'),F('.00061'))
