"""Exact local continuation cost at a specified smaller rational coupling."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from coeff import require,R,r0,norms
from cone import checks
def upper_log(r):
    z=(r-1)/(r+1)
    require(0<z<1)
    return sum(z**j/j for j in range(1,48,2))+z**49/(49*(1-z*z))
def cost(r,data,tables,gram_data=None):
    require(R(3,2)<=r<r0<R(8,5))
    a=(r*r+1)/(r*r-1)
    a0=(r0*r0+1)/(r0*r0-1)
    eps=(r0-r)/(2*r)
    require(0<a-a0<12*eps)
    bump=checks(r,tables)
    require(max(bump.values())==0 and max(abs(z)for v in tables.values()for z in v)<1)
    # At the frozen coefficient values.
    flips=[(r0**j-1)/(r0**j+1)for j in (2,4,6)]
    t2,t4,t6=flips
    c1=(t6+4*t4+5*t2)/32
    c3=(t6-3*t2)/32
    c5=(t6-4*t4+5*t2)/32
    charge=data['H']+data['R']*(1+6*abs(c1)+20*abs(c3)+6*abs(c5))+data['E']*(1+(1+2*a0)**3)
    inv=6*(a-a0)*(1+2*a)**2*data['E']
    if gram_data is not None:
        charge=gram_data['H_x']+gram_data['H_xy']+data['R']*(1+6*abs(c1)+20*abs(c3)+6*abs(c5))
        charge+=sum(gram_data[k]*(1+(1+2*a0)**k)for k in range(4))
        inv=sum(gram_data[k]*((1+2*a)**k-(1+2*a0)**k)for k in range(4))
    gram=sum(data[s]*(r0/r)**21 for s in ('y','yz','xy'))
    cost={}
    cost['frozen window']=eps*41*(data['P']+data['T']+charge+R(2,90))
    cost['reflection blocks']=eps*123*gram
    cost['spin flip']=eps*6*data['R']
    cost['inverse transfer']=inv
    cost['infrared constant']=2*(a-a0)/90
    # All eight |S_i| <= 1/10. The first pair is v0. Other seven use uniform bounds.
    cost['deficit tables']=eps*R(1,10)*((41+80)*1_500_000+7*(41*2000+100_000))
    return cost
def run(r,data,tables,gram_data=None):
    parts=cost(r,data,tables,gram_data)
    print('r',r)
    for k,v in parts.items():print(k,'cost * 10^12 ceiling',-((-v*10**12)//1))
    margin=R(3,40000)-sum(parts.values())
    print('remaining margin * 10^12 floor',margin*10**12//1)
    require(margin>0)
    print('beta upper * 10^21 ceiling',-((-upper_log(r)*10**21)//1))
    print('improvement * 10^21 floor',((r0-r)*10**21)//(2*r0))
if __name__=='__main__':run(r0-R(29,10**14),*norms())
