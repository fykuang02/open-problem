"""Exact audit of the previously generated H19L tables, without fitting to angles."""
from economy import setup
from direct import *
from functools import lru_cache
# Centring rules and Cauchy parameters from the saved residual calculation.
choices={'lo':'mean:3/2 median:5 median:9 median:3 mean:7',
         'pk':'median:12 median:12 pw:9 median:12 median:12 pw:12 median:12 pw:12 pw:7',
         'hi':'median:12 median:9 median:9 median:9 median:9'}
def ceil(q):return -((-q.numerator)//q.denominator)
def bound(d,R,w,lam,rule,E):
    what,rate=rule.split(':')
    k=F(rate)
    deg,sign,ti,diag,TD,tp=[d[key] for key in ('deg','sign','ti','diag','TD','tp')]
    req(R.dtype==np.int64 and R.shape==(8,len(ti)) and np.max(R)<2**55 and np.min(R)>-2**55)
    # Python integers check the input and the suggested shared term before int64 reductions.
    req(all(sum(abs(int(i)) for i in row)<2**58 for row in R))
    c=R[:,0].copy(); R[:,0]=0
    if what=='median':a=np.sort(R,axis=0)[3:5].sum(0)//2
    elif what=='mean':a=R.sum(0)//8
    else:
        req(what=='pw')
        a=np.rint(w@R).astype(np.int64)
    req(sum(abs(int(i)) for i in a)<2**58 and a[0]==0)
    r=R-a
    u=np.zeros(len(TD),np.int64)
    req(abs(sign).max()<=1 and np.all(ti>=0) and max(ti)<len(TD))
    np.add.at(u,ti,a*sign)
    # Freely choose an exact dyadic energy coefficient for this record.
    g=round(8*S*lam)
    req(0<=g<2**55)
    h=int(u[2])-g
    u[3]+=g
    base=F(7*int(u[1]),16)+F(g,8)*E
    u[1:3]=0
    def free(x,b):
        return F(int(abs(x).sum())+int(x@b),2)
    base+=free(u[tp==0],TD[tp==0])
    base+=F(int(abs(u[tp==1]).sum()),4)/k
    h+=k*int(abs(u[tp==1]).sum())+int(abs(u[tp==2]).sum())
    none=deg[:,1]==0
    one=(deg[:,0]==0)&~none
    both=deg[:,0]!=0
    for i in np.unique(deg[~none,1]):
        m=abs(r[:,one&(deg[:,1]==i)]).sum(1)
        n=abs(r[:,both&(deg[:,1]==i)]).sum(1)+abs(r[:,both&(deg[:,0]==i)]).sum(1)
        h+=max(k*int(x)+F(int(y),2) for x,y in zip(m,n))
    req(set(deg[both,0])<=set(deg[~none,1]))
    base+=max(0,h)*F(7,16)
    # At most one floor unit per coordinate from direct.py.
    base+=len(ti)
    return [F(ceil((base+int(c[i])+free(v[none],diag[none])+F(int(abs(v[one]).sum()),4)/k)*10**12/S),10**12) for i,v in enumerate(r)]
@lru_cache(None)
def hinge(s):
    # Integral of (cos(theta)-s)_+ on the circle, in units of one turn.
    q=F(1)
    for i in range(80):
        q+=F(math.comb(2*i,i),4**i*(2*i+1)*(2*i+2))*s**(2*i+2)
    return q/F('3.141592654')-s/2,(q+s**162/(1-s*s))/F('3.141592653')-s/2
def average(s,C,J):
    m=[(b-a)/(y-x) for a,b,x,y in zip(C,C[1:],s,s[1:])]
    z=C[0]+m[0]
    for x,a,b in zip(s[1:-1],m,m[1:]):
        d=b-a
        z+=max(d*h for h in hinge(x))+abs(d)*F(2,J*J)
    return z
def maximum(a,b,c):
    values=[a,c]
    if b>a and b>c:values.append(a+(b-a)**2/(2*b-a-c))
    return max(values)
def main():
    rho=F(7,8)
    half=F('-.480223122');low=F('-.813065')
    req((low+F('.868677209'))*8>=F('.44') and (half-low)*8<=F('2.67'))
    out={};upper=[]
    for t,left,right in [('lo','.44','.92'),('pk','.92','2.22'),('hi','2.22','2.67')]:
        s,w,B,Z,E=parse(t)
        n=len(Z);rules=choices[t].split()
        req(len(E)==len(rules)==2*n-1 and E[0][2]==F(left) and E[n-1][2]==F(right))
        d=setup(t);cost=[]
        e0=min(F('-.731892'),half-F(left)/8)
        for i,e in enumerate(E):
            if i<n:req(e[:2]==(i,-1) and e[2]==e[3])
            else:
                j=i-n
                req(e[:4]==(j,j+1,E[j][2],E[j+1][2]) and e[2]<e[3])
            with np.load(target(t,i)) as z:
                C=bound(d,z['R'],w,e[4],rules[i],e0)
            cost.append(C)
        out[t]=[[int(v*10**12) for v in row] for row in cost]
        means=[average(s,c,64) for c in cost]
        for j in range(n-1):
            mx=maximum(means[j],means[n+j],means[j+1])
            print(t,j,'J>=64, upper in trillionths',ceil(mx*10**12),flush=True)
            upper.append(mx)
    print('upper in trillionths',ceil(max(upper)*10**12))
    req(max(upper)<F('.115532'))
    table=here/'outward.json'
    if table.is_file():req(json.loads(table.read_bytes())==out)
    else:table.write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
