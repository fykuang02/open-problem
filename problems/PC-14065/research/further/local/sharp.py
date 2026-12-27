"""Add exact local current moments to the sharp-window bounds."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from measure import read,box,poly,F,linprog,np,warnings,OptimizeWarning,cube
from verify import action
def moments(n):
    vec={(1,2):1,(2,1):-1}
    result=[]
    for k in range(n+1):
        result.append(F(sum(x*x for x in vec.values()),16*4**k))
        if k<n:vec=action({(0,)+t+(0,):x for t,x in vec.items() if x})
    return result
def rational(a,data,ms):
    ss=list(data);n=len(ms)-1;count=len(ss)
    h=[F(1,8)]+list(ms[1:])
    edges=sorted(set([F(i,24) for i in range(25)]+[F(1,2**i) for i in range(1,15)]+[1-F(1,2**i) for i in range(1,15)]))
    rows=[]
    for l,r in zip(edges,edges[1:]):
        d=(1-l,1-r);b=(a*a*l,a*a*r)
        ds=[(s*s*d[0]+b[0],s*s*d[1]+b[1]) for s in ss]
        nums=[poly(ds[:i]+[(s*s*d[0],s*s*d[1])]+ds[i+1:]+[d]*n) for i,s in enumerate(ss)]
        mon=[poly(ds+[d]*(n-i)+[b]*i) for i in range(n+1)]
        for j in range(len(mon[0])):
            row=[v[j] for v in nums+mon];z=sum(row[count:])
            assert z>0
            rows.append((int(r<=F(1,2))*row[count]/z,[x/z for x in row]))
    z=np.array([[float(v) for v in u] for _,u in rows]);rhs=np.array([float(p) for p,_ in rows])
    vals=[]
    for direction in (-1,1):
        obj=[float(v) for _,v in data.values()]+[-float(v) for v,_ in data.values()]+[float(x) for x in h]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            ans=linprog(obj,A_ub=np.column_stack((-z[:,:count],z[:,:count],-z[:,count:])),b_ub=-direction*rhs,
                        bounds=[(0,None)]*(2*count)+[(None,None)]*(n+1),method='highs',
                        options={'threads':1,'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        assert ans.success
        vv=np.r_[ans.x[:count]-ans.x[count:2*count],ans.x[2*count:]]
        co=[F(round(float(v)*10**13),10**13) for v in vv]
        delta=max(direction*p-sum(c*x for c,x in zip(co,u)) for p,u in rows)
        bound=sum((delta+c)*m for c,m in zip(co[count:],h))
        bound+=sum(c*(hi if c>0 else lo) for c,(lo,hi) in zip(co,data.values()))
        vals.append(direction*bound)
    return max(F(0),vals[0]),min(F(1,8),vals[1])
if __name__=='__main__':
    assert __debug__
    data=read(Path(__file__).with_name('output.txt'))
    m=moments(5);print('moments 0,2,...,10',*[str(v) for v in m])
    for a in [F(x) for x in ('1/16','1/8','1/4','5/16','3/8','1/2','3/4','1')]:
        x,y=rational(a,data,m)
        assert x<=y
        l,u=cube(a)
        print('a',str(a).ljust(5),'N(a)',box(x,y),'N(a)/a^(4/3)',box(x/(a*u),y/(a*l)))
