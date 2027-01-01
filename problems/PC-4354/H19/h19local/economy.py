"""Quantify residual weights using an exact shared operator and the double occupancies."""
from translate import *
from direct import S,target
def labels(p):
    for i in indices(p&(p>>1)):
        if i%2==0:
            a,b=sites[i//2]
            return tuple(sorted((abs(a),abs(b))))
    return None
def doubles(data):
    cat={None:0}
    code=np.array([[cat.setdefault(labels(p),len(cat)) for p in row] for row in data],np.int64)
    code.sort(axis=1)
    return code
def setup(t):
    base=json.loads(words(t).read_bytes())
    zz=np.load(here/f'trans_{t}.npz')
    return dict(deg=doubles(base),sign=zz['sign'],ti=zz['id'],diag=zz['diag'],TD=zz['tid'],tp=zz['tidd'])
def actual(d,r,center,lam,nu,show=False):
    deg=d['deg'];sign=d['sign'];ti=d['ti'];diag=d['diag'];TD=d['TD'];tp=d['tp']
    one=deg[:,1]>0
    both=deg[:,0]>0
    A=r.copy()
    const=A[:,0].copy()
    A[:,0]=0
    th=np.rint(center(A)).astype(np.int64)
    y=A-th
    u=np.zeros(len(TD),np.int64)
    np.add.at(u,ti,th*sign)
    u[1]-=round(2*S*nu);u[2]-=round(8*S*lam);u[3]+=round(8*S*lam)
    price=lambda a:np.abs(a)
    free=~one
    localcost=(price(y[:,free]).sum(axis=1)+y[:,free]@diag[free])/2
    small=one&~both
    sitespan=np.unique(deg[one,1])
    weights=np.array([price(y[:,(deg[:,1]==i)&small]).sum(axis=1) for i in sitespan])
    bets=np.array([(price(y[:,(deg[:,1]==i)&both]).sum(axis=1)+price(y[:,(deg[:,0]==i)&both]).sum(axis=1)) for i in sitespan])
    a=float(u[1])*.4375;h=float(u[2])
    u[1:3]=0
    h0=(price(u[tp==0]).sum()+u[tp==0]@TD[tp==0])/2
    h1=price(u[tp==1]).sum()
    h2=price(u[tp==2]).sum()
    certs=[]
    for k in (1,1.5,2,3,4,5,7,9,12):
        dprice=h+np.max(k*weights+.5*bets,axis=1).sum()+k*h1+h2
        nodes=(const+a+h0+localcost+(h1+weights.sum(axis=0))/(4*k)+min(0,dprice)*.000419+max(0,dprice)*.112)/S
        certs.append((nodes,k,dprice/S))
    if show:
        print('scales',np.array([loc.max()/S for loc in (localcost,weights.sum(0),bets.sum(0))]),h0/S,h1/S,h2/S,flush=True)
    return min(certs,key=lambda t:t[0].mean())
def work(t):
    s,w,B,Z,E=parse(t)
    data=setup(t)
    out=[]
    for i,e in enumerate(E):
        r=np.load(target(t,i))['R']
        choices=[('pw',lambda a:w@a),('median',lambda a:np.median(a,axis=0)),('mean',lambda a:np.mean(a,axis=0)),('mid',lambda a:(a.min(axis=0)+a.max(axis=0))*.5)]
        z=[]
        for kind,fun in choices:
            vec,k,u=actual(data,r,fun,e[4],e[5])
            vec=vec+float(e[5]*F(7,8)-F('.731892')*e[4])
            c=np.interp(np.cos(np.arange(4096)*np.pi/2048),list(map(float,s)),vec).mean()
            z.append((float(c),k,u,kind,vec))
        c,k,u,kind,vec=min(z,key=lambda z:z[0])
        print(t,i,float(e[2]),float(e[3]),kind,k,round(u,6),round(c,8),'before',round(float(e[6]-F('.731892')*e[4]),7),flush=True)
        out.append(dict(e=i,c=vec.tolist(),m=float(e[2]),n=float(e[3]),lambda_e=float(e[4]),k=k,kind=kind))
    (here/f'cheap_{t}.json').write_text(json.dumps(out))
if __name__=='__main__':
    for t in sys.argv[1:]:work(t)
