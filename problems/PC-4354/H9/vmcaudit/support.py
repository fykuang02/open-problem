"""Check density of entries and rank of each external pair table. Python standard library only."""
from decimal import Decimal
import hashlib, os
from pathlib import Path

DATA=Path(os.environ.get('HUANG9_DATA',Path(__file__).resolve().parents[1]/'huang'/'data'))
SHA={
'L1_Stripe':('6538fe24857dafe04c43c91b8e09260ff2b5419b','880b95143b6509f63f88175252ee609a9fefac21'),
'L1_dBCS':('a36ea5e94ba7ba6f2c9739152d0ba396535d87b9','f0cefa19b6fffb62bb0a2fb2b2d7878a4a726e3f'),
'L1_Coex':('32941a897990ccf9d98eb9b58c5b50d5faa588cf','0aa472eda43f6077f5d912f7a6257aad41f0991e'),
'L2_Stripe':('fa7f68bef5ea210aedf3e12b04767f0518f639b1','02f93d163f8bf3582710f94d06317811afa35da1'),
'L2_dBCS':('c0878f9deae86bff312b64b0a1be2ee9fbbdd171','dc5b6aa897eeb164367eae7e8deb798fe3fbbd9f'),
'L2_Coex':('778dc933d49879b7c1908663e9416fb1ffbd95c4','635ae88faa34d27f7a526adcc059fa3f85682ebc')}
V,K=256,112
DEC=10**64
BIN=2**224
P=1000003
def require(test,msg):
    if not test:raise ValueError(msg)
def read(f,expected):
    b=f.read_bytes()
    require(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\x00'+b).hexdigest()==expected,f)
    return b.decode('ascii').split()
def scaled(x,unit):
    p,q=x.as_integer_ratio()
    a,b=divmod(unit,q)
    require(b==0,('precision',x))
    return p*a
def model(tag):
    msha,wsha=SHA[tag]
    m=read(DATA/'models'/('model_16x16_'+tag+'.txt'),msha)
    w=read(DATA/'weights'/('w_'+tag+'.txt'),wsha)
    level,branch=tag.split('_')
    require(m[:8]==['HUBBARD_VMC_V1',branch,'16','16','112','112','8.000000',level[1]],'model')
    require(w[:8]==['HUBBARD_VMC_WEIGHTS_V1',branch,'16','16','112','112','8',level[1]],'weights')
    cap,period,nb,ncorr=map(int,m[8:12])
    shells=sorted({x*x+y*y for x in range(9) for y in range(9)}-{0})
    nv,ns=(2,1) if level=='L1' else (len(shells),sum(d<=cap for d in shells))
    start=2+nv+ns
    npar=start+nb+ncorr
    require(len(w)==9+npar and int(w[8])==npar,tag)
    weights=list(map(float,w[9:]))
    exact=[scaled(Decimal(t),DEC) for t in w[9:]]
    # Decimal matrix stored at scale DEC**2. Round as documented in the
    # production loader as well, with distinct multiplication and addition.
    a=12
    out=[scaled(Decimal(s),DEC)*DEC for s in m[a:a+V*V]]
    num=[float(s) for s in m[a:a+V*V]]
    a+=V*V
    for j in range(nb):
        p=start+j
        for i,s in enumerate(m[a:a+V*V]):
            out[i]+=scaled(Decimal(s),DEC)*exact[p]
            num[i]+=float(s)*weights[p]
        a+=V*V
    used=set()
    a+=1
    for _ in range(int(m[a-1])):
        i,j=map(int,m[a:a+2]);sg=m[a+2]
        require(0<=i<V*V and 0<=j<ncorr and i not in used,'map')
        used.add(i)
        p=start+nb+j
        out[i]+=scaled(Decimal(sg),DEC)*exact[p]
        num[i]+=float(sg)*weights[p]
        a+=3
    require(int(m[a])==npar and len(m)==a+1+npar,'end')
    return out,num,weights[:2],dict(zip(shells,weights[2:2+nv])),dict(zip(shells,weights[2+nv:start]))
def determinant(mat,p=P):
    # Ordinary modular Gaussian elimination. Nonzero is a witness even if a
    # composite modulus were used, provided every pivot is invertible.
    a=[[v%p for v in mat[j:j+V]] for j in range(0,len(mat),V)]
    det=1
    for i in range(V):
        h=next(k for k in range(i,V) if a[k][i])
        if i!=h:
            a[i],a[h]=a[h],a[i]
            det=-det
        det=det*a[i][i]%p
        d=pow(a[i][i],-1,p)
        row=a[i][i+1:]
        for j in range(i+1,V):
            mult=a[j][i]*d%p
            a[j][i+1:]=[(x-mult*y)%p for x,y in zip(a[j][i+1:],row)]
    return det
if __name__=='__main__':
    print('V',V,'N_up=N_down',K,'P',P,'diameter',2*K*K+K,'sweep bound',(2*K*K+K+15)//16)
    print('entries are checked exactly, reported minimum truncated at 10^-24')
    for tag in SHA:
        dec,f,*_=model(tag)
        for label,z,scale in [('decimal',dec,DEC**2),('binary64',[scaled(x,BIN) for x in f],BIN)]:
            bottom=min(map(abs,z))
            # Test a uniform explicit threshold on the unscaled matrices.
            require(bottom*10**24>scale,'density')
            d=determinant(z)
            require(d!=0,'rank')
            print(tag,label,'minimum * 10^24 >=',10**24*bottom//scale,
                  'scaled full determinant mod P =',d,flush=True)
