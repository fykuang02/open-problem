"""Tighten two corner residuals and record the vacuum test of slope-only continuation."""
from extend import *
from tail import compress
def run():
    cf.quadrature()
    BL,ST,Q,full=load('c')
    proj=projection(full)
    del full
    docs={}
    for name in ('f_s4','f_s5'):
        z=np.load(root/'upstream'/'cert'/'c'/f'{name}.npz',allow_pickle=False)
        B=cf.ints(z,'eblocks',2).tolist()
        E=[cf.vectors(z,f'E{q}',BL[b]) for q,(b,_,_) in enumerate(B)]
        fg=factors(z,BL,B,E,t)
        v=tuple(F(int(x),1000) for x in z['vertices'][0])
        o,den,_=baseline(z,0,v,BL,ST,Q,proj,fg,True)
        vac=0
        for (b,s),(Y,G,H) in fg.items():
            for k,A in [('G',G),('R',H)]:
                I,J,K,V=cf.part(BL[b],k,s)
                ix=K==0
                vac-=sum(int(x)*int(y) for x,y in zip(A[I[ix],J[ix]],V[ix]))
        gamma=F(vac,int(t*ONE))
        vmin=-F(int(o[0]),den)
        print(name,'vacuum',float(vmin),float(gamma),float(vmin+(t-F(1,5))*gamma),flush=True)
        result=compress(o,den,True)
        print(name,'cluster',cf.up(result,12),flush=True)
        docs[name+'.npz']=dict(base=str(result),vacuum_base=str(vmin),vacuum_slope=str(gamma))
        (root/'peak.json').write_text(json.dumps(docs,indent=2),encoding='utf8')
if __name__=='__main__':run()
