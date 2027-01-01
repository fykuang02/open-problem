"""Joint control of small-q pairing mass and density fluctuations."""
from verify import F,load,lines,rho,require,window,split,Path,sys,json,isqrt
def pieces(z,side):
    lines=[(max(c for c,k in row),max(k*side for c,k in row)) for row in z]
    pts={F(0),rho if side<0 else 1-rho}
    end=max(pts)
    # Include zero for the positive part.
    lns=lines+[(F(0),F(0))]
    for i,(h,k) in enumerate(lns):
        for e,v in lns[:i]:
            if k==v:continue
            u=(e-h)/(k-v)
            if 0<u<end:pts.add(u)
    out=[]
    nodes=sorted(pts)
    for a,b in zip(nodes,nodes[1:]):
        x=(a+b)/2
        h,k=min(lines,key=lambda line:line[0]+x*line[1])
        if h+k*x<0:h,k=F(0),F(0)
        if out and out[-1][2:]==(h,k):out[-1]=(out[-1][0],b,h,k)
        else:out.append((a,b,h,k))
    return out
def approx_root(x):
    require(x>=0,'root')
    return F(isqrt((x*2**96).__floor__()),2**48)
def upper(p,cap,cost):
    # Bound (8(h+k*u)^2 - cap - cost*u^2)/u over 0<u<=end.
    out=[]
    for a,b,h,k in p:
        A=8*h*h-cap
        B=16*h*k
        C=8*k*k-cost
        if a==0 and A>=0:return None
        for u in [a,b]:
            if u:out.append(A/u+B+C*u)
        if A<0 and C<0 and a*a<=A/C<=b*b:out.append(B-2*approx_root(A*C))
    return max(out)
def validate(p,cap,cost,s):
    mx=-cap
    for a,b,h,k in p:
        A=8*h*h-cap
        B=16*h*k-s
        C=8*k*k-cost
        vals=[a,b]
        if C<0 and a<-B/(2*C)<b:vals.append(-B/(2*C))
        mx=max(mx,max(A+u*(B+C*u) for u in vals))
    return mx
def test(z,cap,cost):
    neg,pos=pieces(z,-1),pieces(z,1)
    low=upper(pos,cap,cost)
    rev=upper(neg,cap,cost)
    if low is None or rev is None or low+rev>=0:return None
    q=1
    while True:
        s=F((low*q).__floor__()+1,q)
        if s<-rev:break
        q*=2
    require(max(validate(neg,cap,cost,-s),validate(pos,cap,cost,s))<0,'quadratic certificate')
    return s
def trade(rows,cap,cost,path=None):
    lo,hi=window(rho,rho)
    todo=split(rows,lo,hi)
    out=[]
    while todo:
        a,b=todo.pop()
        s=test(lines(rows,a,b),cap,cost)
        if s is None:
            require(b-a>F(1,2**35),('unresolved',a,b,float(a)))
            m=(a+b)/2
            todo.extend([(a,m),(m,b)])
        else:out.append((a,b,s))
    out.sort()
    require(out[0][0]==lo and out[-1][1]==hi and all(x[1]==y[0] for x,y in zip(out,out[1:])),'cover')
    print('pair mass times four <',cap,'+',cost,'* charge mass over',len(out),'cells')
    if path:Path(path).write_text(json.dumps([[str(a),str(b),str(s)] for a,b,s in out],indent=1)+'\n',encoding='ascii')
if __name__=='__main__':
    rows=load(sys.argv[1],0)+load(sys.argv[2],1)
    trade(rows,F('0.218818897')**2,F('0.515'),sys.argv[3] if len(sys.argv)>3 else None)
