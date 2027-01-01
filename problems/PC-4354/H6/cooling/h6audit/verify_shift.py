"""Second-stage audit and two small field extensions, using rational arithmetic only."""
from thermal import *
def aru(n,k):
    return sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k))
p=F('3.14159266');l=F('3.14159265')
def upper(M,h):
    # Positive definiteness of hI-M by exact Schur elimination.
    N=len(M)
    demand(all(len(row)==N and all(row[j]==M[j][i] for j in range(N)) for i,row in enumerate(M)))
    X=[[h*int(i==j)-a for j,a in enumerate(row)] for i,row in enumerate(M)]
    for i in range(N):
        demand(X[i][i]>0)
        S=[j for j in range(i+1,N) if X[i][j]]
        for j in S:
            for k in S:
                X[j][k]-=X[i][k]*X[i][j]/X[i][i]
demand(l<16*aru(5,12)-4*aru(239,13) and p>16*aru(5,13)-4*aru(239,12))
t=F('.245');u=F('.319')
def bound(T):
    a=F(11,256)
    A=2+80*a+864*a*a
    demand(A<128*T/p)
    return A
def checks(T,L,r,d,refined=True):
    vals=json.loads((repo/'bounds.json').read_bytes())
    peaks=json.loads((repo/'peak.json').read_bytes())
    names={v['file'][:-4]:v for v in vals}
    demand(set(names)=={'f_low',*['f_s%d'%i for i in range(1,10)],*['f_q%d'%i for i in range(1,6)]})
    demand(len(names)==15 and len(vals)==15 and set(peaks)=={'f_s4.npz','f_s5.npz'})
    def fields(n):
        return [tuple(map(F,x)) for x in names[n]['vertices']]
    demand(fields('f_low')==[(1,-3)] and names['f_low']['symmetric'] and set(names['f_low']['rays'])=={0,2})
    for j in range(1,6):
        name='f_q%d'%j
        demand(fields(name)==[(j,j-3)] and set(names[name]['rays'])=={1,2})
    x=1
    for j in range(1,10):
        name='f_s%d'%j
        (a,b),(c,e)=fields(name)
        demand(a==x and c>a and a-b==c-e==4 and names[name]['symmetric'] and not names[name]['rays'])
        x=c
    demand(x==6 and fields('f_s4')[1]==(F('3.15'),F('-.85')) and fields('f_s5')[1][0]==F('3.45'))
    demand(0<=d<F('.002') and F('0.24')<T<t and 1<L<u*l)
    demand(L*L*bound(T)/(128*T)<F(99,100)**2/4)
    demand(u*p*p/64<F(99,100)**2/4 and 8/l**2<16*T/(p*L))
    def compare(v,w):
        demand(v>0 and 16*w>p*L*v)
        return 16*w/(p*v)
    scores=[]
    for n,z in names.items():
        a=list(map(F,z['lower']))
        b=list(map(F,z['upper']))
        demand(len(a)==len(b)==len(fields(n)))
        if refined and z['file'] in peaks:
            v=F(peaks[z['file']]['base'])
            demand(v<a[0])
            a[0]=v
        # Original [t,u] strip retained.
        for j,(g,h) in enumerate(zip(a,b)):
            scores.extend([(compare(g,t),n,j,t),(compare(h,u),n,j,u)])
        # Lower strip uses the adjusted shared boundary, if requested.
        if n=='f_s4':a[1]+=d*r
        if n=='f_s5':a[0]+=(a[1]-a[0])*d/F('.30')
        for j,g in enumerate(a):
            for y in (T,t):
                scores.append((compare(g+(t-y)*F(z['slope']),y),n,j,y))
    v,n,j,y=min(scores)
    floor=(v*10**12).__floor__()
    print('OK threshold',float(T),'exponent',L/4,'field shift',d,'tightest',n,j,float(y),'lambda admitted >=',floor,'/ 10^12')
if __name__=='__main__':
    for temp,lam in [('.2448','1.00007'),('.24472','1.00004'),('.24471','1.0000008')]:
        checks(F(temp),F(lam),0,0,temp!='.2448')
    direct=derivative(4,return_terms=True)
    A=matrix(line_terms(direct[L]))
    B=matrix(direct[C])
    b=max(row[i]+sum(abs(w) for j,w in enumerate(row) if i!=j) for i,row in enumerate(B))
    def line(tau,m):
        X=thermal(F('2.304'),tau,m,-1,F('.368'))
        rows=[[F(g,12*2**69)+h for g,h in zip(r,s)] for r,s in zip(A,X)]
        demand(all(rows[i][j]==rows[j][i] for i in range(64) for j in range(64)))
        return rows
    h=max(q[i]+sum(abs(w) for j,w in enumerate(q) if j!=i) for i,q in enumerate(line(t,0)))+F(b,2**69)
    demand(h<F('2.45514'))
    print('Field cost without extra test',h)
    checks(F('.244709'),F('1.0000008'),F('2.45514'),F('.00030'))
    low=F('.244707')
    m=F(123,1000)
    demand(sum(F(1,math.factorial(j)) for j in range(8))*F('.368')>1)
    upper([[F(w,2**69) for w in row] for row in B],F('.0461'))
    for tau in (t,low):upper(line(tau,m),F('1.2458'))
    g=F('.0461')+F('1.2458')
    print('Field cost with onsite test below',g)
    demand(g<F('1.292'))
    checks(low,F('1.0000008'),F('1.292'),F('.000647'))
