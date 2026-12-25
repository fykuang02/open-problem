import numpy as np
def case(edges,p=None):
    ends=np.array(edges).flatten()
    n=len(ends)
    I=np.eye(n)
    R=I[np.arange(n)^1]
    S=I.copy()
    for v in set(ends):
        j=np.where(ends==v)[0]
        d=len(j)
        assert (d==2)==(p is not None)
        q=2*p if p is not None else 4/d
        S[np.ix_(j,j)]-=q*(np.eye(d)-1/d)
    eta=1 if p is not None else 2/3
    delta=[]
    for sign in [1,-1]:
        W=(I+sign*R)[:,::2]/np.sqrt(2)
        if sign==1:
            W=W@np.linalg.qr(np.column_stack([np.ones(n//2),np.eye(n//2)]))[0][:,1:]
        delta.append(np.linalg.eigvalsh(W.T@(I-S)@W)[0])
    g=1-sorted(abs(np.linalg.eigvals(R@S)))[-2]
    x=min(delta)
    assert eta*x/4-1e-9<=g<=2*(1+4/eta)*x/eta+1e-9
    if p is not None: assert abs(x-p*(1-np.cos(2*np.pi/n)))<1e-9
    print(n//2,*(round(t,7) for t in delta+[g]))
print("bonds delta_plus delta_minus gap")
for b in (7,15,31):
    for p in (.5,1/b):
        case([(j,(j+1)%b) for j in range(b)],p)
for n in [5,8,11]:
    case([(i,j) for i in range(n) for j in range(i)])
case([(0,1),(1,2),(2,0)]+[(j%3,j) for j in range(3,17)]+[(0,j) for j in range(17,30)])
