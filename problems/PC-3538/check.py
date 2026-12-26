from itertools import product
import numpy as np
xy=np.array(list(product((-1.,1.),repeat=2)))
x,y=xy,xy
pi=np.exp(.41*x[:,0]-.08*x[:,1]+.31*x.prod(1))
pi/=pi.sum()
nu=np.array([[.12,.22,.36,.30],[.73,.08,.11,.08]])
law=np.array([.47,.53])
base=nu[:,None,:]*pi[None,:,None]
def rel(p,q):
    return np.sum(p*np.log(p/q))
def point(J,beta,delta):
    U=beta*((x*J[:2])@y.T+J[2]*np.outer(x.prod(1),y[:,0]))
    def F(t):
        return law@np.log((base*np.exp(t*U)).sum((1,2)))
    q=base*np.exp(U)
    q/=q.sum((1,2),keepdims=True)
    qx=q.sum(2)
    qy=q.sum(1)
    marginal=law@qx
    inner=law@np.array([rel(z,np.outer(a,b)) for z,a,b in zip(q,qx,qy)])
    outer=law@np.array([rel(px,marginal) for px in qx])
    joint=rel(law[:,None,None]*q,law[:,None,None]*marginal[None,:,None]*qy[:,None,:])
    assert abs(inner+outer-joint)<1.e-12
    bound=law@np.array([rel(z,z0) for z,z0 in zip(q,base)])
    assert abs(bound-(law@(q*U).sum((1,2))-F(1)))<1.e-12
    sec=(F(1+delta)-(1+delta)*F(1))/delta
    assert joint<=bound+1.e-11<=sec+2.e-11
    return joint,bound,sec
prob=np.array([.1,.4,.77])
for beta,delta in [(.1,.7),(.6,.2),(1.7,1.),(3.,.6)]:
    S=beta**2*np.sum(prob*(1-prob))
    B=S*(1+delta/2)
    moments=np.zeros(3)
    m2=exc=0.
    for bits in product((0,1),repeat=3):
        w=np.prod(np.where(bits,prob,1-prob))
        row=np.array(point(np.array(bits)-prob,beta,delta))
        moments+=w*row
        m2+=w*row[2]**2
        exc+=w*max(row[0]-B,0)**2
    var=m2-moments[2]**2
    assert exc<=var+1.e-10 and var<=4*(1+delta)**2*S/delta**2
    assert moments[0]<=S and moments[2]<=B
    print('beta delta, information, divergence, secant, S',beta,delta,*(f'{v:.7f}' for v in [*moments,S]))
