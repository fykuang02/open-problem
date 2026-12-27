"""Validate the proposal's contact equations and inspect thin lattice sectors."""
from mpmath import mp, iv
from math import atan2, floor, isqrt, pi
mp.dps = 60
iv.dps = 45

# Same contact definitions as Zhang and Cui, #9383, section 2.
center = ["0.5094921072609624","2.5344955917771037",
          "1.0651560413399692","1.8741111546345107"]
def coeff(M,r):
    z=M.sqrt(r*r-1)
    return 2*(z-M.atan2(z,1))/M.pi, 2*z/(r*M.pi), 2/(M.pi*r*r*z)

def system(M,v):
    A,B,a,b=v
    u,U,X=coeff(M,a)
    t,T,Y=coeff(M,b)
    return M.matrix([A*a+B*u-a*a/2,A*b+B*t-b*b/2-A*A/2,
                     A+B*U-a,A+B*T-b]), M.matrix([
        [a,u,A+B*U-a,0],[b-A,t,0,A+B*T-b],
        [1,U,B*X-1,0],[1,T,0,B*Y-1]])

base=[iv.mpf(s) for s in center]
radius=iv.mpf("1e-14")
box=[x+iv.mpf(["-1e-14","1e-14"]) for x in base]
H=system(mp,list(map(mp.mpf,center)))[1]**-1
P=iv.matrix([[iv.mpf(mp.nstr(z,40)) for z in row] for row in H.tolist()])
step=P*system(iv,base)[0]
D=iv.eye(4)-P*system(iv,box)[1]
assert all(abs(z)<radius/4 for z in step)
assert all(sum(abs(z) for z in row)<.25 for row in D.tolist())
A,B,a,b=box
k=coeff(iv,a)[0]/coeff(iv,b)[0]
t=(a-k*b)/A
assert 0<A<1<a<b and t>0 and t+k>1 and a*a/2-a*A>0 and B>0
print("contact contraction verified, C between 0.0648955518402 and 0.0648955518404")
assert iv.mpf("0.0648955518402")<A*A/4<iv.mpf("0.0648955518404")

for R in [297,1000,10000]:
    # Integer points in the first quadrant with R^2 - l^2 <= R^(2/3)/4.
    width=int(R**(2/3)/4)
    sectors={}
    for i in range(R+1):
        j=isqrt(R*R-i*i)
        while j>=0 and R*R-i*i-j*j<=width:
            u=floor(atan2(j,i)*R**(2/3)*2)
            sectors.setdefault(u,[]).append((i,j))
            j-=1
    for pts in sectors.values():
        x,y=pts[0]
        u,v=pts[-1]
        assert all((p-x)*(v-y)==(q-y)*(u-x) for p,q in pts)
    print("R",R,"occupied sectors",len(sectors),"largest count",max(map(len,sectors.values())))
