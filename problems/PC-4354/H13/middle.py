"""Middle plaquette of a four-column seam, with eight exterior bonds."""
import numpy as np
from transfer import C, P, I


def kron(*terms):
    a = terms[0]
    for term in terms[1:]:
        a = np.kron(a,term)
    return a


def modes(n):
    return np.array([[kron(*([P]*j+[c]+[I]*(n-j-1))) for c in C] for j in range(n)])


c2 = modes(2)
c4 = modes(4)
eye = np.eye(16)
par = np.kron(P,P)
unit = np.eye(256)
num = (np.arange(4)&1)*8+(np.arange(4)>>1)
charge = (num[:,None]+num).ravel()
delta = (charge[:,None]-charge).ravel()
words = {v:np.flatnonzero(delta==v) for v in np.unique(delta)}
signs = np.diag(par)
pairs = np.unravel_index(np.arange(256),(16,16))


def onsite():
    h = np.zeros((256,256))
    for up,dn in c4:
        h += 8*(up.T@up)@(dn.T@dn)
    for a,b in [(0,1),(2,3),(0,2),(1,3)]:
        for s in (0,1):
            x = c4[a,s].T @ c4[b,s]
            h -= x+x.T
    return h


def pull(g,left,other,shift):
    # Outputs of g are T0,T1,B0,B1 in row order. Reorder the middle
    # two sites with the fermionic swap. Axes are now O,X or Y,Z.
    r = np.arange(256).reshape(4,4,4,4).swapaxes(1,2).ravel()
    pp = np.array([0,1,1,0])
    sw = 1-2*pp[(r//16)%4]*pp[(r//4)%4]
    u = (g[r]*sw[:,None]).reshape(16,16,256)
    a = (u if left else u.swapaxes(0,1)).reshape(16,4096)
    # The second array has exterior bra fixed by the signed partial permutation.
    kernel = (a.T @ (other @ a)).reshape((16,)*6)
    blocks = {}
    for it,ii in words.items():
        p,q = ii//16, ii%16
        for jb,jj in words.items():
            change = it+jb-shift
            if change not in words:
                continue
            k = words[change]
            a1,b1 = k//16,k%16
            m,n = jj//16,jj%16
            block = kernel[a1[:,None,None],p[None,:,None],m[None,None,:],
                           b1[:,None,None],q[None,:,None],n[None,None,:]]
            blocks[it,jb] = block
    return blocks


def cut(r):
    return r.reshape((16,)*4).transpose(0,2,1,3).reshape(256,256)


def join(L,R,top,bottom,dt=0,db=0,bottom_leg=False):
    # Input order T_left,T_right,B_left,B_right. Two half-plaquettes
    # are interchanged on both sides of the expectation.
    out = np.zeros((256,256))
    A,B = cut(top),cut(bottom)
    for (a,b),left in L.items():
        k,l = dt-a,db-b
        if (k,l) not in R:
            continue
        right = R[k,l]
        ia,ib,ik,il = [words[q] for q in (a,b,k,l)]
        T = A[np.ix_(ia,ik)]
        W = B[np.ix_(ib,il)]
        if bottom_leg:
            T = T*signs[ia//16,None]*signs[None,ik//16]
        if np.any(signs[ib//16]*signs[ib%16] < 0):
            T = T*signs[None,ik%16]
        if np.any(signs[ik//16]*signs[ik%16] < 0):
            W = W*signs[ib//16,None]
        z = (T @ right) @ W.T
        # first two entries of each block key address the input words
        x,y = left.shape[0],right.shape[0]
        i = words[L.output[a,b]]
        j = words[R.output[k,l]]
        out[np.ix_(i,j)] += left.reshape(x,-1) @ z.reshape(y,-1).T
    return cut(out)


class Bundle(dict):
    def __init__(self,g,left,other,shift):
        super().__init__(pull(g,left,other,shift))
        self.output = {(a,b):a+b-shift for a,b in self}


def reduced(U,edge,origin=0):
    # Central order T1,B1,T2,B2. Exterior 0/Z and one inner-row
    # neighbor of each mode. Matrices are expectations of matrix units.
    X,Y = U
    top,bot = edge['topE'+str(origin)],edge['botE'+str(origin)]
    L = Bundle(X,True,eye,0)
    R = Bundle(Y,False,eye,0)
    rho = join(L,R,top,bot)
    ext = np.zeros((4,2,256,256))
    for i in (0,1):
        for s,d in enumerate((8,1)):
            A = Bundle(X,True,c2[i,s].T @ par,d)
            ext[i,s] = join(A,R,top,bot)
            del A
            B = Bundle(Y,False,c2[i,s].T,d)
            ext[i+2,s] = join(L,B,top,bot)*np.kron(signs,signs)[:,None]
            del B
    Lp = Bundle(X,True,par,0)
    for j in (1,2):
        for s,d in enumerate((8,1)):
            name = str(j)+str(s)
            ext[2*j-2,s] += join(Lp,R,edge['t'+name],bot,dt=-d)
            ext[2*j-1,s] += join(Lp,R,top,edge['b'+name],db=-d,bottom_leg=True)
    return rho,ext


def value(V,rho,ext):
    h = onsite()
    out = np.sum((V.T @ h @ V)*rho,axis=1).sum()
    for i in range(4):
        for s in range(2):
            out -= 2*np.sum((V.T @ c4[i,s] @ V)*ext[i,s],axis=1).sum()
    return float(out)
