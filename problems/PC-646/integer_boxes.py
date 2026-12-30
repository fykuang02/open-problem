"""Independent integer replay of the rectangular-box step of verify.py.

The same rectangles and branch certificates are used. All thermal weights
are rounded down and up with unbounded integers. Run next to verify.py.
"""
import sys
from pathlib import Path
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import (Rectangle,read_data,halves,small_exp,require,ONE,P,np)

BITS=80
S=1<<BITS

def q_interval(t,up):
    y=small_exp(2*t.numerator,t.denominator)
    return (y+((1<<(P-BITS))+1 if up else 0))>>(P-BITS)

def make_rows(w,q,up):
    n=1<<w
    words=np.arange(n)
    pop=np.array([j.bit_count() for j in range(n)],dtype=int)
    horiz=np.array([((j<<1)^j).bit_count() for j in range(n)],dtype=int)
    degrees=horiz+2*pop[words[None,:]&~words[:,None]]
    powers=[S]
    for i in range(1,4*w+3):
        powers.append((q*powers[-1]+(S-1 if up else 0))>>BITS)
    x=np.array(powers,dtype=object)
    return x[pop],x[degrees]

def factor(w,top,rows,q,up,seq,extra):
    pad=S-1 if up else 0
    v=top[None,:]
    for j,(col,inv) in enumerate(reversed(seq)):
        z=v if j==0 else v[last]
        v=(z*rows[col]+pad)>>BITS
        if extra or j+1<len(seq):
            for i in range(w):
                mat=v.reshape(-1,2,1<<i)
                # The two right hand sides use the original pair.
                mat+=((mat[:,::-1,:]*q+pad)>>BITS)
        last=inv
    return v,last.reshape(2,-1)

def pair_products(box,ix,t,up):
    q=q_interval(t,up)
    top,rows=make_rows(box.W,q,up)
    a,s=factor(box.W,top,rows,q,up,ix[0],True)
    b,r=factor(box.W,top,rows,q,up,ix[1],False)
    n=s.shape[1]
    out=np.empty((2,n),dtype=object)
    for j in range(0,n,96):
        sl=slice(j,j+96)
        u,v=a[s[:,sl]]
        w,x=b[r[:,sl]]
        def dot(m,h):return (m*h).sum(axis=1)
        out[0,sl]=dot(u,w)*dot(v,x)
        out[1,sl]=dot(v,w)*dot(u,x)
    require(all(type(z)==int and z>=S**4 for z in out.flat))
    return out

def lower(box,rows,temps,n):
    split=(box.X[1]+box.Y[1]+1)//2
    ix=halves(box,rows,split)
    Z=[(pair_products(box,ix,t,False),pair_products(box,ix,t,True)) for t in temps]
    for i in range(n):
        (_,Lu),(Al,Au),(Cl,Cu),(_,Ru)=Z[i:i+4]
        a,b=Al[0],Au[1]
        c,d=Cl[0],Cu[1]
        yield np.minimum.reduce([
            S*a*a//(b*b),S*c*c//(d*d),
            S*a**3//(Lu[0]*b*d),S*c**3//(Ru[0]*b*d)])

def run(box,n,lo,hi,chunk=480):
    keys,r=box.instances()
    masks=box.masks(keys)
    h=(hi-lo)/n
    temps=[lo+j*h for j in range(-1,n+2)]
    values=np.empty((n,len(keys)),dtype=object)
    for j in range(0,len(keys),chunk):
        sl=slice(j,j+chunk)
        for i,v in enumerate(lower(box,masks[sl],temps,n)):
            values[i,sl]=v
    a,b,x=r[:,:3].T
    # Certify exp(2(D1+D2-UB))>1 using only lower bounds.
    tiny={k:small_exp(k,1<<31) for k in set(x.tolist())}
    decay=np.array([tiny[k] for k in x.tolist()],dtype=object)
    scale=S*S*ONE
    m=min(int((w[a]*w[b]*decay).min()) for w in values)
    require(m>scale,box.name,m-scale)
    print(box.name,len(keys),len(a),n,'excess x10^12 floor',(m-scale)*10**12//scale,flush=True)

def main():
    block=read_data(sys.argv[1])
    steps={'D01':2,'D02':5,'D03':10,'D11':3,'D12':9,'D13':12,'D22':12,'D23':6,'D33':5}
    require(set(steps)==set(block['pairs']))
    for name in sys.argv[2:] or ('D23','D33','D13','D22','D03','D12','D02','D01','D11'):
        box=Rectangle(name,block["pairs"][name],block["shapes"])
        run(box,steps[name],Fraction(43627,100000),Fraction(4366,10000))
    print('PASS: integer replay of requested rectangles',flush=True)

if __name__=='__main__':main()
