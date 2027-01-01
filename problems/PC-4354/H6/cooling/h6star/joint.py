"""Recontract the four joint slopes and check all common-field endpoints."""
from transport import *
import front
# (strip index, common-field increment per unit of cooling, upper bound)
limits={(4,0):F('.14943'),(5,0):F('.207'),(4,5):F('2.460'),(3,2):F('.597')}
def verify():
    cf.quadrature()
    bl=shortmaps()
    for (i,r),cap in limits.items():
        fg=inputs(bl,i)
        with np.load(path(i,r),allow_pickle=False) as sol:
            val,err=certify(bl,fg,r,sol)
        assert val<cap
        print('strip',i,'shift rate',r,'ceil in units 1e-9',math.ceil(val*10**9),'cap',cap,'rounding charge <=',math.ceil(err*10**9),'units',flush=True)
def cover(T=F('.244694'),L=F('1.0000008')):
    front.v.checks(F('.24471'),F('1.0000008'),0,0)
    p,l=front.p,front.l
    assert F('.24')<T<t and 1<L<l*u
    assert L**2*front.v.bound(T)/(128*T)<F(99,100)**2/4
    assert 8/l**2<16*T/(p*L)
    caps={'f_s4.npz':F('1.2461710'),'f_s5.npz':F('1.2461865')}
    transfers={'f_s3.npz':(2,limits[3,2]),'f_s4.npz':(5,limits[4,5])}
    rates={'f_s4.npz':limits[4,0],'f_s5.npz':limits[5,0]}
    left={'f_s4.npz':('f_s3.npz',F('.23')),'f_s5.npz':('f_s4.npz',F('.30'))}
    bounds=json.loads((root/'bounds.json').read_bytes())
    assert root==front.repo
    rows=[]
    for z in bounds:
        name=z['file']
        lo=list(map(F,z['lower']))
        if name in caps:
            assert caps[name]<lo[0]
            lo[0]=caps[name]
        a=rates.get(name,F(z['slope']))
        for y in (T,t):
            delta=t-y
            end=[g+a*delta for g in lo]
            if name in left:
                n,h=left[name]
                (x,_),(x1,_)=z['vertices']
                assert F(x1)-F(x)==h
                d=transfers[n][0]*delta
                assert 0<=d<h
                end[0]+=(end[1]-end[0])*d/h
            if name in transfers:
                end.append(lo[1]+delta*transfers[name][1])
            for j,g in enumerate(end):
                assert 0<g and g*p*L<16*y
                rows.append((16*y/(p*g),name,j,str(y),g))
    for val,n,j,s,g in sorted(rows)[:6]:
        print(n,j,'T',s,'ceiling in 1e-12',math.ceil(g*10**12),'lambda floor in 1e-12',int(val*10**12))
    print('accepted',T,'exponent',L/4)
if __name__=='__main__':
    if not __debug__:raise ArithmeticError('run without -O')
    verify()
    cover()
