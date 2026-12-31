"""Independent width-32 reconstruction and comparison to the published ceilings.
No file from #15573 is loaded by this program.
"""
import runpy
from pathlib import Path
from fractions import Fraction as F
assert __debug__, "Run without optimization"
api=runpy.run_path(str(Path(__file__).with_name("verify.py")))
A=api["load_rows"](32)
estimate=api["estimate"]
ceil=api["ceil"]
pub=[(21579,2826223,60000000,3548142),(74937,3446208,31517648,4887716),
(158863,4159797,28793038,7292660),(199917,4390746,27239153,8274013),
(252742,4681971,26734414,9764236)]
def kernel(Q, W=32):
    return (F(23,8)*Q**3+F(2,W+2)*max(0,1+Q+Q**2-5*Q**3)
        +F(1,(W+2)**2)*max(0,2+3*Q+4*Q**2-10*Q**3))
if __name__=="__main__":
    print("Rows",len(A),"trees",sum(A.values()))
    assert len(A)==132698 and sum(A.values())==886328498
    limits=[0,20000,22500,24000,24500,25000,25500,26000,26100,26200,26240,26250]
    assert F(limits[0],100000)==0 and F(limits[-1],100000)==F(21,80)
    print("Endpoints and upward ceilings of 10^7 times (T,C,K,C+4KT/(1-C))")
    for i,(l,r) in enumerate(zip(limits,limits[1:])):
        a,b=F(l,100000),F(r,100000)
        assert a<b
        T,C,K0,v0=estimate(A,32,a,b,original=True)
        if i<len(pub):
            old=tuple(map(ceil,(T,C,K0,v0)))
            print("Qian",a,b,old)
            assert old==pub[i] and C<1 and v0<1
        K=kernel(1-a)
        assert T>0 and K>0 and 0<=C<1 and 4*K*T<(1-C)**2
        v=C+4*K*T/(1-C)
        print("New",a,b,tuple(map(ceil,(T,C,K,v))))
        assert 0<v<1
    print("PASS: all eleven intervals through 21/80")
