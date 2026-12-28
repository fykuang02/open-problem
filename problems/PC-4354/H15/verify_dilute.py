"""H15 3/4 density strip. Adapted from H3/submission/wang/prepare34.py.
The transformation is used only to propose the dyadic trial verified below.
No data files are written.
"""
from pathlib import Path
import argparse,sys,hashlib
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import verify_strip as strip
import numpy as np
SHA='073065e4fbbc8778f7c2a3a43f68763392807d4db84fdc4f06c1989ae6a74842'
DEFAULT=ROOT/'strip16x4_n3-4.npz'
def need(ok):
    if not ok: raise ArithmeticError('Trial data check failed')

def convert(src):
    need(hashlib.sha256(src.read_bytes()).hexdigest()==SHA)
    with np.load(src,allow_pickle=False) as z:
        rec=z['rec']; coeff=z['body'].astype(np.int64)
        coeff[coeff==-128]=z['big']
        exponents=z['exps'].astype(np.int64)+13
        need(0<=min(exponents)<=max(exponents)<=10)
        need(rec.dtype==np.dtype('<i2') and max(abs(coeff))<2**16)
        need((int(z['Lx']),int(z['Ly']),int(z['N']))==(16,4,48))
    a=b=0
    blocks=[]
    for i,n,j,s,t,N,J,r,c in rec.tolist():
        raw=coeff[a:a+r*c].reshape(r,c)<<exponents[b:b+c]
        a+=r*c
        b+=c
        den=j+1 if s==1 else 1
        # Count passed half-integer boundaries by vectorized integer bisection.
        need(1<=den<=65)
        test=4*raw*raw
        v=np.zeros_like(raw)
        for bit in range(14,-1,-1):
            w=v+(1<<bit)
            bound=den*(2*w-1)**2
            v=np.where((test>bound)|((test==bound)&(w%2==0)),w,v)
        need(0<=int(v.min())<=int(v.max())<2**15 and 1<=den<=65)
        test=4*raw*raw
        lo=den*np.maximum(0,2*v-1)**2
        hi=den*(2*v+1)**2
        need(np.all((lo<=test)&(test<=hi)))
        need(np.all(((test!=lo)&(test!=hi))|((v%2)==0)))
        blocks.append((np.sign(raw)*v).ravel())
    need(a==len(coeff) and b==len(exponents))
    data=np.concatenate(blocks).astype('<i2')
    for block,digest in ((rec,'b9e7d904cd74829ef9752adf6c85d838943610023aa45470819bd87626f6ad95'),
                         (data,'8ad19b53a380215dda0225dc04511f89aa551c838f59558686899af151fd5bf5')):
        need(hashlib.sha256(block.tobytes()).hexdigest()==digest)
    return strip.expand(rec,data.astype(np.int64),64,48,digest)[0]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=DEFAULT)
    sites=strip.balance(convert(parser.parse_args().input))
    need(len(sites)==64)
    strip.check(*strip.contract(sites),L=64)
