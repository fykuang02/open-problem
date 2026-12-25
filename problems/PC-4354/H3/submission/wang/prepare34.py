"""Construct the n=3/4 integer trial from Wang's public tensor coefficients.
Run with --fetch explicitly to retrieve the single missing data file.
No code from the external repository is downloaded or executed.
"""
import hashlib,sys,argparse
from pathlib import Path
from urllib.request import Request,urlopen
import numpy as np
ROOT=Path(__file__).resolve().parent
URL=('https://raw.githubusercontent.com/wjw12/hubbard-2d-certificates/'
     'e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/density/strip16x4_n3-4.npz')
SHA='073065e4fbbc8778f7c2a3a43f68763392807d4db84fdc4f06c1989ae6a74842'
DEFAULT=ROOT/'strip16x4_n3-4.npz'

def need(ok):
    if not ok: raise ArithmeticError('Trial data check failed')

def convert(src):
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
    out=ROOT/'n34.npz'
    if out.is_file():
        with np.load(out,allow_pickle=False) as z:
            need(np.array_equal(z['rec'],rec) and np.array_equal(z['body'],data))
            need((int(z['Lx']),int(z['Ly']),int(z['N']))==(16,4,48))
    else:
        with out.open('xb') as file:
            np.savez_compressed(file,Lx=np.int64(16),Ly=np.int64(4),N=np.int64(48),rec=rec,body=data)
    print('PASS integer trial coefficients,',len(data),'entries, maximum',int(max(abs(data))))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path,nargs='?',default=DEFAULT)
    p.add_argument('--fetch',action='store_true')
    args=p.parse_args()
    src=args.source
    if not src.exists() and args.fetch:
        with urlopen(Request(URL,headers={'User-Agent':'H3-trial-check'}),timeout=150) as stream:
            raw=stream.read(1502064)
        need(hashlib.sha256(raw).hexdigest()==SHA)
        with src.open('xb') as f:f.write(raw)
    need(hashlib.sha256(src.read_bytes()).hexdigest()==SHA)
    convert(src)
if __name__=='__main__':main()
