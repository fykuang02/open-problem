"""Choose the dual cones. The proof uses only the output, checked separately."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from trial import exp,samples,A,np
import gzip,struct
def make(n=96,seed=A):
    scale=10**8
    y=exp(seed,*samples(n),p=.253,alpha=.0001)[4].reshape(n+1,n+1,6,6)
    q=np.rint(y*scale).astype(np.int64)
    q+=np.eye(6,dtype=np.int64)*12
    raw=bytearray()
    for i in range(n+1):
        for j in range(i+1):
            mat=q[j,i]
            raw.extend(struct.pack('<21i',*mat[np.triu_indices(6)]))
    path=Path(__file__).with_name('cones.gz')
    path.write_bytes(gzip.compress(bytes(raw),mtime=0))
    print(n,'triangle',len(raw)//84,'bytes',path.stat().st_size,seed)
if __name__=='__main__':make()
