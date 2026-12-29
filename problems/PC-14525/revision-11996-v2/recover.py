"""Recover quantized projected density weights from the vector plot of Ciardi et al.
Source: arXiv:2606.30589, p. 3, Fig. 3(a). No PDF or graphics are saved.
Optional check. Requires numpy and pypdf. A local PDF path can be passed.
"""
import hashlib, io, sys, urllib.request
from pathlib import Path
import numpy as np

def decode(content):
    colors=[]
    rgb=None
    for line in content[:content.index('(a)Tj')].splitlines():
        if ' rg' in line:
            rgb=tuple(map(float,line.split(' rg')[0].split()[-3:]))
        if line.endswith(' re f'):
            x,y,w,h=map(float,line.split()[-6:-2])
            if w<=2 and h<=2:
                i,j=divmod(len(colors),40)
                assert abs(x-(26.25+i*45.75/40))<0.006
                if j!=39:
                    assert abs(y-(48.75-(j+1)*45.75/40-.75))<0.006
                colors.append(rgb)
    grid=np.array(colors).reshape(40,40,3)
    # Rounded RGB knots read from the piecewise-linear Blues palette.
    pal=np.array([[969,984,1000],[871,922,969],[776,859,937],[620,792,882],
                  [420,682,839],[259,573,776],[129,443,710],[31,318,612],[31,188,420]])/1000
    s=np.interp(-grid[:,:,1],-pal[:,1],np.arange(9)/8)
    check=np.stack([np.interp(s,np.linspace(0,1,9),c) for c in pal.T],axis=2)
    assert np.abs(check-grid).max()<1.4e-6
    den=next(k for k in range(1,3000) if np.abs(k*s-np.rint(k*s)).max()<0.0022)
    assert den==2051
    counts=np.rint(den*s).astype(int)
    assert counts.sum()==76800
    return counts

def check():
    from pypdf import PdfReader
    if len(sys.argv)==2:
        buf=Path(sys.argv[1]).read_bytes()
    else:
        buf=urllib.request.urlopen('https://arxiv.org/pdf/2606.30589',timeout=60).read()
    assert hashlib.sha256(buf).hexdigest()=='a201db323181332097e564e5060e067835d29583f229f7b1a488f8bf531b935d'
    pdf=PdfReader(io.BytesIO(buf))
    content=pdf.pages[2]['/Resources']['/XObject']['/Im3'].get_object().get_data().decode('latin1')
    counts=decode(content)
    sparse=np.loadtxt(Path(__file__).with_name('projected.csv'),skiprows=1,delimiter=',',dtype=int)
    assert np.array_equal(sparse,np.column_stack((*np.nonzero(counts),counts[counts>0])))
    print('Projection verified',counts.shape,counts.sum())

if __name__=='__main__':
    check()
