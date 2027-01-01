"""Quick exact verification of the envelope after the CAR and star contractions in extend.py."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'upstream'))
import check_field as cf
import angular
t,u=F(245,1000),F(319,1000)
def atanrec(n,k):return sum((F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k)),F(0))
def verify(T0,lam,refine=True):
    assert F(1,5)<=T0<t and 1<lam<F(11,10)
    assert cf.PI_LO<16*atanrec(5,12)-4*atanrec(239,13)
    assert cf.PI_HI>16*atanrec(5,13)-4*atanrec(239,12)
    docs=json.loads((root/'bounds.json').read_text(encoding='utf8'))
    assert len(docs)==15
    peaks=json.loads((root/'peak.json').read_text(encoding='utf8')) if refine else {}
    if refine:
        assert set(peaks)=={'f_s4.npz','f_s5.npz'}
        witness=peaks['f_s4.npz']
        assert F(witness['vacuum_base'])>F('1.24615')
        assert F(witness['vacuum_slope'])>F('-.598')
        assert F('1.24615')-F('.045')*F('.598')>F('1.2192')>16*F(1,5)/cf.PI_LO
    done=[];rows=[]
    for row in docs:
        V=[(F(x),F(y)) for x,y in row['vertices']]
        gamma=F(row['slope'])
        low=list(map(F,row['lower']));high=list(map(F,row['upper']))
        if row['file'] in peaks:
            peak=peaks[row['file']]
            assert F(peak['base'])<low[0]
            low[0]=F(peak['base'])
        assert len(low)==len(V)==len(high)
        k=[]
        for j,(a,b) in enumerate(zip(low,high)):
            k.extend([(T0,a+(t-T0)*gamma),(t,a),(u,b)])
            rows.extend((16*T/(cf.PI_HI*v),T,v,row['file'],j) for T,v in k[-3:])
        assert all(0<v<16*T/(cf.PI_HI*lam) for T,v in k),row
        done.append(((T0,u),-176,V,row['rays'],k,row['symmetric']))
    limit,temp,cost,file,j=min(rows)
    print(f'Limiting corner {file}[{j}] at T={float(temp):g}, kappa <= {cf.up(cost,11)}, lambda >= {cf.down(limit,10)}')
    nb=angular.bound(176)
    assert nb<128*T0/(cf.PI_HI*lam*lam)
    a=F(176,4096)
    elementary=2+80*a+864*a*a
    assert nb<elementary and elementary*lam*lam/(128*T0)<F(99,100)**2/4
    print('Elementary angular estimate',cf.up(elementary,10),
          'with heat exponent <=',cf.up(elementary*lam*lam/(128*T0),10),'below 0.245025')
    assert lam<u*cf.PI_LO
    assert 8/(cf.PI_LO**2)<16*T0/(cf.PI_HI*lam)
    cf.verdict(done)
    print(f'All sectors, T >= {float(T0):g}, eta >= {lam/4} = {cf.down(lam/4,10)}, N <= {cf.up(nb,10)}')
if __name__=='__main__':
    verify(F('0.2448'),F('1.00007'),False)
    verify(F('0.24472'),F('1.00004'))
    verify(F('0.24471'),F('1.0000008'))
