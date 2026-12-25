"""Exact Bernstein certificates combining CAR residuals and other-density trials.
First verify algebra/rows.json and the n=3/4 contraction as explained in README.
"""
from pathlib import Path
import json,sys
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from inputs import need
from wang.verify_fields import neel,trial

def rows():
    raw=json.loads((ROOT/'endpoints.json').read_bytes())
    alg=json.loads((ROOT/'algebra'/'rows.json').read_bytes())
    need(len(raw)==len(alg)==6,'number of rows')
    for r,w in zip(raw,alg,strict=True):
        need(w['cell']==r['cell'] and w['digit']==r['digit'],'ordering')
        need(w['width16']==r['L'] and w['mu16']==r['mu16'][1-r['digit']],'fields')
        need(w['terminal']==r['centered'],'terminal coefficients')
        need(0<w['anchor8192']<=8192*w['plain']<=8192*r['Res'],'improved residual')
        a,b,c,d,f=w['terminal']
        need(c>0 and d+f==0 and d>=0,'signs')
    return alg

ref=F(721344,10**6)
trial1=F(858591473,10**9)
trial2=F(465,1000)
m1=8*(trial1-ref)
m2=8*(ref-trial2)
caps=(lambda x:trial1-x/8,lambda x:ref,lambda x:trial2+x/8)

def line(row,t,u):
    a,b,c,d,f=row['terminal']
    return a+F(7*b,16)+c*t+F(d,8)*u-F(row['anchor8192'],8192*row['width16'])

def gap(rows,j,x,t,u):
    high,low=rows[2*j:2*j+2]
    w=(16*x-low['mu16'])/high['width16']
    need(0<=w<=1,'interval weights')
    return w*line(high,t,u)+(1-w)*line(low,t,u)

def test(rows,j,x0,x1,cap,t):
    a,b,c=[gap(rows,j,x,t,cap(x)) for x in (x0,(x0+x1)/2,x1)]
    vals=a,2*b-(a+c)/2,c
    need(x0<x1 and min(vals)>0,'strict Bernstein gap')
    print('Cell',j,'on',x0,'to',x1,'floors of Bernstein coefficients',tuple(q//1 for q in vals))

def run():
    v=rows()
    trial()
    neel()
    need(1<m1<m2<F(9,4),'trial switches')
    t=F(81569451,10**9)
    need(8*t*t<F(230714,10**6)**2,'global conversion')
    for j,a,b,k in [(0,-4,1,0),(1,1,m1,0),(1,m1,m2,1),(1,m2,F(9,4),2),(2,F(9,4),F(19,2),2)]:
        test(v,j,F(a),F(b),caps[k],t)
    print('PASS global bound A < 0.230714 with pair expectation <=',t)
    small=F(8131727,10**8)
    need(8*small*small<F(23,100)**2,'target conversion')
    # Restrict the undecided interval using only fixed rational comparisons.
    for j,a,b,k in [(0,-4,1,0),(1,1,F(1083,1000),0),(1,F(2061,1000),F(9,4),2),(2,F(9,4),F(19,2),2)]:
        test(v,j,F(a),F(b),caps[k],small)
    print('PASS A < 0.23 comparison outside (1.083, 2.061)')
    # Check where these comparisons alone run out, without inferring feasibility of any state.
    x=m1
    z=gap(v,1,x,small,ref)
    slope=gap(v,1,x,1,ref)-gap(v,1,x,0,ref)
    need(z<0 and slope>0 and gap(v,1,x,F(8131729,10**8),ref)<0,'test inside')
    need(8*F(8131729,10**8)**2>F(23,100)**2,'inside conversion')
    print('At mu =',x,'this affine combination still allows t >= 8131729/10^8')
    print('At t=8131727/10^8, normalized deficit in billionths, rounded up:',-((z/slope)*10**9//1))

if __name__=='__main__':run()
