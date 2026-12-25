"""Probe parity-resolved counting around shifted energies on a regular grid.
The simulation uses rational frequencies for exact dynamic programming.
"""
from math import exp,log,pi
from random import Random

rng=Random(423)
for M in (12,32,64,112):
    scale=8*M
    freq=[scale+8*i+4+rng.choice([-1,0,1]) for i in range(M)]
    # bins at R - 1/4, R - 5/4 and R - 9/4
    edge=scale*M
    even,odd=[1]+[0]*edge,[0]*(edge+1)
    for h in freq:
        for i in range(h,edge+1):
            even[i]+=odd[i-h]
            odd[i]+=even[i-h]
    lo,hi=0,2
    for _ in range(64):
        beta=(lo+hi)/2
        es=sum((w/scale)/(exp(beta*w/scale)-1) for w in freq)
        if es>M:
            lo=beta
        else:
            hi=beta
    rows=[]
    for j in range(3):
        end=edge-j*scale
        rows.append([sum(row[end-scale//2:end]) for row in (even,odd)])
    total=sum(rows[0])
    ratios=[sum(row)/total*exp(beta*j) for j,row in enumerate(rows)]
    imbalance=max(abs(a-b)/(a+b) for a,b in rows)
    print("M",M,"log rank/M",round(log(total)/M,7),
          "tilt-corrected",*[round(x,6) for x in ratios],
          "max parity imbalance",round(imbalance,6))
assert imbalance<.005 and max(abs(x-1) for x in ratios)<.04
# Independent check of the signed sinc minorant's integral.
# int sinc^4 = 2*pi/3, int x^2 sinc^4 = pi/2, over R.
A=4
integral=2*pi/(3*A)-2*pi/A**3
assert integral>0
print("minorant integral",round(integral,9))
