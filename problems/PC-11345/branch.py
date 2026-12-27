"""Jiang et al., arXiv:2602.14892 Fig. 3. Graphical inputs, J1=1."""
from math import pi
# panel, branch, width, probe, center, right, readings at 0/center/right,
# symmetric reading tolerance at each point
for panel,branch,W,q,c,b,y0,yc,yb,err in [
   ('d','LE',6,'K',.4,.6,.20,2.95,1.75,.12),
   ('f','LE',9,'K',.2,.4,.35,3.05,1.62,.12),
   ('g','HE',6,'M',.4,1.4,.14,.67,.22,.07),
   ('h','HE',8,'M',.3,.6,.04,.86,.31,.07),
]:
    gap=yc-y0-yb-3*err
    assert gap>0
    print(panel,branch,W,q,'window',round(.5*c,3),round(.5*(c+b),3),
          'weight floor %.6f'%(.1*pi*gap),'extra uniform tolerance %.6f'%(gap/3))
