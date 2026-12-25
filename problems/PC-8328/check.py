"""A renewal control case, not a chaotic-chain simulation. NumPy/SciPy."""
import math
import numpy as np
from scipy.stats import poisson,norm
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
levels=(.18,.025)

def contours(t):
    x=np.arange(int(t/2-2*math.sqrt(t)),int(t/2+3*math.sqrt(t))+1)
    # One deterministic right jump after every two rate-one Poisson events.
    def C(x): return (poisson.sf(2*x,t)+poisson.sf(2*x+1,t))/2
    def Ct(x): return (poisson.pmf(2*x,t)+poisson.pmf(2*x+1,t))/2
    def interp(f):return CubicHermiteSpline(x,f(x),(f(x+1)-f(x-1))/2)
    f,g=interp(C),interp(Ct)
    pos=np.array([brentq(lambda a:f(a)-l,x[1],x[-2]) for l in levels])
    vel=-g(pos)/f(pos,1)
    w=(pos[1]-pos[0])
    return pos,(w/math.sqrt(t)),t*(vel[1]-vel[0])/w
target=(norm.isf(levels[1])-norm.isf(levels[0]))/2
print('prediction width / sqrt(t) = %.8f, slope = 0.5'%target)
for t in (200,800,3200,12800,51200):
    pos,width,slope=contours(t)
    print('t=%d width/sqrt(t)=%.8f slope=%.8f'%(t,width,slope))
assert abs(width-target)<.003 and abs(slope-.5)<.02
