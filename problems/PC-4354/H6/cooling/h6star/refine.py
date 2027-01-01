"""Exact checks of the improved projected residuals, using a shared odd two-point Gram."""
from project import *
proved={4:12461710,5:12461865}
if __name__=='__main__':
    if not __debug__:raise ArithmeticError('run without -O')
    for j in (5,4):
        a=solve(j,True)
        req(a<=proved[j]*10**6)
        print('proved',j,proved[j],'/ 10^7',flush=True)
