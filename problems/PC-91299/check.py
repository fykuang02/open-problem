from fractions import Fraction as f
m,R,eps=64,10**8,f(1,10**24)
T=f(R,m)
stall=m*R*(f(1,10**12)+6/T**2)
assert stall<f(1,16)
mult=4*(2*m-1)
spread=f(49,100)*m*(m*m-1)/12
assert spread>10000
tail=4*(f(1,64)+f(1,32))
assert tail+f(10*mult,10000)<f(70,100)
assert f(10*8*2*10**12,1)/f(49,100)<400*10**12
assert 1/eps+400*10**12+10*mult*R/eps<6*10**35
assert 3*f(1,10**37)<f(1,10**36)<f(1,6*10**35)
print('cut bound',stall,'block variance bound',spread)
print('tail plus block coefficient cap',tail+f(10*mult,10000))
print('deficit and factor margins verified')
