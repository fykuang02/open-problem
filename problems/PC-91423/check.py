from fractions import Fraction as Q
a=Q('0.70710678118')
A=Q('0.70710678119')
b=1-A
u=1-a
s=Q('.685565461')
assert 2*a*a<1<2*A*A and s*s>Q('.47')
B=Q('.099125')
m=a*(Q('.25')-u*u/2)
assert min(m,2*m-A*(A/2-a*a/4))>B
F=Q('1.5')-2*A-Q('.00285')
assert B-F<Q('.21')*Q('.654')*Q('.119')
assert F+Q('.059')*Q('.941')*(Q('.999999')/Q('.762')-1)-Q('.118')*Q('.00537')>B
assert Q('1.5')-2*A+a*min(Q('.10')*(b-Q('.10')),b*b/4)>B
for t in (Q('.017'),Q('.10')):
 val=b/3+(b+Q('.05'))**2*t-(A+(u+Q('.05'))/2)*t*t-2*((Q('.05')+t/2)**3+Q('.05')**3)/3
 assert val>B
 print('halfway lower',float(val))
h,c,z=Q('.10'),Q('.762'),Q('1.31')
v=z*Q('.21')
assert 4*h+2*v<1 and u+v<Q('.654')<a<c and 2*s+Q('.00478')<2*a
assert 1-c-Q('.173')>Q('.064') and 1-c-Q('.173')/2>h
assert v*v<Q('.654')*Q('.164') and 2*z*b>c>v and z<Q('1.5')
assert b*b-(A+u/2)*Q('.017')>h*A
lower=2*b/3+h*(2*(1-c)-h)*(4*(a-s)-Q('.00606'))-Q('.000020')
print('lower with outward rounding',float(lower))
assert lower>Q('.198254')>2*B
