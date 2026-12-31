import mpmath as mp
mp.mp.dps=100
for n in [3,6,12,24,36]:
 C=mp.matrix(n+1,n)
 for j in range(n+1):
  for k in range(n):C[j,k]=2/(mp.pi*(2*j-2*k-1))
 s=[mp.sqrt(t) for t in mp.eigsy(C.T*C,eigvals_only=True)][::-1]
 W=(1+s[0]**2)/(1-s[0]**2)
 H=(3+mp.sqrt(8))**(2*n)/mp.sqrt(n)
 v=[(1+e*x*y)/(1-e*x*y) for x in s for y in s for e in (1,-1)]+[mp.mpf(1)]*(2*n+1)
 assert len(v)==n*n+(n+1)**2 and mp.almosteq(W,max(v))
 print(n,'W/H, relative excess times n, tilted ratio at t=1',
       *(mp.nstr(t,10) for t in (W/H,n*(mp.fsum(v)/W-1),mp.fprod(1+t/W for t in v))))
