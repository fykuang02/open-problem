from fractions import Fraction as F
n = 8
c = F(6,5)
w = [F(1)]*n
for j in reversed(range(n)):
    w[j] += sum(w[i]*c/n for i in range(j+1,n))
def b(prefix,z):
    raw = F(1,2)+c/n*sum((v-F(1,2)) for v in prefix)+F(z,16)
    return min(F(1),max(F(0),raw))
tot = [F(0)]*7
def rec(x,y,mass,A,M):
    i = len(x)
    if i == n:
        D = sum(a!=b for a,b in zip(x,y))
        assert D<=A+M
        for j,v in enumerate([1,D,D*D,A,A*A,M,M*M]):
            tot[j]+=v*mass
        return
    p,q = b(x,0),b(y,1)
    aa = abs(p-b(x,1))
    for a,d,t in [(1,1,min(p,q)), (0,0,1-max(p,q)), (1,0,max(p-q,0)), (0,1,max(q-p,0))]:
        if t:
            rec(x+[a],y+[d],mass*t,A+w[i]*aa,M+w[i]*(int(a!=d)-abs(p-q)))
rec([],[],F(1),F(0),F(0))
z,D,D2,A,A2,M,M2 = tot
assert z==1 and M==0 and D<=A and M2<=max(w)**2*D
assert D2<=2*A2+2*max(w)**2*A
print("W %.8f  ED %.8f  ED2 %.8f"%(max(w),D,D2))
print("EA %.8f  second moment bound %.8f"%(A,2*A2+2*max(w)**2*A))
