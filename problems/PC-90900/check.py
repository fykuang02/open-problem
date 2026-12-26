"""Geometry and constants. Distances are on the periodic square lattice."""
from math import log, exp

def sets(L):
    m = L//2
    D = [0]*m
    nbr = []
    for i in range(L):
        for j in range(L):
            D[i//2 if i%2==0 else j//2] |= 1<<(i*L+j)
            nbr.append(sum(1<<(((i+a)%L)*L+(j+b)%L)
                           for a,b in [(1,0),(-1,0),(0,1),(0,-1)]))
    def near(x):
        res=0
        while x:
            bit=x & -x
            x^=bit
            res|=nbr[bit.bit_length()-1]
        return res
    allsites=(1<<(L*L))-1
    assert sum(D)==allsites and sum(d.bit_count() for d in D)==L*L
    for d in D:
        reached=d & -d
        while True:
            y=near(reached)
            new=reached | ((y | near(y)) & d)
            if new==reached:
                break
            reached=new
        assert reached==d
        assert all(d==e or near(d)&e for e in D)
    if L==4:
        count=0
        for A in range(1,allsites):
            O=allsites^A
            bd=A & near(O)
            reps=bd | near(bd)
            assert reps.bit_count()<=5*bd.bit_count()
            for mask in range(1<<m):
                hidden=[d for i,d in enumerate(D) if mask>>i&1]
                # C may be any subset of O with B avoiding all hidden bits.
                # Requiring control of all hidden occurrences in O is stronger.
                side=O if any(not (d&O) for d in hidden) else A
                assert all(not (d&side) or (d&reps) for d in hidden)
                count+=1
        print(count, "cuts with hidden-set choices checked")
    print("L",L,"bits",m,"two-step connected, pairwise adjacent")
for L in (4,6,8,16,32):
    sets(L)

def h(x):
    return -x*log(x)-(1-x)*log(1-x)
delta=2**-10
assert 5*h(delta)<.04<(.8-.001)*exp(-2.5)
# Upper bound after dividing out exp(-5L/4). The polynomial's
# log derivative is at most 2/L, hence this decreases for L >= 4.
assert 4*(1+40+16*log(2))*exp(-35)<.001
assert log(2)>h(.25)
print("short-distance entropy budget %.8f, packing rate %.8f"%(5*h(delta),log(2)-h(.25)))
