from itertools import product
# Triple = integer, golden coefficient, s coefficient in reflected coordinate.
for length in range(2,12,2):
    words=0
    for cells in product((-2,0,3),repeat=length):
        u=v=h=0
        cuts=[(2,1,2),(0,-1,1)]
        for l in range(length+1):
            if l%2==0:
                assert h==l
                cuts.append((1-u,-v,-h))
            else:
                assert h==-(l-1)
                cuts.append((u,v-2,h-1))
            if l<length:
                a=2*cells[l]+1
                u,v,h=-u+(a if l%2==0 else 0),-v+(a if l%2 else 0),-h+2*(l%2)
        assert all(t[2]==2-i for i,t in enumerate(cuts))
        for i,p in enumerate(cuts):
            for j in range(i):
                q=cuts[j]
                assert abs(p[0]-q[0])+abs(p[1]-q[1])<=7*(i-j)+6
        words+=1
    print("Half-steps",length,"formal reflection words",words)
