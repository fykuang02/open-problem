from collections import Counter
for last in (2,3,11,33,85):
    seen = Counter()
    j = 0
    while 2**j <= last:
        s = 2**j
        count = (last+s-1)//s
        for i in range(count):
            neighbors = [k for k in range(count) if abs(i-k)>=2 and abs(i//2-k//2)==1]
            assert len(neighbors) <= 4
            for k in neighbors:
                assert 2<=abs(i-k)<=3
                for a in range(i*s,min(last,(i+1)*s)):
                    for b in range(k*s,min(last,(k+1)*s)):
                        seen[a,b] += 1
                        assert abs(a-b)>=s+1
        j+=1
    assert all(seen[a,b]==int(abs(a-b)>1) for a in range(last) for b in range(last))
    print(last,'basic cells,',len(seen),'ordered distant pairs covered exactly once')
