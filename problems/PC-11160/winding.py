"""Binary chain complex and logical dephasing on rectangular tori."""
def rank(words):
    basis = {}
    for a in words:
        while a:
            i = a.bit_length()
            if i not in basis:
                basis[i] = a
                break
            a ^= basis[i]
    return len(basis)

def overlap(a, b):
    return (a & b).bit_count() % 2

for L,w in [(20,4),(31,5),(62,9)]:
    def e(x,y,d):
        return 1 << (2*((x%L)*w+(y%w))+d)
    star,face = [],[]
    for x in range(L):
        for y in range(w):
            star.append(e(x,y,0)|e(x,y,1)|e(x-1,y,0)|e(x,y-1,1))
            face.append(e(x,y,0)|e(x,y,1)|e(x+1,y,1)|e(x,y+1,0))
    assert rank(star)==rank(face)==L*w-1
    assert all(not overlap(a,b) for a in star for b in face)
    z,xl = [],[]
    for d, same, other, out in [(1,face,star,z),(0,star,face,xl)]:
        used=0
        for x in range(0,L-4,5):
            word=sum(e(x,y,d) for y in range(w))
            assert all(not overlap(word,s) for s in other)
            out.append(word)
            nb=word
            for s in star+face:
                if word & s:
                    nb |= s
            assert not used & nb
            assert nb.bit_count() <= 13*w
            used |= nb
        assert len(out)==L//5 and rank(same+out)==L*w
    assert all(not overlap(a,b) for a in z for b in xl)
    print("L, w, disjoint copies per generator",L,w,len(z))
for i in range(4):
    for j in range(4):
        assert sum((-1)**overlap(i^j,g) for g in range(4))==4*(i==j)
print("two commuting bits give complete logical dephasing")
