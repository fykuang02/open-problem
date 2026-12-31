from fractions import Fraction as Q
# Integrated gap on weighted step paths versus the layer-cake formula.
for p in (1,2,3):
    m = 128
    gap = [Q(j,m)**p for j in range(1,m+1)]
    v = [Q(2*j,m*(m+1)) for j in range(1,m+1)]
    direct = sum(a/b for a,b in zip(v,gap))
    layer = sum(v)+sum(sum(v[:j+1])*(1/x-1/y)
                       for j,(x,y) in enumerate(zip(gap,gap[1:])))
    assert direct==layer
    print('power',p,'integrated reciprocal gap %.7g' % float(layer))
# Radius R, local norm and volume branching in d = 2.
assert 2*3 + Q(5,2)==Q(17,2)
assert (Q(17,2)+1)/3==Q(19,6)
