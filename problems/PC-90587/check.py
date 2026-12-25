"""Cosine bonds. Check averaging and the fluctuation clock."""
from math import cos, sin, exp, pi
A = B = 0.
for gamma, T in ((.7,.43),(1.2,1.17)):
    angles = [2*pi*i/2048 for i in range(2048)]
    measure = [exp(cos(x)/T) for x in angles]
    def mean(f): return sum(f(x)*w for x,w in zip(angles,measure))/sum(measure)
    # Integration by parts on the circle.
    c = .5*mean(lambda x: cos(x)**2)
    assert abs(c-.5*(1-T*mean(cos)))<2e-14
    A += gamma*c
    B += gamma*T*c
    print("gamma %.2f T %.2f c %.10f"%(gamma,T,c))
print("A %.10f B %.10f"%(A,B))
for d in (.3,.7,.95,0.):
    s = (1-d**8)/(8*A)
    var = 128*B*(1-d**14)/(14*A)
    n = 100000
    test = 128*B*s*sum((1-8*A*s*(j+.5)/n)**.75 for j in range(n))/n
    assert abs(var-test)<2e-8
    print("d %.2f time %.10f passage variance %.10f"%(d,s,var/(8*A)**2))
