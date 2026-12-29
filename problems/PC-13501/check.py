from math import pi, expm1, sqrt, log, fsum

def energy_gain(L,kind):
    # tau term omitted, reports L times the magnitude of the nonlocal gain
    # dimensionless test kernels, B=1 and 1/4 in cases 0 and 1
    def delta(q):
        if kind==0: return q/(1+q)
        if kind==1: return 1/(2-(q/(1+q)))-0.5
        return expm1(-q*q)**2
    return L*fsum(delta(2*pi*j/L)/(pi*j)**2 for j in range(1,60*L,2))

for kind,name in enumerate(["Coulomb","gate","compensated"]):
    for L in (128,512,2048):
        v=energy_gain(L,kind)
        slope=(energy_gain(2*L,kind)-v)/log(2)
        if kind==2:
            assert v + L/(pi*pi*(60*L-1)) < sqrt(pi)/2
        print(name,L,"gain %.7f log-slope %.7f"%(v,slope))
    assert abs(slope-[1/pi,1/(4*pi),0][kind])<2e-5
