from math import log,pi,isclose
for a,b in ((1.,2.),(.2,2.3)):
    G=2*pi*log(b/a)
    for C in (-2.0,1.2):
        solvent=(G*C)/G
        assert isclose(solvent,C)
        for r,sgn in ((b,1),(a,-1)):
            eta=0.9
            # Outer or inner point on positive x axis.
            dx_uy=-C/r**2
            dy_ux=-C/r**2
            assert isclose(dx_uy-dy_ux,0)
            load=-eta*(dx_uy+dy_ux)
            assert isclose(load,2*eta*(sgn/r)*(sgn*C/r))
            print('radius',r,'circulation / (2 pi)',C,'odd load',round(load,6))
