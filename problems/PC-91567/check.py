from fractions import Fraction as F
for lam in (F(1,100), F(1,4), F(49,100)):
    a = 1 + lam
    for rho in (F(-1,3), F(1,9), F(1,3)):
        B=((-lam,0),(-2*lam*rho,-a))
        Q=((1,rho),(rho,1))
        V=(1/(2*lam),1/(2*a))
        for i in range(2):
            for j in range(2):
                assert B[i][j]*V[j]+B[j][i]*V[i]+Q[i][j]==0
        for x in (-3,0,5):
            assert (-2*lam+4*lam**2*x**2)/2 + lam*x*(-2*lam*x)+lam == 0
print("9 OU covariance and 27 Gaussian weight identities passed")
