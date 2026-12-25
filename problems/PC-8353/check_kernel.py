from fractions import Fraction as F

a, N, M, Q = F(2,3), 500, 30000, 10**12

def coeff(z):
    c = [F(1)]
    for n in range(1,N+1):
        c.append(c[-1]*(z+1-n)/n)
    return c, 1-sum(map(abs,c[1:]))

for b in [F(586,1000),F(8761,10000),F(716,1000),F(662,1000)]:
    c, tc = coeff(b)
    d, td = coeff(a)
    E = 2/b-sum(c[n]/(n-b/2) for n in range(2,N+1,2))
    O = sum(c[n]/(n-b/2) for n in range(1,N+1,2))
    J = sum((c[n]-d[n])/(n-b/2) for n in range(1,N+1))
    h = [int((1/(F(j,3)+b/2)-1/(F(j,3)+a-b/2))*Q)
         for j in range(3*N+2*M)]
    J += sum(d[n]*sum(h[3*n:3*n+2*M:2])/Q for n in range(N+1))
    err = 2*(tc+td)/(N+1-b/2)+2*(F(M,Q)+1/(M*a))
    if b in (F(586,1000), F(8761,10000)):
        val = O-J if b < a else E+J
        assert val+err < -F(1,2500)
    else:
        val = E+J-2*F(844,1000)/b - (F(3,5)*O if b<a else 0)
        assert val+err < (-F(9,1000) if b<a else -F(4,1000))
    print(f"At {float(b):.4f} the certified upper bound is {float(val+err):.10f}, rounded.")
