from math import expm1, fsum, log, sqrt

target = 2*0.5772156649015328606 - 1
for j in (4, 8, 12, 16, 20):
    tau = 2.0**(-j)
    L = int(sqrt(60/tau))+1
    total = fsum(tau*(2*l+1)/expm1(tau*l*(l+1)) for l in range(1, L+1))
    residual = total - log(1/tau)
    print(j, f"finite part {residual:.10f}  error {residual-target:.3e}")
    assert abs(residual-target) < tau
