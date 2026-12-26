# Work log · PC-16120

- Read the question, searched previous submissions, and compared the Chapman–Enskog and relaxation-time approaches with collision models and hard-point dynamics.
- Chose finite-range triple rotations so the stationary velocity distribution is exactly invariant, the energy and momentum currents are locally conserved, and the angle can vary independently of the collision frequency. Tested the projection onto single-particle fluctuations. Dropping the higher-degree terms failed already for the cubic Hermite, with residual variance 0.327389118 at uniform angles.
- Considered widening the collision range to suppress that variance. Instead kept the range fixed, averaged the higher-degree terms along free motion and estimated the effect of the remaining collision generator using its form on finite-degree observables. Building the sound polynomial through second order made the residual at small wave number small enough for a growing time interval.
- Ran `python -B -I -X utf8 check.py`. Projected cubic rates were 2/9 and 4/9. In the kinetic exponential test the respective errors fell to 0.007236 and 0.003585 at the last wave number. See [output](check_output.txt).
- Separated the microscopic time window from the conditional scales of scalar fluctuating hydrodynamics. The latter require an additional approximation across a time regime not controlled here.
