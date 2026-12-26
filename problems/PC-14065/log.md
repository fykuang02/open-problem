# Work log · PC-14065

- Checked the signed two-reservoir problem, the project records and the earlier wall crossover calculation. The earlier central estimate did not fix arbitrary-cut transport or convergence of a profile in norm.
- Wrote the Fourier covariance for shifted cuts. A rare long displacement shows why even uniform convergence of characteristic functions can miss an additive contribution to the measured height. A single equilibrium Laplace upper bound controls that region at every bounded scaled time.
- For the finite tilt, applied the two-measurement argument against arbitrary unit vectors to avoid summing single-site error bounds. A first numerical trial caught an initial/final sign error in the implementation of the hyperbolic sine quotient, fixed by using the initial minus final charge.
- Ran `python -B -I -X utf8 check.py`. At eight sites and bias 0.05 the profile error was 0.00007919 against an upper bound 0.00115132. The synthetic height was 0.49843750 at displacement 160. [Outputs](check_output.txt) test the formulas, independently of the unresolved XXX scaling inputs.
