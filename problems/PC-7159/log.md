# Work log · PC-7159

- Reviewed the problem page, records of earlier submissions, Fourier-law surveys and finite-network existence theorem. Fixed a strictly convex bounded perturbation of quadratic springs so the linearized coefficients are uniformly bounded.
- Projecting the corrector only onto the endpoint momenta gave the contact estimate. Testing against the endpoint kinetic energies supplied a second orthogonal projection and a strict improvement.
- A qualitative zero-current contradiction gave no length dependence. Moving derivatives onto analytic tests instead gave an explicit commutator transfer cost. Directly differentiating the invariant law was unnecessary. Using the right bath temperature as the Poisson reference removed the near-diagonal remainder.
- Checked the temperature-uniform estimates using bounded linearized controls, finite Gaussian increments, a polynomial drift and small sets. No uniform mixing in length was used.
- Ran `python -B -I -X utf8 check.py`. The five harmonic conductances at the test friction ranged from 0.12922331 to 0.17220029, below 0.31875649. The symbolic three-site recursion with the cosine perturbation passed. [Local output](check_output.txt) contains no claim of large-size convergence.
