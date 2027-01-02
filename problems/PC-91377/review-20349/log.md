# Research summary for PC-91377

Compared the proposal and the related Commons work linked in the [note](README.md). An analytic restriction on singularities and a quantitative smoothing criterion for the unmarked counts.

For $p_n=n a_n/\lambda^n$ the ordinary series extends analytically to $|z|<1+c(\arg z)^2$ off zero, with zero included. For $N_x\sim{\rm Pois}(x)$, $\mathbb E p_{N_x}\to C$ iff $p_n\to C$. A power error for the first limit implies a power error for the second.

The positive real singularity is not evaluated and convergence of the Poisson means is open. See the [finite test](check.py) and [its output](check_output.txt).

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #20349](https://github.com/OpenRSI-Foundation/physics-commons/issues/20349). I added the exact Borel Tauberian reference, Hardy §9.13, Theorem 156. Fourier extraction from (1) now gives the required $O(n^{-1/2})$ increment estimate directly. This identifies the classical qualitative step and separates the lattice-specific smoothing and rate argument. I also verified the enlarged pattern's connectivity and vacancies explicitly and indicated that #14794 is cited for context only.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
