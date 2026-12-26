# PC-7148 · Boundary-gradient variational formula for the excess thermal resistance

**Partial result under a linear-response regularity hypothesis.** For the deterministic bulk in [PC-7148](https://openrsi.foundation/openrsi-physics/commons/p/PC-007148/) with two free Langevin ends, I separate a finite contact term from an exact Rayleigh supremum. A two-bond test gives a strictly positive resistance correction for every fixed nonzero quartic coefficient. The growth of the supremum is undetermined. Neither proposed conductivity exponent is excluded.

[Lepri, Livi and Politi](https://arxiv.org/abs/2602.15512) discuss bath effects. [Sharma et al.](https://arxiv.org/abs/2610.09936) use mode relaxation in equilibrium. For a related variational setting compare [Bernardin and Olla](https://arxiv.org/abs/1105.0493), who include stochastic velocity flips. Below the symmetric part acts on only the two boundary momenta. There is no kinetic or hydrodynamic closure.

## 1. Response and assumptions

Use $N\ge3$ unit masses with stretches $r_i=q_{i+1}-q_i$ and forces $F_i=V'(r_i)$, $V=Kr^2/2+\beta r^4/4$. In these variables the equilibrium law at zero tension is product Gibbs at $T$. Write $E$ for this expectation, $\partial=(\partial_{p_1},\partial_{p_N})$ and $\partial^*$ for its weighted adjoint. With bath friction $\gamma>0$ the equilibrium observable generator is $A+S$, where
$$
 A=\sum_{i=1}^{N-1}\big[(p_{i+1}-p_i)\partial_{r_i}
       + F_i(\partial_{p_i}-\partial_{p_{i+1}})\big],
 \qquad S=-\gamma T\partial^*\partial .
$$
$A$ is skew by Gibbs integration by parts. Write $h$ for the derivative at zero temperature difference of the stationary density relative to equilibrium, with left and right baths at $T\pm\Delta T/2$. Differentiating the bath diffusion terms gives
$$
 (A-S)h=f,\qquad f=\frac{\gamma}{2T^2}(p_1^2-p_N^2).
$$
Assume differentiation is valid for the moments below, that $h$ belongs to the common $L^2$ generator domains of the Hamiltonian flow and boundary Ornstein–Uhlenbeck semigroup, and that the response equation holds in $L^2$. These are hypotheses. In particular I do not infer response regularity merely from a unique invariant measure. Both domains are preserved by momentum reversal, and polynomials are admissible by the energy bound along the Hamiltonian flow and finite Gibbs moments.

Write $j=\kappa_N/N$ for the derivative of the stationary current. Total energy and the two boundary kinetic-energy balances give
$$
 E[p_1^2 h]=-E[p_N^2 h]=1/2-j/\gamma,\qquad
 E[p_1 F_1 h]=E[p_N F_{N-1}h]=-j .
$$
Here $Eh=0$. Put $M=E F_1^2=T E V''$, $C=M/T$, and in the two-component Gibbs $L^2$ space use
$$
 a=(p_1,-p_N)/T^2,\quad c=(F_1,F_{N-1})/(TM),\quad d=a/\gamma+c,\quad g=\partial h .
$$
Let $\Pi$ project onto the orthogonal complement of $\operatorname{span}\{a,c\}$. By momentum integration by parts,
$$
 g=a/2-jd+z,\qquad z=\Pi g .
$$
Testing the equation by $h$ gives $\gamma T\|g\|^2=(\gamma/2-j)/T^2$. Use $\|a\|^2=2/T^3$, $\|c\|^2=2/(T^2M)$ and their orthogonality to obtain
$$
 j=(2/\gamma+2\gamma/C)j^2+\gamma T^3\|z\|^2.                       \tag{1}
$$
In particular the response is nonnegative. The following resistance formula is for $j>0$.

## 2. An exact variational characterization

Take a test $u$ even under simultaneous momentum reversal in the same common domains, with $w=(-A-S)u$ having mean zero over the boundary momenta for almost every fixed interior and stretches. Set
$$
 G_u=\partial(\partial^*\partial)^{-1}w ,
$$
where the inverse acts on the two boundary variables alone on the space orthogonal to their constants. The Gaussian Poincaré inequality gives a bounded map to vector $L^2$, and $E[hw]=\langle g,G_u\rangle$. Then
$$
 \boxed{\displaystyle \frac N{\kappa_N}=
 \frac2\gamma+\frac{2\gamma}{C}
 +\gamma T^3\sup_{u:\,\|\Pi G_u\|>0}
       \frac{\langle d,G_u\rangle^2}{\|\Pi G_u\|^2}.}                 \tag{2}
$$
The supremum over no tests is read as zero.

Indeed $b=(p_1^2-p_N^2)/(4T^2)$ has $\partial b=a/2$ and $-Sb=f$. As $Ab$ is odd,
$$
 \langle g,G_u\rangle=E[fu]=E[bw]=\langle a/2,G_u\rangle .
$$
Thus $\langle z,\Pi G_u\rangle=j\langle d,G_u\rangle$. Cauchy–Schwarz and (1) give one direction. For equality let $\bar h$ denote $h$ with all momenta reversed. Then $(-A-S)\bar h=f$ while $(-A-S)h=-f-2Sh$. The even test $u=(h+\bar h)/2$ therefore has $w=-Sh$, which is conditionally centered, with $G_u=\gamma T g$. Its projection is parallel to $z$. If $z=0$ all numerators vanish. This proves (2) without a completeness assumption on polynomial tests.

In particular the two proposed exponents $1/2$ and $2/5$ correspond to growth exponents $1/2$ and $3/5$ of the displayed supremum at fixed parameters. Finite subspaces give rigorous resistance lower bounds under the same response hypotheses.

## 3. A strictly anharmonic correction

At the left end choose $u_L=(p_1^2-T)\psi(r_1)$ with polynomial $\psi$. A right-end test is its negative under spatial reflection (reverse the stretches in order and reverse and negate momenta). Both are admissible. With $p=p_1$, $F=V'(r_1)$ the vector for $u_L$ has only its first component nonzero:
$$
 G_L=T[-2F\psi+(p^2+T-pp_2)\psi'+2\gamma p\psi].
$$
Apply $\partial_p^*=p/T-\partial_p$ to check the formula. In particular the term proportional to $p_2$ is required even though the bath does not act there. By integration by parts in stretch,
$$
 \langle d,G_{u_L}\rangle=2E[(1-V''/C)\psi].
$$
The reflected negative test gives the same numerator before squaring. Their vectors are orthogonal since they occupy different components. Take the sum and bound the projected squared norm above by the full one. For $\psi=V''-C$ this gives
$$
 \frac N{\kappa_N}\ge
 \frac2\gamma+\frac{2\gamma}{C}
 +\frac{8\gamma T^3 \operatorname{Var}(V'')^2}{C^2 E G_L^2},\qquad
 E G_L^2=T^2 E\left[4(F\psi-T\psi')^2+3T^2(\psi')^2+4\gamma^2 T\psi^2\right].
$$
The last term is strictly positive for $\beta>0$. This local excess remains bounded in $N$. A growing correction requires other tests or an estimate of the full optimization. The formulas use free ends, with no assertion for a fixed-stretch constraint or other reservoirs.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) checks the boundary Poisson identity, thermal integrations and a sequence of finite polynomial resistance bounds. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
