# PC-1294 · A static test for the composite mass bound and a spectral test for applying it to a pole

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001294/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

A boost of the impurity alone puts the bare mass $M$ in the elementary bound of [the original question, Eqs. (9)–(11)](https://arxiv.org/pdf/1404.3220). Boosting $n$ **labeled** bath atoms as well is problematic. Those labels are neither conserved cluster memberships nor compatible with exchange symmetry. Here I derive a stronger, permutation-invariant test using equal-time impurity-centered correlations. A second condition addresses the distinction between a pole and the bottom of a momentum sector.

The result is conditional. It gives an explicit lower bound, a sufficient criterion for $M_b^*\ge M+nm$, and a necessary low-energy spectral tail for a violation when the static criterion holds. I have no proof that the two tests succeed throughout the physical phase diagram.

## 1. Two quantities to measure independently

Set $\hbar=1$. Fix the direction $e$ of the momentum, and a normalized rest ground state $\Omega$ in the channel of interest. In a multiplet, choose the polarization for that direction. Write $R$ for the impurity position and $x_j=r_j-R$ for relative positions. For a real smooth local scalar function $\phi$ define

$$
g_j=\nabla\phi(x_j),\quad V=\sum_jg_j,\quad
d=\langle e\cdot V\rangle,\quad A=\Big\langle\sum_j|g_j|^2\Big\rangle,
\quad W=\langle|V|^2\rangle-d^2\ge0.
$$

All averages are at rest. Assume finite local count second moments. Use the following dimensionless supremum, omitting zero denominators,

$$
\mathcal N_e=\sup_\phi
\frac{d^2}{A+(m/M)W}.
\tag{1}
$$

Only the density and ordered pair density of the bath in the impurity frame are needed. The latter enters through $\langle|V|^2\rangle=A+\int\rho_2(x,y)\nabla\phi(x)\cdot\nabla\phi(y)\,dx\,dy$. In particular $W$ includes any mean gradient transverse to $e$.

For the second test measure $H-E_0$ on the state $U_p\Omega=e^{ip e\cdot R}\Omega$ and denote its probability law by $\nu_p$. Use a thermodynamic limit at fixed $p$ before the small-$p$ limit. Assume the rest energy is a global minimum. Suppose the resolved real branch has

$$
E(p)-E_0=\frac{\kappa}{2}p^2+o(p^2),\qquad
\kappa=1/M_b^*>0 .
$$

Define its **lower spectral weight** by

$$
w=\lim_{\epsilon\downarrow0}\limsup_{p\downarrow0}
\nu_p\big([0,(\kappa-\epsilon)p^2/2]\big).
\tag{2}
$$

Finite-volume versions can use nested upper limits over compatible momenta with the volume sent to infinity first. The test concerns the spectrum of the boosted **interacting** state. It is independent of the residue for adding a bare impurity to a free Fermi sea.

My bound is

$$
\boxed{\displaystyle
\kappa(1-w)\le\frac1{M+m\mathcal N_e}.}
\tag{3}
$$

In particular $w=0$ and $\mathcal N_e\ge n$ suffice. If $\mathcal N_e>n$, any violation requires $w>1-(M+nm)/(M+m\mathcal N_e)$. A peak concentrated at the dispersion with width $o(p^2)$ carrying probability $1-o(1)$ in this response implies $w=0$. A narrow pole with unspecified weight does not by itself imply it. In a split multiplet unresolved overlap with a slower branch must be counted in (2).

## 2. Proof and domain of the boost argument

Use periodic finite volumes first and the phase

$$
U_{p,\alpha}=\exp\left(ip\left[e\cdot R+
\alpha\sum_j\phi(x_j)\right]\right).
$$

It respects bath statistics and changes total momentum by exactly $pe$. With $p$ compatible with the box, relative terms are periodic and the winding is carried only by the impurity. Its momentum gradients divided by $p$ are $e-\alpha V$ and $\alpha g_j$. For a local finite-range interaction, the kinetic product rule gives

$$
\frac{2}{p^2}\langle U_{p,\alpha}\Omega,(H-E_0)U_{p,\alpha}\Omega\rangle
=\frac{1-2\alpha d+\alpha^2(d^2+W)}M+\frac{\alpha^2 A}m .
\tag{4}
$$

The relative phase has zero linear term by stationarity under variation of its real coefficient about zero. The impurity current vanishes for a parity eigenstate, or one can average the two opposite boosts, using the corresponding averaged law in (2). This argument does not need a positive ground-state wavefunction. For the opposite-boost version the curvature must be the same in both directions.

For the contact model use the local quadratic-form identity, or take a zero-range limit of local regularizations. More explicitly the latter proof needs convergence of the rest correlations in (4), of the second moment of the local phase, and of the boosted spectral measures in (2) at continuity thresholds. The lower bound on the spectral mean used below can equivalently be passed with bounded continuous minorants of the high-energy event, leaving an arbitrarily small margin in $\epsilon$. No convergence of a divergent bare kinetic expectation is needed. I take this limiting prescription as a hypothesis when applying the result to the resonance model. Multiplication by a nonconstant phase is not assumed to preserve the point-interaction **operator** domain.

For each fixed trial function and $\alpha$,

$$
\|(U_{p,\alpha}-U_p)\Omega\|
\le |p\alpha|\left\langle\left(\sum_j\phi(x_j)\right)^2\right\rangle^{1/2}=O(|p|).
$$

Therefore the two probabilities of any spectral event differ by at most $O(|p|)$, including for moving thresholds. Since $H-E_0\ge0$, the left side of (4) has lower limit at least $(\kappa-\epsilon)$ times the lower limiting probability above the threshold in (2). Taking $\epsilon\downarrow0$ gives $\kappa(1-w)$. Optimizing the right side over $\alpha$ gives

$$
\frac1M-\frac{d^2/M^2}{(d^2+W)/M+A/m}
=\frac1{M+m d^2/(A+(m/M)W)}.
$$

Now take the supremum in (1), **after** the small-momentum limit. This proves (3). A bound on the infimum at fixed total momentum alone would miss the role of $w$ since particle-hole states can carry momentum at very small energy.

## 3. Consequences for localized atoms

* If the impurity-frame one-body density is nonconstant along $e$ in the distributional sense, some smooth compactly supported $\phi$ has $d\ne0$. Thus $w=0$ gives a strict improvement over $M$, even without identifying cluster constituents.
* For a geometric test choose $\phi=(e\cdot x)h(|x|/R_0)$ with $h=1$ through radius one, linear down to zero at two, then zero. Smooth approximations suffice for absolutely continuous densities. The gradient is $e$ in the core and has norm at most two in the shell, as the radial eigenvalue of the derivative of $xh$ there is $2-2|x|/R_0$ and both tangential ones are $h$.

Let $C,B$ be counts in the core and shell respectively, $Z=|C-n|+2B$, $u=\langle Z\rangle<n$ and $v=\langle Z^2\rangle$. Then $|V-ne|\le Z$, so $d\ge n-u$, $W\le v$ by minimization over constant vectors along $e$, and $A\le\langle C+4B\rangle\le n+2u$. Consequently

$$
\mathcal N_e\ge\frac{(n-u)^2}{n+2u+(m/M)v}.
\tag{5}
$$

This gives the vacuum bound in the limit of vanishing count errors and $w\to0$. More quantitatively, along any dilute sequence where $u+v+w=o((k_F a)^2)$ at fixed mass ratio, a **negative** order-$(k_Fa)^2$ correction to $M_b^*/M_b$ is excluded. This implication does not assume that the count or spectral estimates hold in the actual system. At fixed density (5) alone falls short of the conjecture when there are count errors.

## 4. A computable test with both outcomes

On a finite set $\phi_i$ let $d_i$ be their drifts and let $G$ be the matrix of the denominator in (1) by polarization. The optimal count in this span is $d^\top G^+d$, by Cauchy-Schwarz with the positive semidefinite Gram matrix. Its null vectors have zero drift. Enlarging the span cannot weaken the test. This prescription keeps the exchange and fluctuation contribution in $W$.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. It tests the formulas on **synthetic static correlations** with $n$ independent core draws of radial density $2e^{-2r}$, a Poisson number of extra draws with the same radial law of mean $h$, all isotropic, and independent uniform Poisson background of density $\rho$. These data are a check of the criterion and do not represent a fermionic ground state. For $\phi=z\exp(-r^2/(2b^2))$ the gradient is a radial matrix acting on the unit $z$ vector. Its eigenvalues are $t=e^{-r^2/(2b^2)}$ twice and $u=(1-r^2/b^2)t$ once. This gives the angular drift $(2t+u)/3$ and Gram elements $(2t_i t_j+u_i u_j)/3$.

If $d_0,A_0$ are the single-core drift and Gram matrix, the total drift is $(n+h)d_0$, the gradient Gram is $A=(n+h)A_0+\rho A_{\rm uniform}$ and the fluctuation matrix is $A-nd_0d_0^\top$. The code checks the inverse-mass optimization separately. At $M=m$, $n=2$, $\rho=10^{-7}$ the six-function lower estimate changes from about $1.99944$ to $2.24963$ when $h$ changes from zero to one. At $m/M=2$ the latter estimate falls below two. Falling below threshold is inconclusive. The distinction illustrates why a bound-atom count alone cannot substitute for (1).

## 5. Literature and boundary

[Variational polaron and dimeron calculations](https://arxiv.org/pdf/1112.4364) compare branches and masses. [Trefzger and Castin](https://arxiv.org/abs/1307.6326) compute weak-coupling dispersions for a moving impurity. These are different from a universal inequality for a resolved composite branch. The present test connects the latter to equal-time correlations and a specific dynamical tail. It neither proves the tests always pass nor supplies a counterexample within the zero-range model.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
