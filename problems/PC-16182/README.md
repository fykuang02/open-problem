# PC-16182 · Exact refill branching through four Moore–Read quasiholes

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-016182/) · Partial result. I obtain a finite-sphere branching probability and a separate thermodynamic bound on equilibrium number relaxation. Neither determines the thermodynamic relaxation rate from vacuum.

## Loss, refill and an exact cycle

Write $Q=N_\star$ even, with $M=Q-1$ lowest-Landau-level orbitals on the sphere at flux $Q-2$. Let $P_n$ project onto the $n$-particle three-body zero modes. Full annihilation maps this space into the preceding one, since the three-particle coincidence condition survives removing an argument. Thus the jumps in the zero-mode space are $\sqrt\kappa\,A_i$ and $\sqrt\Gamma\,A_i^\dagger$, where $A_i=\sum_n P_{n-1}a_iP_n$. Uniformly integrating local jumps gives the orbital sum by orthonormality. This adopts the projected refill model of [Kurilovich et al., especially §5.3](https://arxiv.org/abs/2111.01157).

If $B_n=\sum_i P_n a_i P_{n+1} a_i^\dagger P_n$, the no-jump evolution on the $n$ block acts on amplitudes by $\exp[-t(\kappa n+\Gamma B_n)/2]$. For an output subspace with projector $R\le P_{n+1}$ replace $P_{n+1}$ by $R$ in $B_n$ to get $B_{n,R}$. The probability of the next jump being refill into that subspace is

$$
\int_0^\infty
\Gamma\,\operatorname{Tr}\left[
B_{n,R} e^{-t(\kappa n+\Gamma B_n)/2}\rho_n
e^{-t(\kappa n+\Gamma B_n)/2}
\right]dt .
$$

This depends on matrix elements and coherences. Counting fusion multiplicities and assuming equiprobable refill is not justified.

Take $Q=6$. The unique six-photon state $G$ is a rotation singlet. Five photons have a bright spin-two multiplet and one dark singlet $d$. Indeed the magnetic multiplicities of the zero modes are $1,1,2,1,1$ at magnetic projections $-2,\ldots,2$, as checked by exact nullspaces below. The bright projector is $P_b=(5/6)\sum_i |a_iG\rangle\langle a_iG|$, since the singlet has one-body density $(6/5)I$. Both $d$ and $G$ here are normalized. The refill rate on this multiplet is $6\Gamma/5$, and it is zero on $d$.

At four photons there are four quasiholes. For each magnetic projection in the spin-two sector the two possible five-photon outputs have refill effects

$$
B_{4,d}=|u\rangle\langle u|,\qquad
B_{4,b}=\beta |v\rangle\langle v|,\qquad
\beta=\frac{1250}{343},\qquad
\chi=|\langle u|v\rangle|^2=\frac{44}{125}.
$$

These are **multiplicity-space** vectors, not bare Ising fusion basis labels. The measurable channels used here are distinguished by whether a second refill can restore the dense state. In particular the two effects fail to commute. They probe the four-hole manifold including its orbital degrees of freedom. This is not an identification of spin with topological charge.

To verify the reduction, single losses from $d$ give one spin-two copy of norm one per magnetic projection by rotation symmetry. The bright effect is $(5/6)\sum_{i,j}|a_i a_jG\rangle\langle a_i a_jG|$. The symmetric square of orbital spin two has spins $0,2,4$ each once, so its spin-two restriction has rank at most one per projection. For projection zero take $u=a_2d$ in orbital numbering $0,\ldots,4$. Acting on $u$ one need only include $i+j=4$ in the bright sum. Then

$$
\beta=\frac{\|B_{4,b}u\|^2}{\langle u|B_{4,b}|u\rangle},
\qquad
\chi=\frac{\langle u|B_{4,b}|u\rangle}{\beta}.
$$

The [rational calculation](check.py) constructs the nullspaces without approximating the contact interaction. Use unnormalized monomials $\prod_i(a_i^\dagger/\sqrt{\binom4i})^{m_i}|0\rangle$, of squared norm $\prod_i m_i!/\binom4i^{m_i}$. The contact constraints are the polynomial coefficients of $(\sum_i z^i\partial_i)^3$ acting on these monomials, because a local LLL annihilator has coefficients proportional to $\sqrt{\binom4i}z^i$. Inside the five-photon zero-magnetic-projection kernel, orthogonality to $a_2G$ selects $d$.

For $\kappa/\Gamma\to0$ at **fixed** $Q=6$, a loss from $d$ followed by refill lands in the bright multiplet with probability

$$
p=\frac{\beta\chi}{1+\beta}=\frac{440}{1593}.
$$

Indeed set $K=uu^\dagger+\beta vv^\dagger$ on their two-dimensional span, positive definite there, and choose $\langle u|v\rangle=\sqrt\chi$. In units of the inverse refill rate the integrated unnormalized state $Y$ solves $KY+YK=2uu^\dagger$. Its trace equation gives $Y_{uu}+\beta Y_{vv}=1$. The $uv$ equation gives $(1+\beta)Y_{uv}=\sqrt\chi$. The $vv$ equation then gives $\beta Y_{vv}=p$. The chance of another loss before refill is $O(\kappa/\Gamma)$ on this fixed span. Once bright, the next refill returns to $G$ with probability tending to one. Thus the successful escape flux per unit time spent in $d$ is $5\kappa p+o(\kappa)$ for these cycles.

Conversely, a loss from $G$ produces the uniform bright mixture. The probability of another loss before refill is $5\kappa/(5\kappa+6\Gamma/5)$. The resulting four-photon state is $B_{4,b}/25$, with probability $\beta/5$ in the spin-two copy $v$. From $v$ the refill probability into $d$ is $p/\beta$, by interchanging initial and final vectors in the squared propagator matrix element. Other spins cannot feed $d$. Therefore the specified two-loss, one-refill route out of $G$ creates $d$ with flux $5p\kappa^2/\Gamma+o(\kappa^2/\Gamma)$ per unit time spent in $G$. These finite-sphere fluxes are consistent with the stationary weight ratio below.

## Thermodynamic counting and a dynamical bound

Put $z=\Gamma/\kappa$. The state proportional to $z^{\hat N}$ on the zero modes is stationary by pairwise jump balance. It is faithful and unique at finite size: iterated annihilations separate all vectors from vacuum, and projected creations from vacuum span each zero-mode sector by adjunction. A commuting operator is scalar because the common annihilation kernel is just vacuum. Detailed balance makes the generator self-adjoint in the stationary weighted inner product on number-preserving observables, as can also be checked by moving each jump through $z^{\hat N}$ and exchanging the two directions.

For the sphere use [Read's zero-mode counts and open orbital chain](https://arxiv.org/pdf/cond-mat/0601678#page=6) and [the unpaired-particle construction](https://arxiv.org/abs/cond-mat/9609079). With $d'=Q-n$ the dimension is

$$
D_n=\sum_{F\equiv n\pmod2}\binom{d'}F
\binom{(n-F)/2+2d'}{2d'},\qquad 0\le F\le\min(n,d').
$$

Equivalently count occupations $0,1,2$ with adjacent sums at most two. This is a counting rule, not a diagonal approximation to the jumps. The grand partition function on $M$ orbitals is the open transfer product with entries $z^{(i+j)/2}\mathbf1_{i+j\le2}$ and boundary weights $z^{i/2}$. For $x=z^{-1/2}$ the transfer matrix divided by $z$ is

$$
\begin{pmatrix}
x^2&x&1\\x&1&0\\1&0&0
\end{pmatrix}.
$$

Its largest eigenvalue is $1+x/\sqrt2+O(x^2)$ by splitting the two eigenvalues at one at $x=0$. The two first-order slopes are distinct so the branches are analytic there from the right. At fixed positive $x$ the matrix is primitive, permitting two fugacity derivatives of the limiting pressure by the spectral gap. Applying $z\partial_z$ once and twice to the pressure, with volume first, gives

$$
1-\frac{\langle\hat N\rangle}{Q}\to\frac{x}{2\sqrt2}+O(x^2),
\qquad
\frac{\operatorname{Var}(\hat N)}{Q}\to \frac{x}{4\sqrt2}+O(x^2).
$$

The stationary number autocorrelation, centered and normalized to one, is a positive mixture of exponentials by reversibility. Its initial negative slope is $\kappa\langle\hat N\rangle/\operatorname{Var}(\hat N)$: the number Dirichlet form is half the total stationary jump rate, since all jumps change number by one and the two stationary fluxes agree. Jensen's inequality bounds the correlation below by the exponential with that initial slope. In particular its first $1/e$ time has thermodynamic lower limit at least

$$
\frac{1+O(\sqrt{\kappa/\Gamma})}{4\sqrt{2\kappa\Gamma}} .
$$

This controls equilibrium linear response. It cannot substitute for the vacuum preparation time: neither the initial spectral weights for the empty sphere nor a uniform many-hole reduction follows from the six-photon branching calculation. The requested leading thermodynamic exponent remains open.

Run `python -I -B -X utf8 check.py` with SymPy to reproduce the [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
