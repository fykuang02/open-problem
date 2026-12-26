# PC-2029 · A fluctuation constraint and a reciprocal-lattice test for one-band loop currents

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002029/)

Consider the single-orbital square Hubbard model with real axial hopping $t$, both diagonal hoppings $t'$, and finite on-site $U$ on periodic $L\times L$ lattices. The result applies at any hole density, including that in the question. It concerns orbital order measured by the physical hopping currents. It leaves open whether the two allowed current amplitudes actually order and whether other microscopic sources of magnetic order exist.

**Result.** In any ground state, ground-state mixture or Gibbs state at fixed positive inverse temperature, the mean square of a spatially averaged **transport** current is $O(L^{-2})$. This controls possible order even in a real, symmetry-restored state whose first moments vanish automatically. It restricts the four uniform hopping-current components to a two-dimensional subspace in mean square. With no diagonal hopping the whole uniform orbital-current matrix vanishes in the thermodynamic limit. With diagonal hopping a straight-bond embedding gives a specific relation between axial and diagonal reciprocal-lattice intensities.

## Operators and geometry

Let $V=L^2$, $d=x,y,+,-$ stand for displacements $(1,0),(0,1),(1,1),(1,-1)$. Let
$$
j_d=\frac{i t_d}{V}\sum_{r,\sigma}
(c^\dagger_{r+d,\sigma}c_{r,\sigma}-c^\dagger_{r,\sigma}c_{r+d,\sigma}).
$$
The overall sign is immaterial. The four observables commute because in momentum space they are linear combinations of mode occupations. The two transport components are
$$
I_x=j_x+j_++j_-,\qquad I_y=j_y+j_+-j_- .
$$
For each, $\langle I_\alpha^2\rangle\le C/V$ as proved below. Hence in the root-mean-square norm
$$
(j_x,j_y,j_+,j_-)
=(-p-m,-p+m,p,m)+O(L^{-1}),
\qquad (p,m)=(j_+,j_-).
\tag{1}
$$
The two independent combinations can be drawn by closing each diagonal with the two axial steps back to its origin and repeating the path by translations. The cell-averaged vector of bond currents is identical for either ordering of the two return steps. The two smallest eigenvalues of the raw second-moment matrix are $O(1/V)$ by the min-max principle on the two transport directions. Each surviving diagonal current has norm at most $2|t'|$ by the two spin species and the single-bond norm. Thus a macroscopic axial moment induced in this way also has to shrink as $t'\to0$. Stability at finite $t'$ remains undecided.

## A bound on fluctuations by conditional twists

The standard [Bloch twist argument](https://arxiv.org/abs/1904.02700) controls the mean current. We use the following additional step for its second moment. Work in the full trace or fixed number sectors. Fix either component $I$, set $q=2\pi/L$, and choose the sign of the legal lattice twist $W_m$ of angle gradient $m q$ so that
$$
W_m^\dagger H W_m-H
\le -V m q\, I+\tfrac A2 V(m q)^2\,1,\qquad m\in\mathbb Z .
\tag{2}
$$
Indeed conjugating by a site phase linear in the selected coordinate changes each hopping phase by its signed displacement times $m q$ even across the seam. The second derivative of the phased hopping is bounded by $AV$ for a fixed $A>0$, and density interactions do not change. For instance $A=2(|t|+2|t'|)+1$ works in fixed energy units. All operations preserve the sector. Also
$$
\|[I,[I,H]]\|\le D/V
\tag{3}
$$
for a fixed $D$. In the triple sum of local terms each inner pair must overlap and the outer current must meet that union. The bounded coordination leaves $O(V)$ triples and two factors $1/V$.

For a state $\rho$ under consideration, use a Gaussian measurement with operators
$$
K_y=(2\pi s^2)^{-1/4}\exp[-(y-I)^2/(4s^2)],\qquad s=Aq .
$$
On forgetting the outcome the channel is $\exp[-\operatorname{ad}_I^2/(8s^2)]$, by integration in the eigenbasis of $I$. This is a convex mixture of unitary conjugations by $e^{iuI}$ with Gaussian $u$. It increases the energy by at most $D/(8Vs^2)$ by integrating the channel generator using (3) and norm contraction. It cannot decrease entropy.

Now keep only $m=\operatorname{round}(y/(Aq))$ and twist the conditional state by $W_m$, obtaining $\rho'$ after mixing. In computing the linear and quadratic terms of (2) the joint classical law is exactly $X$ drawn from the spectral distribution of $I$ and $y=X+\epsilon$ with independent Gaussian variance $s^2$. Completing the square gives
$$
\begin{aligned}
\operatorname{Tr}H(\rho'-\rho)
&\le \frac D{8Vs^2}-\frac{V}{2A}\,\mathbb E X^2
+\frac{AV}{2}\mathbb E(mq-X/A)^2\\
&\le C_0-\frac V{2A}\langle I^2\rangle .
\end{aligned}
$$
The last error uses $|m q-y/A|\le q/2$ and $V q^2=4\pi^2$. Ground-state minimality proves the claim immediately.

For the Gibbs state the entropy loss is at most the Shannon entropy $H(m)$. Indeed entropy before the twists is at most the average conditional entropy plus $H(m)$ and after the twists at least that average. Rounding and the same scalar law imply $\mathbb E m^2\le C_1+C_2 V\langle I^2\rangle$. The entropy is finite, and for any $u>0$ comparison with weights proportional to $e^{-u m^2}$ gives
$$
H(m)\le u(C_1+C_2 V\langle I^2\rangle)+\log\sum_{m\in\mathbb Z} e^{-u m^2}.
$$
By Gibbs free-energy minimality the energy difference is at least $-H(m)/\beta$. Choose $u$ with $u C_2/\beta<1/(4A)$ and absorb that term. This proves the claimed second-moment bound, uniformly also for $\beta$ bounded below by any fixed positive number.

## A test with an explicit orbital embedding

Assume each current runs on the straight segment joining point sites with a common zero-width profile, and ignore spin magnetism. Normalize the Fourier transform per cell. For $G=2\pi(h,k)$ with integers $h,k$,
$$
J(G)=\sum_d d\,j_d\int_0^1 e^{-isG\cdot d}\,ds
=\sum_{G\cdot d=0}d\,j_d .
$$
All nonzero generic reflections with $hk\ne0$ and $|h|\ne|k|$ are dark in this model. Write $P_{hk}=\langle |J(G)|^2\rangle$. The two axial reflections select $j_y,j_x$, while the two diagonal reflections select $\sqrt2\,m,\sqrt2\,p$ in magnitude. Equation (1) and boundedness therefore require
$$
P_{10}+P_{01}=P_{11}+P_{1,-1}+O(L^{-1}).
$$
For the transverse magnetic amplitude proportional to $iG\times J(G)/|G|^2$, the axial sum of squared amplitudes is twice the diagonal sum in the limit. Domain averaging preserves these linear intensity relations. Finite Wannier profiles, actual oxygen paths and out-of-plane structure can change the conversion to diffraction intensities. No such assumptions enter (1).

[Kung et al.](https://arxiv.org/abs/1408.6231) tested multi-orbital models. In [Arovas et al., Sec. 7.1.1, Eq. 34](https://arxiv.org/pdf/2103.12097#page=29) the odd hopping bilinear is written without its hopping coefficient. Our physical current includes that coefficient, so the vanishing at $t'=0$ cannot rule out an imaginary coherence between sites with no hopping. The constraint supplies necessary conditions in a one-band description and gives no proof that separate oxygen orbitals are needed.

[Code](check.py) checks the conditional free-energy construction on an interacting torus sector, then tests the reciprocal-lattice selection rule independently by segment quadrature. Run `python -B -I -X utf8 check.py` with a single BLAS thread and compare [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
