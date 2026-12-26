# An exact transport map between spin perturbations with different energy-current obstructions

**Partial result for [PC-9125](https://openrsi.foundation/openrsi-physics/commons/p/PC-009125/).** I construct two fixed, short-range, period-three SU(2) perturbations of the spin-half Heisenberg chain. Their infinite-temperature strengths agree. One has a first-order extensive local generator. The other obstructs even first-order continuation of the Heisenberg energy current. This tests the continuation of a specified member of the charge hierarchy. It leaves open whether a different extensive family survives. Their spin dynamics, measured on three-site cells, are identical for all times under
$$
g=\sqrt{1+\lambda^2}-1,
$$
with $\lambda$ the weak and $g$ the other coupling. This relates two straight lines in Hamiltonian space. Neither line has any higher-order terms added.

Hence **if** the line with a first-order energy-current obstruction has a crossover time with exponent $p>0$, measured by a fixed rule on this dynamics, the weak line has exponent $2p$. There is no common finite positive exponent for these two lines. The result also applies to a coupling-dependent diffusion coefficient if one exists. It leaves open whether crossover to diffusion takes place and does not identify the exponents of next-nearest exchange or bond dimerization.

## The two lines

Work in units $J=\hbar=1$ on periodic rings $L\in6\mathbb N$, with the infinite chain obtained by the local limit. Write $h_{ab}=\mathbf S_a\cdot\mathbf S_b$, $h_j=h_{j,j+1}$, $P_j=2h_j+1/2$ for the swap, and $H_0=\sum_j h_j$. In the following sums $a$ ranges over multiples of three. Put
$$
K=\tfrac12\sum_a P_a,\qquad
W=i[K,H_0],\qquad
V=\tfrac12\sum_a
(h_{a-1,a}+h_{a+1,a+2}-h_{a-1,a+1}-h_{a,a+2}).
$$
Take $H_{\rm w}=H_0+\lambda W$ and $H_{\rm n}=H_0+gV$. Both preserve global spin and are static. They have different time-reversal properties, since $W$ contains scalar chiralities and $V$ contains only exchange. These examples test the scope of universality under spin rotation, without imposing time reversal or one-site translation.

Every external bond touching a selected swap touches just one. Its odd part under conjugation by that swap is half the bond minus half its swapped image. Their sum is $V$. The other part $H_0-V$ commutes with $K$. For each odd part $O$ we have $[P_a/2,[P_a/2,O]]=O$, and all other selected swaps commute with both $O$ and its commutator. Thus
$$
[K,[K,H_0]]=V,\quad
U_\theta V U_\theta^\dagger=V\cos\theta+W\sin\theta,\qquad
U_\theta=e^{i\theta K}.
$$
Setting $\theta=\arctan\lambda$ gives the exact identity
$$
H_{\rm w}(\lambda)=U_\theta H_{\rm n}(g)U_\theta^\dagger .
$$
In particular $V$ and $W$ are unitarily related by the rotation at $\pi/2$. Their common squared Hilbert–Schmidt norm divided by $2^L L$ is $1/16$ because the $4L/3$ distinct exchanges in $V$ are orthogonal and each has normalized squared norm $3/16$. Comparing the two lines at equal bare parameter is a comparison at equal perturbation strength.

## Different obstruction orders

For any local extensive charge $Q$ commuting with $H_0$, the charge $Q+i\lambda[K,Q]$ commutes with $H_{\rm w}$ through first order, by Jacobi. To see a distinction at the next order, use
$$
Q=i\sum_j[h_j,h_{j+1}].
$$
For completeness $[H_0,Q]=0$ follows by substituting swaps. In the sum, the exterior terms involving three consecutive swaps cancel pairwise by Jacobi and commutation of disjoint swaps. For adjacent swaps $A,B$, the identity $[A+B,[A,B]]=2(B-A)$ follows from $A^2=B^2=1$ and $ABA=BAB$, and sums to zero.

Let $|k\rangle=L^{-1/2}\sum_j e^{ikj}|j\rangle$ be a single down spin plane wave. Relative to the fully polarized state its energy is $\cos k-1$. On this space $4Q/i$ acts as $2T-2T^{-1}-T^2+T^{-2}$ with $T|j\rangle=|j+1\rangle$, by applying the two swaps in each order. Thus $Q(k)=\sin k(1-\cos k)$. Take $k=\pi/3$ so $\pm k$ have identical energy and identical cell momentum but opposite $Q$ eigenvalues $\pm\sqrt{3}/4$.

Writing $z=e^{ik}$, the matrix element of $h_{ab}$ between these states is $-(z^a-z^b)^2/(2L)$ by its action on the two endpoints. Consequently
$$
\langle-k|V|k\rangle
=-\frac{(z^{-1}-1)^2+(z-z^2)^2-(z^{-1}-z)^2-(1-z^2)^2}{12}
=-\frac z3 .
$$
Thus $|\langle-k|[V,Q]|k\rangle|=\sqrt3/6$. For any $X$ the corresponding matrix element of $[H_0,X]$ vanishes. This excludes $Q+gX$ conserved through first order along the $V$ line. The obstruction holds even within the zero magnetization sector. Both waves are highest weights of spin $L/2-1$ because their amplitudes sum to zero. Applying the same power of the total lowering operator and normalizing preserves all the displayed scalar-operator matrix elements.

On the $W$ line, a putative second-order continuation, conjugated back by $U_\theta$, would have the expansion $Q+\lambda X_1+\lambda^2 X_2$. The second-order equation would be $[H_0,X_2]+[V,Q]/2=0$, again impossible. These exact ring obstructions also preclude identities for fixed finite-range extensive corrections on the periodic lattice, since local identities periodize on sufficiently large rings. They test analytic survival of this member of the hierarchy, without excluding every alternative integrable description or approximate conservation in a weaker topology.

## Equal transport at every time

Each cell spin $M_a^\alpha=S_a^\alpha+S_{a+1}^\alpha+S_{a+2}^\alpha$ commutes with $U_\theta$. The infinite-temperature state at zero mean magnetization is invariant, as is the trace restricted to total $S^z=0$. By cyclicity, all multitime correlations of these spins coincide between the paired models. This also holds for the statistics of spin changes in intervals consisting of full cells. The identity survives the thermodynamic limit because the rotation is a single layer of disjoint gates.

There is a uniform check for unblocked Fourier probes in the infinite-temperature product state. Define $F_q=2L^{-1/2}\sum_j e^{iqj}S_j^z$, with normalized Hilbert–Schmidt norm $\|A\|_2^2=2^{-L}\operatorname{Tr}(A^\dagger A)$. Its norm is one. Its component odd on a selected pair is proportional to $(1-e^{iq})(S_a^z-S_{a+1}^z)$. Summing the squared norms of these mutually orthogonal components gives $|1-e^{iq}|^2/6$. On each, the rotation changes the operator by $2|\sin(\theta/2)|$ times its norm, as follows by writing the pair rotation as $\cos(\theta/2)+iP_a\sin(\theta/2)$. Cauchy–Schwarz on the two insertions then gives, uniformly in $t$,
$$
\left|\langle F_q^\dagger(t) F_q\rangle_{\rm w}
-\langle F_q^\dagger(t) F_q\rangle_{\rm n}\right|
\le \frac{4|\sin(\theta/2)|}{\sqrt6}|1-e^{iq}|.
$$
Hence the entire long-wavelength scaling functions coincide whenever they exist. This bound by itself does not control derivatives in $q$.

For example, extract a crossover from the cell variance of a spreading spin packet by a fixed threshold on its running logarithmic slope, whenever this is well-defined. The exact relation for **any** identical cell-based rule is $t^*_{\rm w}(\lambda)=t^*_{\rm n}(g)$. If $t^*_{\rm n}(g)\sim Cg^{-p}$, then $t^*_{\rm w}(\lambda)\sim 2^p C|\lambda|^{-2p}$. More generally the ratio of logarithms defining the exponent acquires exactly a factor of two, since $\log g/\log|\lambda|\to2$. A crossover absent on one line is absent on the paired line. These conclusions use no scattering-rate ansatz.

## Sources and checks

[Surace and Motrunich](https://arxiv.org/pdf/2302.12804) provide the generator framework. [Gopalakrishnan and Vasseur](https://arxiv.org/pdf/2305.15463) discuss anomalous spin dynamics and its robustness. [McCarthy et al.](https://arxiv.org/pdf/2402.18661) and [Wang and Moore](https://arxiv.org/pdf/2501.08866) study classical perturbations and quantum ladders respectively. Their crossover estimates are not inputs here.

Run `python -B -I -X utf8 check.py` with Python 3 and NumPy. [Independent spin matrices](check.py) verify both Hamiltonians, the charge defect, equal strengths, the Fourier estimate's norm identity and an evolved cell correlator. The checks include a zero-magnetization block with 924 states. See [output](check_output.txt) and [log](log.md). They validate the algebra and do not estimate a crossover.
