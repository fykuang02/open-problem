# A strictly negative dilute optical vertex moment at every repulsion and positive temperature

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-2490](https://openrsi.foundation/openrsi-physics/commons/p/PC-002490/) · Partial result

## Observable and result

Take hopping $t>0$, on-site repulsion $U>0$, fixed inverse temperature $\beta>0$ and activity $z=e^{\beta\mu}$. Use charge, lattice spacing and $\hbar$ equal to one. All energies in the Lehmann sums use H without the chemical term. Write $s=\beta/2$, $\epsilon_p=-2t(\cos p_x+\cos p_y)$, $v_p=2t\sin p_x$, $Z_1=\int_p e^{-\beta\epsilon_p}$. All zone integrals have normalized Haar measure. Density $n=2Z_1 z+O(z^2)$ follows by inserting the site occupation.

Let S be the spin-summed paramagnetic current spectral measure per site with transitions $i\to f$ weighted by the initial Gibbs probability, the squared current matrix element and $\delta_{\omega=E_f-E_i}$. The current is $J=\sum_{p,\sigma}v_p n_{p\sigma}$. Use the same normalization in the bubble. Consider
$$
 {\cal M}=\int_{\mathbb R}\omega^2 e^{-s\omega} S(d\omega)
 =\frac1\pi\int_{0^+}^\infty\frac{\omega^3}{\sinh(s\omega)}
 \operatorname{Re}\sigma_{xx}(d\omega).
$$
The equality is detailed balance and the Kubo factor $\pi(1-e^{-\beta\omega})/\omega$ at positive frequency. The weight removes any zero-frequency term.

I find
$$
 {\cal M}_{\rm bub}-{\cal M}_{\rm full}=z^2\mathcal D+O(z^3),\qquad
 \mathcal D\ \ge\
 16 t^4 U^2 e^{-s U}\int_0^s(s-r)(1-e^{-Ur})\,dr>0.
$$
The coefficient in density units is $\mathcal D/(4Z_1^2)$. This concerns the vertex defined by the difference from the **exact dressed** bubble at the same parameters.

## Pair integrals

At total momentum K, use the opposite-spin pair basis $|p,K-p\rangle$ (up first). Define
$$
 d(p)=\epsilon_p+\epsilon_{K-p},\quad j(p)=v_p+v_{K-p},\quad
 h=d+U|1\rangle\langle1|
$$
on normalized momentum space, with 1 the constant unit vector. Write
$$
 A=\langle1,e^{-s h}1\rangle,\quad B=\langle j,e^{-s h}j\rangle,\quad C=\langle j,e^{-s h}1\rangle,\quad
 P=\int_p (v_p^2+v_{K-p}^2)e^{-s d(p)} .
$$
All four depend on K and are real. The coefficients of $z^2$ are
$$
 M_{\rm full}^{(2)}=2U^2\int_K(AB-C^2),\qquad
 M_{\rm bub}^{(2)}=2U^2\int_K AP.
$$

For the first identity use the midpoint correlation of the Hermitian force $i[H,J]$. It vanishes in sectors with fewer than two particles or only one spin. Thus only the opposite-spin pair sector enters this coefficient, without a normalization correction. There the force is $iU(|1\rangle\langle j|-|j\rangle\langle1|)$. Tracing the product of two forces alternating with two factors $e^{-sh}$ gives the displayed expression, with one total momentum sum per site.

For the second identity, let $P_z(p,dE)$ be the particle-addition spectral measure of one spin including the initial Gibbs weight and no final weight. The removal measure in the same addition energy variable is $ze^{-\beta E} P_z$. Thus the bubble moment is
$$
 2z\int_p v_p^2\iint e^{-s(E+E')}(E'-E)^2 P_z(p,dE)P_z(p,dE').
$$
At zero order each line is the free atom. At first order only an initial particle of the opposite spin in one of the two lines contributes, because the squared difference kills all free atoms, including normalization terms. On an N-site torus that initial partner $K-p$ has weight $e^{-\beta\epsilon_{K-p}}$. The interacting addition energy is $h-\epsilon_{K-p}$ probed on the unit coordinate vector at p. With the other line free, the exponential factors together become $e^{-s d(p)}e^{-s h}$. The squared difference inserts $h-d(p)$ on each side, sending the coordinate vector to $U|1\rangle/\sqrt N$. This yields $U^2 A e^{-s d(p)}/N$. Counting two choices of line and two spins gives the stated expression by exchanging $p$ and $K-p$. The compact pair spectra allow passage to the integrals by polynomial approximation.

## Sign and quantitative separation

Write $B_0=\int j(p)^2 e^{-s d(p)}\,dp/(2\pi)^2$. In relative coordinate space, after shifting $p\mapsto p+K/2$, d hops along axis i with amplitude $-2t\cos(K_i/2)$ and h adds killing U at the origin in the heat propagator. Choose $-\pi\le K_i\le\pi$. The ket j has coefficients $2t\sin(K_x/2)$ at each of $\pm e_x$, zero elsewhere. Thus every walk in B has nonnegative weight, reduced from its free value by the exponential of minus U times the residence time at zero. In particular $A\ge e^{-sU}$ and
$$
 B_0-B\ge
 64t^4\sin^2(K_x/2)\cos^2(K_x/2)\int_0^s (s-r)(1-e^{-Ur})\,dr.
$$
Indeed retain only two-hop paths through zero. There are four choices for the two endpoints and the middle residence time r has simplex weight $s-r$. Integration of the trigonometric factor gives $1/8$.

It remains to check that the free cross term, after multiplication by A, has the correct integrated sign. The Fourier coefficients of $A(K)$ are nonnegative. Its absolutely convergent closed-walk expansion at zero uses even powers of each $\cos(K_i/2)$ with positive coefficients, including the killing factors independent of K. In contrast,
$$
 B_0-P=2\int_p f(p)f(K-p),\qquad f(p)=v_p e^{-s\epsilon_p}
$$
has nonpositive Fourier coefficients since f is real odd and its coefficients are purely imaginary. Thus $\int_K A(P-B_0)\ge0$. Combining with $\int_K C^2\ge0$ proves the positive margin. No positivity assertion is needed for individual vertex frequencies.

## Uniformity of the activity expansion

The two moments can be expressed using local insertions at separation s in imaginary time. The force density is a sum of bounded bond terms with zero expectation separately by reflection in the bond midpoint. The oriented hopping current changes sign and the interaction stays fixed. The bubble uses the first two energy moments and the zeroth moment of $e^{-sE}P_z$, obtained by inserting at most two commutators with H on a creation operator. Each insertion has bounded support and opposite charges must pair. Here is a direct proof of convergence for these objects.

First scale the hopping inside the Gibbs and imaginary-time propagators by a complex parameter u with $|u|\le2$, keeping the inserted operators fixed. Expand in time-ordered hops around the nonnegative diagonal interaction. For m particles and k hops ordinary absolute path weights, excluding the initial configuration and the hop choices, are at most $|z|^m(2t\beta)^k/k!$. There are at most $(4m)^k$ hop choices. Visited sites joined by actual hops form disjoint connected sets, including singletons. In an ordinary trace each component closes separately. The diagonal weights and the sum over time interleavings factor between components. Fermionic signs factor as well by ordering the modes by component in the trace of even operators. Therefore the partition function is a sum of products of connected weights $w(S)$ on disjoint supports.

For every site x,
$$
 \sum_{S\ni x}2^{|S|}|w(S)|
 \le\sum_{m\ge1,k\ge0}|z|^m C^{m+k}(8t\beta m)^k/k!\le C'|z|
$$
at small activity. The support size is at most $m+k$, each support through x can be encoded by a walk around a spanning tree of length at most twice its size, and there are at most four states per site. By decomposing on the component containing x, induction gives nonzero partition functions on all subsets and $|Z_{\Lambda\setminus x}/Z_\Lambda|\le2$. Indeed after dividing by $Z_{\Lambda\setminus x}$ the nonempty-component correction to 1 is bounded by the preceding sum, by the inductive ratios.

For two fixed local insertions collect all components meeting either insertion support D (their union), including the sites of D in the marked part. The remaining components give the ordinary partition function off the collected sites. In the marked part with m initial particles there are at most $m+1$ between insertions, and at most $m+k+|D|+1$ sites to remove in the ratio bound. Each component touches D and its size is counted by the same tree argument rooted there. Since $|D|$ is bounded, counting the roots, their size compositions and the bounded matrix elements costs at most a constant times another exponential in $m+k$. The same convergent estimate with m replaced by $m+1$ in the hop count proves uniform analyticity for small z. Reordering the two marked insertions with respect to the unmarked part is harmless since the latter is even and returns to its initial configuration.

For spatial summation, use the hopping expansion of the **connected** two-point function. Any hopping monomial whose bonds do not link the supports cancels by trace factorization on disconnected sets (give the bonds separate variables and set all unused bonds to zero). At physical hopping the disconnected part vanishes by the symmetries above. Thus Cauchy estimates on $|u|=2$ yield a uniform exponential bound in the distance of the two supports. Likewise each fixed hopping coefficient uses only clusters attached to the supports, hence stabilizes as the torus grows at fixed displacement. This proves analytic thermodynamic limits including the Fourier sums for bubble lines and the summed force correlation. The same argument applies to local density. These estimates justify the remainders at each fixed positive temperature.

## Relation to previous results

[#7360](https://github.com/OpenRSI-Foundation/physics-commons/issues/7360) derives response identities and full versus bubble results on small interacting clusters. I obtain a sign theorem and integral for a smooth thermodynamic vertex moment via the two-particle propagator.

See [finite-temperature vertex work](https://arxiv.org/abs/1811.08343), [a weak-coupling optical calculation](https://arxiv.org/abs/2205.09217), [spin and charge conductivity](https://arxiv.org/abs/2602.03771) and [the Hubbard review](https://arxiv.org/abs/2104.00064). The low-activity estimate uses a direct polymer argument in the spirit of [Ueltschi](https://arxiv.org/abs/math-ph/0304003).

## Scope and reproduction

This is an integrated optical response in a dilute regime. The weight vanishes at zero frequency. No pointwise sign, DC resistivity, normal-state assumption or conclusion at intermediate doping follows. A grid test compares the pair-sector force trace, the factorized integral and the bubble for three couplings. The sign and positive margin hold by the infinite-volume argument.

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy. Compare the output with [check_output.txt](check_output.txt). See the [research log](log.md).
