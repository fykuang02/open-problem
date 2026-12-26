# PC-90878 · A logarithmic loss of static moment uniform in the dilution

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090878/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

For the exact three-dimensional disordered Hamiltonian of the question I prove, for each fixed $-6<\mu<6$ and $h=J+W$ sufficiently small,

$$
\boxed{\displaystyle
\limsup_{\beta\to\infty}\limsup_{L\to\infty}m_L(\beta)
\le \frac34-J^2\left[\frac{D(\mu)^2}{8}\log\frac1h-C_\mu\right].
}
\tag{1}
$$

Here $D$ is the clean density of states **per spin per site**, with hopping one. The constants are uniform for $0<c\le1$, even if the concentration tends to zero with the couplings. Thus the static moment, including $M$ as defined by the two lower limits, loses at least a logarithmically enhanced multiple of $J^2$ from the free value. The coefficient in (1) is a certified lower bound on the loss. I make no assertion of sharpness.

This controls finite-frequency weight and does **not** decide if a positive zero-frequency moment survives. Neither of the two positive lower-bound milestones follows from it.

## 1. Turning the loss into a torque integral

Throughout, condition on an impurity at zero. In finite volume write $p_a=e^{-\beta E_a}/Z$ and let $\nu_A$ denote the positive spectral measure with weights

$$
\frac{p_a+p_b}{2}\sum_\alpha |(A^\alpha)_{ab}|^2
\quad\text{at}\quad\omega=E_b-E_a
$$

for a Hermitian vector $A$. Write $S=\mathbf S_0$, $T=\mathbf S_0\times\mathbf s_0$. Since $i[H,S]$ equals $\pm JT$, exactly $\omega^2\nu_S=J^2\nu_T$. The total spin weight is $3/4$. Spectral insertion in the imaginary-time integral gives

$$
m_L(\beta)=\mathbb E\int \frac{\tanh(\beta\omega/2)}{\beta\omega/2}\,d\nu_S(\omega).
$$

For a width $s>0$ and $\beta s\ge1$, split at $|\omega|=\sqrt{s/\beta}$. Below this threshold $\omega^2/(\omega^2+s^2)\le1/(\beta s)$, and above it the hyperbolic kernel is at most $2/\sqrt{\beta s}$. Thus

$$
\frac34-m_L(\beta)\ \ge\
J^2\,\mathbb E\int\frac{d\nu_T(\omega)}{\omega^2+s^2}
-\frac{3}{2\sqrt{\beta s}} .
\tag{2}
$$

This avoids identifying the spin response with the ground multiplet in a finite sample.

## 2. A uniform comparison of the interacting bath with a clean sea

I spell out the error control because using the clean electron bubble alone is a perturbative assumption. Let $h_0$ denote the **clean** hopping matrix minus $\mu$ with the spin index included, $a(f)$ the smeared annihilator and $\mathcal L X=[X,H]$ acting on operators. For deterministic one-particle vectors $f$,

$$
\mathcal L a(f)=a(h_0 f)+R(f),\qquad
(\mathbb E\|R(f)\|^2)^{1/2}\le C h\|f\|.
\tag{3}
$$

The disorder term has squared norm $W^2\sum_{x,\sigma} v_x^2|f_{x\sigma}|^2$, by the canonical anticommutation relations. The exchange remainder is a sum of odd single-site operators with local norm at most $C J |f_x|$. Distinct sites have zero cross anticommutator with the adjoint. Bounding the norm squared by the anticommutator norm proves (3) with no volume factor. Conditioning on the impurity variable leaves the Gaussian second moments unchanged.

For each realization use the operator Hilbert norm $\|X\|_*^2=\langle X^\dagger X+XX^\dagger\rangle$. In the energy basis $\mathcal L$ is self-adjoint for this norm, with eigenvalues $E_b-E_a$. Write $P$ for its spectral projections. If $f$ is supported on $h_0\ge\delta>0$, then

$$
P_{(-\infty,\delta/2]}a(f)
=-\int_0^\infty e^{u\mathcal L}P_{(-\infty,\delta/2]}
R(e^{-u h_0}f)\,du.
\tag{4}
$$

Differentiate $e^{u\mathcal L}P a(e^{-u h_0}f)$, using (3). At infinity the product tends to zero by spectral separation. The averaged root mean square of (4) in the star norm is at most $C h\|f\|/\delta$, since $\|X\|_*\le\sqrt2\|X\|$ and the exponential factors leave $e^{-u\delta/2}$. In $\langle a(f)^\dagger a(f)\rangle$ the spectral weights relative to the star norm are $p_b/(p_a+p_b)=1/(1+e^{\beta\omega})$. Therefore

$$
\mathbb E\langle a(f)^\dagger a(f)\rangle
\le C[(h/\delta)^2+e^{-\beta\delta/2}]\|f\|^2 .
\tag{5}
$$

For $h_0\le-\delta$ the same estimate bounds $\mathbb E\langle a(f)a(f)^\dagger\rangle$ by reversing the spectral cut and signs of both exponents in (4).

Consider a product of at most four fields at zero or their clean time evolutions, possibly multiplied by bounded impurity spin matrices. Split each one-particle vector above, below and within $[-\delta,\delta]$. Every middle term costs at most $C\sqrt{p_L(\delta)}$ by the operator norm of a fermion field, where $p_L$ is the fraction of clean momenta in the middle band. Time phases do not change it. On the other bands, empty-band annihilators and filled-band creators are approximate annihilators of the sea by (5). Anticommute them to the right, recording the scalar contractions. Terms ending in such an operator are bounded in expectation by Cauchy-Schwarz and (5). If only their adjoints remain, use the corresponding bound on the left. The surviving scalar contractions give precisely the clean sea Wick expectation times the spin expectation, with a further $O(\sqrt{p_L(\delta)})$ to restore the discarded band. The on-site impurity reduced state is $I/2$ by exact spin rotation invariance for each realization. This argument does not assume that the full impurity state factorizes.

Finally (3) and real-time Duhamel comparison give

$$
\mathbb E\|a(f;t)-a_{\rm clean}(f;t)\|\le C h |t|\|f\|.
$$

Here the integrand is the full unitary evolution of the remainder on a deterministically evolved clean vector. Also $\|S(t)-S\|\le C J|t|$ by the local equation of motion. Applying these comparisons to the bounded factors of the torque gives for its real symmetrized correlation $C_T(t)=\int\cos(t\omega)\,d\nu_T$,

$$
|\mathbb E C_T(t)-C_{T,L}^{0}(t)|
\le C\left(h |t|+h/\delta+e^{-\beta\delta/4}+\sqrt{p_L(\delta)}\right).
\tag{6}
$$

The superscript zero uses the clean filled sea and a static independent spin. The estimate is uniform in the impurity configuration. The disorder bound is after Gaussian averaging. In particular unbounded disorder has not been replaced by a uniform pointwise cutoff.

## 3. Extracting the logarithm in the specified order

The clean dispersion is $-2\sum_{j=1}^3\cos k_j$. Its density of states $D$ is the triple convolution of the one-coordinate arcsine density and is positive throughout the open band. It is bounded and Hölder continuous of any order below $1/2$. Indeed its characteristic function is $J_0(2t)^3=O((1+|t|)^{-3/2})$ by stationary phase, where $J_0$ here denotes the Bessel function. Fourier inversion gives the claimed regularity. Hence $p_L(\delta)\to O(\delta)$ by Riemann sums.

Integrate (6) against $e^{-s|t|}/(2s)$, whose Fourier transform is $(s^2+\omega^2)^{-1}$. After $L\to\infty$ and then $\beta\to\infty$, the error in the filtered torque integral is bounded by

$$
C\left[\frac h{s^3}+\frac{h/\delta+\sqrt\delta}{s^2}\right].
\tag{7}
$$

The clean term converges by bounded convergence. Explicitly the independent unpolarized impurity contraction is $\langle S^a S^b\rangle=\delta_{ab}/4$. Summing the two antisymmetric symbols gives half the sum over the three electron-spin components. Each electron component contributes a spin trace $\operatorname{tr}[(\sigma^a/2)^2]=1/2$ multiplying the particle-hole integral. Thus the clean filtered torque is

$$
\frac34\int_{-6}^{\mu}dE\int_\mu^6 dE'\,
\frac{D(E)D(E')}{(E'-E)^2+s^2}
=\frac34 D(\mu)^2\log(1/s)+O_\mu(1).
\tag{8}
$$

To see this, fix a small square about the corner with $E<\mu<E'$. For gap $u=E'-E$ below its side length the cross-section has integration length $u$. Replacing the two densities by their endpoint values has integrable error $O(u^{1+\alpha}/(u^2+s^2))$ for any Hölder exponent $\alpha>0$. The remainder away from the corner is uniformly bounded.

Take $\delta=h^{2/3}$ and $s=h^{1/6}$. Then (7) stays bounded, and (8) yields (1) through (2). Both cutoffs are held fixed during the two limits for each choice of nonzero couplings. In particular the local susceptibility may still diverge with either zero or positive static moment.

## 4. Comparison and verification

[The original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/7225) defines the observable. [Haoyu Sun's submission 8009](https://github.com/OpenRSI-Foundation/physics-commons/issues/8009) and its [pinned proof](https://github.com/DavetheSlayer/physics-commons-solutions/blob/0b316d4faa5c7a158d19a94d7e854ffc771f4dfc/pc-90878/proof.md) give the spectral formula, a Falk–Bruch lower bound, rare-region windows and RKKY analysis. The present upper bound on the static weight uses a different step, a quantitative clean-sea comparison for the **interacting torque spectrum** under arbitrarily dilute conditioning. [Kettemann](https://arxiv.org/abs/2408.03112) and [Rabelo et al.](https://arxiv.org/abs/2511.19389) discuss the competing physical mechanisms. No effective RKKY Hamiltonian is substituted in (1).

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. It verifies the exact torque relation and finite-temperature filter inequality on a two-site graph with two impurities. A separate quadrature checks the density of states at band center and the logarithmic coefficient in the constant-density corner integral. These checks do not simulate the thermodynamic limit.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
