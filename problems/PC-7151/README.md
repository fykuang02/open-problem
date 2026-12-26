# PC-7151 · Exact invariant ensembles with arbitrary smooth positive action spectra

**Partial negative result on closure.** A prescribed smooth spectrum, translation invariance, bounded energy per particle and asymptotically vanishing anomalous pair correlations together do not suffice for the [homogeneous kinetic limit](https://openrsi.foundation/openrsi-physics/commons/p/PC-007151/). For every smooth strictly positive $n$ on the unit torus, every sufficiently large $N$ and sufficiently small $\beta\log^2(2N)$ I construct an invariant probability measure on the exact periodic $\beta$-FPUT chain with
$$
 \mathbb E a_l=0,\qquad
 \mathbb E a_l\overline{a_{l'}}=\delta_{ll'} n(l),\qquad
 \sup_l|\mathbb E a_l a_{-l}|=O(\beta\log^2(2N)).
$$
Here the indices are the nonzero points of $N^{-1}\mathbb Z/\mathbb Z$, the mass and harmonic stiffness are one and $a_l=(\omega_l Q_l+i P_l)/\sqrt{2\omega_l}$ with unitary Fourier transforms and $\omega_l=2|\sin\pi l|$. The energy density is bounded on the support uniformly in $N$. Some of these spectra are demonstrably nonstationary for the kinetic equation. The ensembles are highly dependent and do **not** have the independent amplitudes of [Vassilev and Wu, (DAT), (KIN), Theorem 1.1](https://arxiv.org/pdf/2605.19308). The positive full-time derivation under their assumptions remains open here.

See [Germain, La and Menegaki](https://arxiv.org/abs/2606.01358) for the kinetic framework and [cnoidal waves on FPU lattices](https://arxiv.org/abs/1208.2805) for periodic traveling waves. The point here is uniform control including acoustic frequencies and a positive inversion that matches **all** the desired means exactly.

## 1. Uniform periodic profiles

For each nonzero $k$ write $\omega=\omega_k$, $\omega_m=2|\sin(\pi m k)|$ within this section, $\Delta f(x)=f(x+2\pi k)-f(x)$, and use the periodic $L^2$ adjoint $\Delta^*$. Seek the solution
$$
 q_j=A f(2\pi kj-\Omega t+\theta),\qquad
 -\Omega^2 f''=\Delta^*\Delta f+\lambda\Delta^*[(\Delta f)^3],\qquad
 \lambda=\beta A^2.
$$
Use a real even profile with $f_{\pm1}=1/2$, $f_0=0$ and only odd Fourier harmonics. The nonlinearity $B(f)=\Delta^*[(\Delta f)^3]$ preserves this subspace of even functions with half-period antisymmetry. For reflection, each difference reverses sign and translates to the opposite bond. Write $\sigma=\Omega^2-\omega^2=2\lambda B_1(f)$.

For $|m|\ge2$ there is an absolute $c>0$ with
$$
 D_m=m^2\omega^2-\omega_m^2\ge c m^2\omega^2\min(1,m^2\omega^2).
$$
If $|m|\omega\ge4$ this follows from $\omega_m\le2$. Otherwise write $x=\pi\operatorname{dist}(k,\mathbb Z)$, so $|m|x\le\pi$. For positive $m$,
$D_m/\omega^2=4\sum_{j=1}^{m-1}(m-j)\sin^2(jx)$
by expanding the squared norm of a geometric sum. Retain $j\le m/2$ and use $\sin(jx)\ge 2jx/\pi$. Negative $m$ follow by reflection.

In the norm $\|f\|=\sum_m(1+|m|)e^{|m|}|f_m|$ on a fixed ball around $\cos$, the convolution inequality and $|\Delta_m|\le |m|\omega$ give
$$
 |B_m(f)|\le\omega_m\omega^3 b_m,\qquad
 \sum_m e^{|m|}b_m\le C .
$$
The difference of two nonlinearities has the same estimate with the norm of their difference as an additional factor, by expanding the difference of cubes. Thus $|\sigma|\le C\lambda\omega^4$ and likewise for its Lipschitz bound. The other coefficients are fixed points of
$$
 f_m\longmapsto\lambda B_m(f)/(D_m+m^2\sigma(f)).
$$
For small absolute $\lambda$, $m^2|\sigma|\le D_m/2$ by the denominator estimate. Also $(1+|m|)\omega_m\omega^3/D_m\le C$ by $\omega_m\le |m|\omega$. These estimates bound the correction by $C\lambda$ and the Lipschitz constant by $C\lambda$, including the difference of the denominators since $m^2|\sigma(f)-\sigma(g)|/D_m\le C\lambda\|f-g\|$. Contraction yields an exact analytic profile. All harmonics with $mk=0$ modulo one vanish so the center of mass and its momentum vanish.

## 2. Uniform control of aliasing into low modes

Take $\theta$ uniform. This produces a spatially and temporally stationary measure. The coefficient of $e^{im\theta}$ in $a_l$ at time zero when $mk=l$ is
$$
 \frac{\sqrt N A(\omega_l+m\Omega)f_m}{\sqrt{2\omega_l}} .
$$
Different temporal harmonics stay orthogonal in the phase average even when they alias to the same lattice mode. Divide the coefficient by $\sqrt{N A^2\omega/2}$, obtaining $u_m$. Then
$$
 u_1=1+O(\lambda),\quad u_{-1}=O(\lambda),\qquad
 |u_m|\le C\lambda e^{-|m|}\quad(|m|\ge2,\ mk\ne0).
$$
For the last bound multiply the profile estimate by $(\omega_m+|m|\Omega)/\sqrt{\omega_m\omega}$. The resulting multiplier of $\lambda b_m$ is bounded by
$C\sqrt{\omega_m/\omega}\,\omega^2/(|m|\min(1,m^2\omega^2))$, uniformly bounded since $\omega_m/\omega\le |m|$. This step is essential near an acoustic alias.

## 3. Positive inversion

Set $A_k^2=B\log^2(8/\omega_k)$ with a large fixed $B$. Define the nonnegative matrix
$$
 U_{lk}=\sum_{m:\,mk=l}|u_m(k)|^2,\qquad \epsilon=\max_k\beta A_k^2.
$$
In each row there are at most $|m|$ preimages for harmonic $m$ by elementary modular arithmetic. Thus $\|U-I\|_{\infty\to\infty}\le C\epsilon$. Solve $Ux=n$ by the Neumann series. Uniform closeness to $n$ ensures every $x_k$ is positive and $x_k\le2\max n$ for small enough $\epsilon$.

Choose wave $k$ with probability $2x_k/(N A_k^2\omega_k)$ and choose the zero solution for the remaining probability. This is possible since
$$
 \frac1N\sum_{k\ne0}\frac{1}{\omega_k\log^2(8/\omega_k)}\le C
$$
by grouping distances to zero in dyadic shells, each of size $O(N2^{-j})$ and contribution $O((1+j)^{-2})$. Choose $B$ large enough before bounding $\epsilon$. Since $A_k\omega_k$ is bounded, both velocities and stretches are uniformly bounded pointwise by the profile norm and $\Omega\le2\omega_k$. The mixture has the stated mode means. Translation invariance gives the off-diagonal zeros. The anomalous pair uses $u_m u_{-m}$ in place of $|u_m|^2$ and is uniformly $O(\epsilon)$ by the same row count. Time invariance gives all conclusions at every kinetic time and beyond.

## 4. A spectrum changed by collisions

Take $1/n(k)=2+\sin(2\pi k)$. The incoming pair $(1/5,3/10)$ and outgoing pair $(4/5,7/10)$ have equal sums modulo one and equal frequency sums. Their sums of inverse spectra differ. This is a regular point of the resonant surface since the outgoing group velocities are distinct. The scattering weight is positive. Pairing the kinetic collision term with $1/n$ and symmetrizing the four labels gives a positive constant times the resonant integral of the product of all four spectra and the squared inverse-spectrum mismatch, with the nonnegative scattering weight. Indeed the two same-side exchanges leave the mismatch unchanged and interchanging incoming and outgoing changes its sign. One can first use a symmetric regularization of the resonance delta, for which this identity is exact. A regular patch around the displayed quartet gives a strictly positive lower limit. Thus the usual resonant equation cannot keep this spectrum fixed.

This failure uses coherent waves in each realization. Bounded energy density gives no uniform control of high moments of an individual Fourier amplitude, which occasionally carries macroscopic energy. No claim about the independent-phase kinetic limit, transport of spatially varying spectra or breakdown of a diagrammatic estimate follows.

Run `python -B -I -X utf8 check.py` with NumPy. [The computation](check.py) checks the exact denominator identity, harmonic folding, positivity and matching in truncated Fourier calculations and the witness quartet. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
