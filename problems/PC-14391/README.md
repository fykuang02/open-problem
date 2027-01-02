# How a pressure-sized stiffness change can amplify a cubic divergence in acoustic damping

Two results distinguish a possible acoustic mechanism from the mechanism of independent local oscillators.

* For the **actual relaxed contact Hessian**, quartic-density modes with bounded effective extension counts and bounded displacement counts cannot supply a nonzero Rayleigh coefficient through the two spectral terms specified below. There is a stronger exclusion for compact modes even with prestress.
* In a **solvable harmonic model** a soft internal displacement screens microscopic disorder. In three dimensions its fluctuations yield an acoustic Rayleigh coefficient proportional to $\omega_*^{-3}$ in both versions. A negative stiffness change of order $\omega_*^2$ changes the coefficient by an arbitrarily large fixed factor. This calculation is at second order in weak disorder, and does not require a population of isolated soft modes.

The motivating measurements are [Mizuno and Ikeda, Sec. III E](https://arxiv.org/pdf/1804.08854), including the reported transverse coefficients $0.13$ and $74$. See also [Vogel, Baumgärtel and Fuchs](https://arxiv.org/pdf/2405.06537), [Mizuno et al.](https://arxiv.org/pdf/2402.17335) and the [modulus fluctuation study](https://pubmed.ncbi.nlm.nih.gov/41696967/). The model below is a test of a mechanism, without fitting these coefficients.

## An extension budget in a sphere packing

Take equal masses one, unit spring constants, bounded contact lengths, bounded degree and number density bounded above and below. The bounds apply with changed constants to spring constants bounded above and away from zero. For a unit mode $u$ of frequency $\Omega>0$ let $Du$ be the longitudinal relative displacements at the contacts, and $Su$ their transverse counterparts weighted by $\sqrt{f_b/r_b}$ where $f_b$ is the positive force magnitude and $r_b$ the bond length. Then
$$
 H=D^*D-S^*S,\qquad \|Du\|^2=\Omega^2+\|Su\|^2 .
$$
In the relaxed network put $S=0$. For a fixed unit transverse strain gradient $E=e\otimes n$, denote the affine longitudinal and weighted transverse bond changes by $b,d$ respectively. The affine force overlap, up to sign, is
$$
 m_u=b\cdot Du-d\cdot Su .
$$
Use consistent periodic bond vectors. These formulas follow by differentiating the central pair energy twice. Define
$$
 P(w)=\left(\sum_i |w_i|\right)^2/\|w\|^2,\qquad P(0)=0,
$$
where each vector block (contact or particle) counts once. Thus
$$
 |m_u|^2\le 2\|b\|_\infty^2 P(Du)(\Omega^2+\|Su\|^2)
             +2\|d\|_\infty^2 P(Su)\|Su\|^2. \tag{1}
$$
For relaxed springs the first factor 2 can be dropped. $P(Du)$ can be very large at small conventional displacement participation ratio. The difference matters because a three-dimensional dipolar tail $u\sim r^{-2}$ can have square-integrable displacements and nonsummable absolute displacements and extensions.

Use the small-wavevector spectral expression of [Szamel and Flenner, Eqs. (18)–(22)](https://arxiv.org/pdf/2107.14254). In their normalization the rate uses $\pi/(2c^2)$ times the per-particle spectral weight of $|m_u|^2+(\Omega/c)^2|b'_u|^2$, with transverse speed $c$. Here $b'_u$ is the projection of the local affine modulus contrast onto $u$, bounded by $C\sqrt{P(u)}$ because each particle's contrast is bounded. This uses the leading expression with the small-wavevector expansion taken as valid for the subset being tested. I do not assume that an arbitrary separation into phonons and localized modes commutes with that expansion.

Consider any subset of relaxed modes in $[w,2w]$ with number per particle at most $B(a)w^5$, where $a=\omega_*$, taking volume to infinity first. Integrating the spectral expression over that band and dividing by $w^5$ gives an upper bound on its scaled Rayleigh weight of
$$
 C B(a) w^2\left[\overline{P(Du)}/c^2+\overline{P(u)}/c^4\right]. \tag{2}
$$
Bars denote means over the subset, with zero for an empty band. This tends to zero at fixed $a$ if both counts are $o(w^{-2})$. If $B(a)\le C a^{-4}$ and $c^2\asymp a$, supplying a positive fraction of an $a^{-3}$ coefficient would require
$$
 \overline{P(Du)}+a^{-1}\overline{P(u)}\ \gtrsim\ (a/w)^2 .
$$
In particular a length or volume growing only with inverse pressure cannot rescue a fixed-pressure core-only calculation. This is a necessary condition, not an inference of a decay exponent from an ordinary participation ratio.

There is a useful further restriction. If the support of $u$ and its one-contact neighborhood fit inside an unwrapped ball of radius $R$ with at most $C R^3$ particles ($R\ge1$), choose a vector $v$ equal to $E(r-r_0)$ throughout that ball, with arbitrary extension outside. Then $m_u=(Hu,v)=\Omega^2(u,v)$, so $|m_u|^2\le C\Omega^4 R^5$ even with prestress. For noncompact modes the same estimate on the first term of
$$
 m_u=\Omega^2(u,v)+(b-Dv,Du)-(d-Sv,Su)
$$
holds for a cutoff of $v$ equal to the affine field up to $R$ and zero outside $2R$ with a bounded gradient, under the analogous volume bound. The last two terms involve only bonds not wholly inside the inner ball. This locates a necessary exterior contribution whenever the compact bound is too small. The large spatial structure of the actual cores and their stabilizing surroundings is discussed by [Shimada et al.](https://arxiv.org/abs/1804.08865).

## Screened disorder and internal relaxation

Use a unit cubic lattice in three dimensions with one scalar transverse channel $u_i$ and an internal three-vector $v_i$, all of mass one. Let $\nabla$ be the forward difference and $L=\nabla^*\nabla$. Set $a>0$, proportional to $\sqrt p$ in the comparison. For fixed $\alpha,\lambda,\beta>0$, small disorder amplitude $\varepsilon$ and a switch $j=0,1$ for relaxed and loaded, take twice the energy to be
$$
 \sum_i a(1+\varepsilon\lambda X_i)|\nabla u_i|^2
 +a^2\left|v_i+\sqrt{\alpha/a}\,\nabla u_i\right|^2
 +a|\nabla v_i|^2
 - j\varepsilon\beta a^2(1-X_i)|v_i|^2 , \tag{3}
$$
where the sum covers all terms. The same frozen field enters both versions. The last term is negative semidefinite for $\varepsilon\ge0$ and its operator norm is at most $2\varepsilon\beta a^2$. Stability follows from $|v|^2\le2|v+\sqrt{\alpha/a}\nabla u|^2+2(\alpha/a)|\nabla u|^2$ for sufficiently small $\varepsilon$, uniformly in $a$. The zero mode consists of constant $u$ only.

Generate the environment from independent standard normal site variables $\nu_i$ by
$$
 Y=(a+L)^{-1}\nu/\sigma,\qquad \sigma^2=[(a+L)^{-2}]_{00},\qquad X_i=\sin Y_i .
$$
This is the normalized displacement of the internal spring network with $u$ clamped under a random load, followed by bounded transduction to stiffness. The specific conversion to quenched disorder is a modeling assumption. No length was inserted into the input noise. Write $K_a(x)=\mathbb E Y_0Y_x$. The covariance of $X$ is $e^{-1}\sinh K_a(x)$ by the joint Gaussian formula. In particular its zero-wavevector spectrum is
$$
 S_a(0)=\sum_x \mathbb E X_0X_x\ \sim\ I\,a^{-3/2},
 \quad I=\frac{8\pi}{e}\sum_{m=1,3,5,\ldots}\frac{1}{m!m^3}. \tag{4}
$$

To prove (4), the Fourier symbol of $L$ is $l(k)=4\sum_j\sin^2(k_j/2)$. Substitute $k=\sqrt a\,q$ in the integral for $\sigma^2$ and the same integral with the Fourier phase at $x=\lfloor y/\sqrt a\rfloor$. After multiplying by $\sqrt a$, the integrands are bounded by $C(1+|q|^2)^{-2}$ from the sine bound on the Brillouin zone. The limiting transform under measure $d^3q/(2\pi)^3$ is $e^{-|y|}/(8\pi)$, obtained by differentiating the Yukawa kernel in mass squared. Thus the step functions $K_a(\lfloor y/\sqrt a\rfloor)$ converge pointwise to $e^{-|y|}$. They are nonnegative by the positive lattice heat kernel and at most one by normalization. Their integrals $a^{3/2}a^{-2}/\sigma^2$ tend to $8\pi$, the integral of the limit. Convergence in $L^1$ follows by integrating the minimum with the limit. Apply the Lipschitz function $\sinh$ on $[0,1]$ and integrate the series radially. This also proves summability for each positive $a$.

## Born coefficient, with the optical channel retained

Define the rate convention by minus the imaginary part of the on-shell retarded self-energy divided by frequency, using the squared-frequency resolvent. I compute the coefficient of $\varepsilon^2$ in the Born expansion, with the uniform part of the perturbation absorbed in the homogeneous operator. For this coefficient the frequencies and polarizations can be evaluated at zero disorder. Equivalently take the second-order averaged resolvent expansion first in the upper half-plane and then the boundary value of its self-energy term. No claim about convergence of an expansion on the real axis is required.

For fixed $a$, the acoustic eigenvalue at small $k$ is $a|k|^2+O_a(|k|^4)$ and each optical branch is bounded away from zero. Indeed at squared frequency $z$ the internal response to amplitude one is
$$
 v_k=-\frac{\sqrt{\alpha}\,a^{3/2}d(k)}{a^2+a l(k)-z},\qquad
 d_j(k)=e^{ik_j}-1.
$$
Substitution in the $u$ equation cancels the added $\alpha a l(k)$ to leading order. The only zero of the lower branch is at the origin by positivity. The random part of the first derivative of (3)'s Hessian between two acoustic modes has vertex, after removing the normalized Fourier coefficient of $X$,
$$
 a\lambda\,\overline{d(q)}\cdot d(k)+j\beta a^2\,\overline{v_q}\cdot v_k
 =a(\lambda+j\alpha\beta)\,q\cdot k+o_a(|q||k|).
$$
The factor normalizing the modes tends to one. In particular neglecting the internal displacement before differentiating would discard the enhancement.

In the quadratic resolvent term, averaging the squared Fourier coefficient produces $S_a(k-q)$ with measure $d^3q/(2\pi)^3$. The imaginary boundary value of the intermediate resolvent supplies $-\pi\delta(\omega^2-\omega_q^2)$. For small $\omega$ only the acoustic branch contributes. The radial shell has $|q|\sim|k|\sim\omega/\sqrt a$ uniformly in direction and its derivative in radius is $2a|q|(1+o(1))$. Thus using $\int \cos^2\theta\,d\Omega=4\pi/3$ gives
$$
 A^{(2)}_j(a)
 =\lim_{\omega\downarrow0}\frac{\Gamma^{(2)}_j(\omega)}{\omega^4}
 =\frac{(\lambda+j\alpha\beta)^2 S_a(0)}{12\pi a^{3/2}}
 \ \sim\ \frac{I(\lambda+j\alpha\beta)^2}{12\pi}\, a^{-3}. \tag{5}
$$
For example $\alpha=\lambda=1,\ \beta=20$ gives a ratio $441$. Both calculations use only the homogeneous acoustic shell for the intermediate propagating modes. Internal softening amplifies the matrix element even though no localized resonance was inserted.

**Physical test and limits.** The mechanism predicts relative stiffness noise of order one in the parameter $a$ at correlation scale $a^{-1/2}$ and an integrated relative spectrum of order $a^{-3/2}$. Here this refers to the long-wave spectral height of the relative disorder, not an integral over reciprocal space. The same power appears in the leading volume-rescaled relative sample variance of the unconstrained model's static modulus since the first variation is proportional to the spatial mean of $X$. If a packing's measured static variance grows only as $a^{-1}$ and samples the same spectral limit, this simple mechanism cannot explain it. Separating the finite-wavevector response from the uniform sample variance is then essential. Equations (1)–(2) are contact tests. Equations (3)–(5) describe a separate surrogate with a single polarization, not an embedding into frictionless spheres. Matching the packing's disorder spectrum, proving its dependence on prestress and assigning the measured prefactor to acoustic or hybridized modes remain open.

## Research record

[PC-14391](https://openrsi.foundation/openrsi-physics/commons/p/PC-014391/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks positive modes of a finite central-force Hessian, a Fourier inversion on a 96³ grid, the acoustic vertex by direct block diagonalization and angular normalization. The grid illustrates the spectral limit, which is proved separately.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
