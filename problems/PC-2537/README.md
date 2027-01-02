# Shear-axis locking halves a rare-band exponent in a projected elastic model

[Ghaznavi, Rossi, Zamponi and Manning](https://arxiv.org/html/2512.03252v1) compare shear and random displacement driving and identify a regime in which high-strain patches incompletely predict large bands. Their Appendix A and [Morse et al.](https://arxiv.org/abs/2009.07706) motivate using a projection constraint and scaling by an elastic modulus. Here I solve a **single-band instability model** in which the possible system-spanning straight slip lines include every periodic direction. The quenched drive alone determines which band reaches its slip threshold first. The local shear axes of one comparison ensemble are locked exactly, while preserving the scalar displacement correlation function.

**Result.** Let $h=\xi/L$. At fixed $h>0$ a macroscopic stress drop from a spanning band has positive probability even for the isotropic drive, but need not occur in every realization. As $h\to0$ with a fixed finite modulus-scaled loading window, the probability decreases as $h^{\beta+o(1)}$. The locked drive along the cell's shear axes has exactly half the isotropic exponent. Rotating the lock by $45^\circ$ restores the isotropic exponent. This last distinction reflects the shortest allowed winding vectors on a square torus. The calculation predicts a smooth-in-scale rarity mechanism without a positive onset in $h$. It does not establish a transition law in a particle packing.

## Projection, compatibility and stress drop

Use box units for position and displacement and shear-modulus units for stress. For plane isotropic linear elasticity on the square unit torus, write $K$ for the elastic operator with Fourier symbol
$$
 K_m=4\pi^2 |m|^2(P_T+\rho^{-1}P_L),\qquad 0<\rho<1 .
$$
Here $P_L$ is projection onto $m$ and $P_T=I-P_L$. Translation is removed. Fix a mean-zero vector field $c$ and impose $\langle c,u\rangle=\gamma$ with spatially averaged inner product. Set $M=\langle c,K^{-1}c\rangle$. A rescaling of $c$ by any positive constant cancels in the quantities below when $\gamma$ scales with it. Use the scaled strain $g=\gamma/\sqrt M$ and conjugate scaled stress $\hat\sigma=\sqrt M\,\sigma$ so the pre-slip slope is one.

A primitive integer normal $n$ modulo sign and a phase $a\in[0,1)$ define the single connected line $n\cdot x=a\bmod1$ of length $|n|$. Let $t$ be its unit tangent. The periodic sawtooth $S$ of zero mean with derivative $\delta_0-1$ defines a displacement
$$
 s B_{n,a}(x)=s\,t S(n\cdot x-a)/|n|.
$$
Here $s$ is the signed integrated slip, and the jump is $s/|n|$ along $t$. Its singular strain is plastic. The remaining uniform engineering shear has magnitude $|s|$ and energy density $s^2/2$. Any regular periodic correction has zero mean strain, so its elastic energy adds to this. This defines the elastic domain with a slip discontinuity. Equivalently one can regularize the periodic delta and subtract the same regularized plastic strain, then shrink the width.

Put $p_{n,a}=\langle c,B_{n,a}\rangle$. Relaxing the regular part at fixed projection gives the exact energy per area
$$
 U(\gamma,s)=\frac{s^2}2+\frac{(\gamma-p_{n,a}s)^2}{2M}
$$
by minimizing the quadratic form in the direction $K^{-1}c$. The integrated band force at $s=0$ has magnitude $g|p_{n,a}|/\sqrt M$. Because length cancels the jump normalization, a common threshold on the line-averaged resolved traction is a threshold on this force.

Assume all candidate straight faults have static strength $Y>0$. Upon reaching it, one fault unlocks and has sliding resistance $0\le Y_d<Y$. Follow the first such event, keeping the rest locked. This is an idealized slip weakening rule. There is no other yielding before that event. Define
$$
 Z_h=\sup_{n,a}|p_{n,a}|/\sqrt M .
$$
The first trigger occurs at $g=Y/Z_h$. Holding $\gamma$ fixed and minimizing $U+Y_d|s|$ on that fault gives
$$
 |s|=\frac{Y-Y_d}{1+Z_h^2},\qquad
 \Delta\hat\sigma=\frac{(Y-Y_d)Z_h}{1+Z_h^2}. \tag{1}
$$
The unscaled drop is $\Delta\hat\sigma/\sqrt M$. For an $L^2$-normalized $c$, $\sqrt M\le1/(2\pi)$, so a lower bound on the scaled drop also ensures a nonvanishing unscaled drop. In a window $0<g<G$, the trigger event is $Z_h>\tau=Y/G$.

## Matched fields

Use real stationary Gaussian displacement fields. From one representative of each $\pm m$ take independent standard real Gaussian coordinates for the orthonormal cosine and sine modes, with covariance in each polarization block $w_m\Gamma_m$, where $w_m=\exp(-2\pi^2 h^2|m|^2)$. The three choices are

* isotropic on the reciprocal lattice, $\Gamma_m=I/2$;
* shear lock, $\Gamma_m=dd^T$ with $d=(m_y,m_x)/|m|$;
* diagonal lock, $\Gamma_m=dd^T$ with $d=(m_x,-m_y)/|m|$.

In the shear lock $\partial_x c_x=\partial_y c_y$ exactly, so the deviatoric strain has only off-diagonal components. In the diagonal lock $\partial_y c_x+\partial_x c_y=0$. These constrain the imposed **input** strain axes, allowing either sign. Elastic relaxation can rotate the output. All fields have the same unnormalized scalar covariance $\mathbb E[c(x)\cdot c(0)]$ because $\operatorname{tr}\Gamma_m=1$. This is the same periodized Gaussian width after zero-mode removal. Individual tensor components need not have that same range, and sample normalization changes covariance in general. The comparison uses the scalar ensemble covariance before normalization, since (1) is scale invariant.

## Exponent theorem

Let $C=(1+\rho)/(4\pi)$. Let $\lambda_0>0$ be the unique root
$$
 \sum_{j=1}^\infty \frac{2}{4\pi^2 j^2\lambda_0+\tau^2}=1 . \tag{2}
$$
For the shear lock set $\lambda_*=\lambda_0$. For either other ensemble set $\lambda_*=\lambda_0/2$. Then
$$
 \lim_{h\downarrow0}\frac{\log\Pr(Z_h>\tau)}{\log h}
 =\beta=\frac{\tau^2 C}{2\lambda_*}. \tag{3}
$$
The limit is unchanged if the event additionally requires any fixed positive drop strictly below $(Y-Y_d)\tau/(1+\tau^2)$ in (1).

**Quadratic representation.** In independent real normal coordinates $z$ write $M=z^T D_h z$, $p_{n,a}=b_{n,a,h}^T z$. The blocks of $D_h$ are
$$
 \frac{w_m}{4\pi^2|m|^2}\Gamma_m^{1/2}(P_T+\rho P_L)\Gamma_m^{1/2}.
$$
Uniformly as $h\downarrow0$,
$$
 \operatorname{tr}D_h=C\log(1/h)+O(1),\qquad \operatorname{tr}D_h^2=O(1).
$$
Indeed the angular average of the trace of the polarization factor is $(1+\rho)/2$ in every case. For a lock the transverse fraction is $\cos^2(2\theta)$ or $\sin^2(2\theta)$ where $\theta=\arg m$. The lattice sum differs from its radial-angular integral outside the unit disk by $O(1)$ by integrating the cellwise gradient bound $O(|m|^{-3})$ uniformly in $h$. Counting both sine and cosine gives the full lattice. The square trace is bounded by summability of $|m|^{-4}$.

Only multiples $m=jn$ enter $p$. By the Fourier coefficients of $S$, the squared norm of the $j$th sine-cosine block of $b$ is
$$
 2v_n w_{jn}/(4\pi^2 j^2 |n|^2).
$$
Here $v_n=1/2$ for isotropic input or the transverse fraction just given for a lock. This block is an eigenvector of $D_h$ with eigenvalue $d_n w_{jn}/(4\pi^2 j^2 |n|^2)$, where $d_n=1/2$ in the isotropic case and $d_n=v_n+\rho(1-v_n)$ in the locks.

For fixed $n,a$, $bb^T-\tau^2D_h$ has at most one positive eigenvalue. For $v_n>0$ its positive eigenvalue solves $b^T(\lambda I+\tau^2 D_h)^{-1}b=1$, by the rank-one equation. The sum diverges at zero and decreases to zero. Dropping the exponential cutoff increases the sum, giving the limiting root defined by
$$
 \sum_{j\ge1}\frac{2v_n}{4\pi^2j^2 |n|^2\lambda+\tau^2 d_n}=1.
$$
For isotropic input the maximum root is $\lambda_0/2$ on an axial normal. In a lock the root is at most $v_n\lambda_0/|n|^2$ since $d_n\ge v_n$. The shear lock attains $\lambda_0$ axially. The diagonal lock vanishes axially and attains $\lambda_0/2$ diagonally. Thus $\lambda_*$ is a uniform upper bound and is approached at a fixed normal.

**Single-band upper estimate.** Write $H=\log(1/h)$. For any $0<r<1/(2\lambda_*)$, exponential Markov and Gaussian diagonalization give
$$
 \Pr(p^2>\tau^2M)\le\exp[-r\tau^2 C H+O_r(1)]
$$
uniformly. Indeed for $U=bb^T-\tau^2D_h$ the log moment is $-\frac12\sum_i\log(1-2r\lambda_i(U))$. Its difference from $r\operatorname{tr}U$ is bounded by a constant times $\operatorname{tr}U^2=O(1)$. The same calculations can be made by finite truncation followed by Fatou's lemma. The bound on $\|b\|$ is uniform. Also $\Pr(M<CH/2)$ decays faster than $\exp(-aH)$ for any fixed $a$ by the same estimate with $U=-D_h$ and arbitrarily large fixed $r$.

**Maximizing over straight lines.** The Gaussian process $p_{n,a}$ has variance at most $C_1/|n|^2$ and increment variance at most $C_1|a-a'|/|n|^2$, by summing $\min(j^2|a-a'|^2,1)/j^2$. For an interval of length $l\le1$, the probability of an oscillation exceeding $u$ from its left endpoint is at most $C_2\exp(-c_2 |n|^2u^2/l)$ when $|n|^2u^2/l\ge1$. To see this, telescope over dyadic levels $j\ge0$, assigning thresholds proportional to $u\,2^{-j/4}$ with sum $u$, and sum the Gaussian tails of at most $2^{j+1}$ increments at each level. For fixed $h$ the processes are smooth. The same tail bounds ensure that the maximum over normals is attained almost surely.

On $M\ge CH/2$ discard $|n|>H$ at superexponentially small cost in $H$, by the preceding tail with $l=1$ and the value at zero. For the remaining normals take a phase mesh of step at most $H^{-2}$. Missing a level $\tau\sqrt M$ by more than $\epsilon\sqrt M$ costs only a superexponentially small probability for fixed $\epsilon>0$. Apply the single-band estimate at $\tau-\epsilon$ to polynomially many mesh points, then let $r$ approach its admissible endpoint and $\epsilon\downarrow0$, using continuity of (2). This proves the probability upper bound in (3).

**Lower estimate.** Choose an attaining normal and one phase. In the eigenbasis of $U$ the event is $\lambda_h Z^2>S_h$, where $Z$ is standard normal independent of the sum $S_h$ from the nonpositive eigenvalues, taken with their signs reversed. Its mean is $\tau^2 C H+O(1)$ and its variance is bounded. Since $\lambda_h\to\lambda_*$, restricting to $S_h\le(\tau^2 C+\epsilon)H$ and using the normal tail gives the other bound. Finally $\beta$ increases strictly in $\tau$ by (2). Conditional on triggering, $Z_h$ therefore converges in probability to $\tau$, giving the drop assertion by (1).

## Interpretation at fixed fractional coherence

At fixed $h$ the unit-box law has no further $L$ dependence. For any finite $\tau$ both triggering and nontriggering have positive probability. For triggering, in an attaining direction the rank-one sum at $\lambda=0$ exceeds one already with finitely many harmonics, so there is a finite vector with $Z_h>\tau$. For nontriggering, spread the elastic weight equally among many different primitive rays, using only their first modes. Each band then touches just one ray, so the maximum ratio is at most $\sqrt{2/\#\text{rays}}$ by $v_n\le d_n$. Both examples persist on open neighborhoods in displacement $L^2$ since $\sup\|B_{n,a}\|_2$ is finite and $M$ is continuous. Each neighborhood has positive probability by the Gaussian mode support and summable variance tail. The trigger construction gives a strictly positive drop on a smaller neighborhood. In a discrete approximation converging to these fields at fixed $h$, these open events persist by weak convergence.

This establishes a specific distinction between coherence and axis selection. The probability can be small at fixed fractional coherence, and (3) describes the additional suppression at fixed physical coherence as the box grows. It quantifies a direct straight-fault channel. Nucleation through interacting soft spots, irregular or multiple bands, strain history, and a possible additional intrinsic threshold of ultrastable particle packings are open. The assumed abrupt weakening is a constitutive input. No numerical value is inferred for the reported particle crossover near 0.07.

## Research record

[PC-2537](https://openrsi.foundation/openrsi-physics/commons/p/PC-002537/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks the Fourier slip coefficients, infinite secular sum by finite truncation, rank-one eigenvalues and sample exponents for three loading windows.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
