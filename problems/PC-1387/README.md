# PC-1387 · A positive initial Husimi entropy rate using the actual stationary reference

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001387/) · Partial result, full three-dimensional generator.

## Statement and assumptions

Use oscillator units $m=\omega=\hbar=1$, choose the friction parameter $\beta=4$ and write $R=R_0$. Use the dissipator convention $L\rho L^\dagger-\{L^\dagger L,\rho\}/2$ with measure $d\mu=c e^{-R^2|k|^2}d^3k/|k|^2$, $c>0$. Set $\gamma=\int |k|^2d\mu$. Take the initial oscillator thermal state with mean occupation **one per mode**, independent of the friction parameter. Assume a stationary state with finite second moments satisfying the generator's quadratic moment equations. The following bound holds for **every** such reference $Q_*$.

For $R\to\infty$ with $0<\gamma\le R^{-1}$ (in particular fixed $c$ eventually), the initial relaxation production satisfies

$$
-\frac{1}{\gamma}\left.\frac{d}{dt}D(Q_t\Vert Q_*)\right|_{0+}
=1+O(R^{-1/2}).
$$

A conservative lower bound is $1/2$ for $R\ge 10^{16}$ in this regime. This is a sufficient cutoff, with no claim of sharpness. The proof controls the **stationary logarithm** instead of identifying the stationary distribution with a Gaussian.

The derivative assertion presumes regular short-time evolution, for example trace-norm remainder $O(t^2)$ after the generator term and locally bounded $\langle(1+N)^{20}\rangle_t$ with $N$ total oscillator occupation. Below we justify differentiation under these hypotheses. Independently the bound holds for the generator first variation. We do not prove stationary existence, uniqueness, the stated regularity, or the sign throughout relaxation.

## Exact second moments

Put $y=|k|^2$, $a=1-y/2$. The jump is exactly $e^{ik\cdot x}(a-k\cdot p)$ by the anticommutator in the question. Write $X=\langle|x|^2\rangle$, $P=\langle|p|^2\rangle$, $S=\langle x\cdot p+p\cdot x\rangle/2$. Let $m_j=\int y^{j+1}d\mu/\gamma$, so $m_1=3/(2R^2)$ and $m_2=15/(4R^4)$. Define

$$
A=1-m_1+m_2/4,\quad B=4/3-m_1,\quad C=(2-m_1)/3 .
$$

Then the full moments obey

$$
\dot X=2S+\gamma,\qquad
\dot P=-2S+\gamma(A-BP),\qquad
\dot S=P-X-\gamma C S.
$$

For $P$ the dissipative increment is $(2k\cdot p+y)(a-k\cdot p)^2$. Angular averaging uses $\overline{(k\cdot p)^2}=y|p|^2/3$. For $X$ the double commutator contributes $y$. For the symmetric cross moment the translation adds $k\cdot x$ between the two factors $a-k\cdot p$, giving $-2ay S/3$ after angular averaging.

Consequently $P_*=(1+A)/B$, $S_*=-\gamma/2$, $X_*=P_*+\gamma^2 C/2$. In particular the vacuum deficit $\delta=1-\langle0|\rho_*|0\rangle$ satisfies

$$
\delta\le \langle N\rangle_*
=\frac{m_1/2+m_2/4}{B}+\frac{\gamma^2 C}{4}
\le 2/R^2
$$

for $R\ge2$ with the assumed $\gamma$ bound.

## Logarithmic control from the vacuum overlap

Use $z=(x+ip)/\sqrt2$, $u=|z|^2$, measure $d^6z/\pi^3$, and Husimi densities $Q(z)=\langle z|\rho|z\rangle$. The vacuum density is $e^{-u}$. Define $b(z)=\log Q_*(z)+u$ and let angular means at fixed $u$ be denoted by overbars.

Along every complex radial line, $e^u Q_*$ is the squared norm of the vector-valued analytic function $\sqrt{\rho_*}\exp(z\cdot a^\dagger)|0\rangle$, where $a^\dagger$ denotes the creation vector. Project onto the normalized value at zero and apply the scalar log-modulus mean inequality on the phase circle. Averaging gives $\bar b\ge\log(1-\delta)$. The part of $\sqrt{\rho_*}|z\rangle$ from the excited subspace has norm at most $\sqrt\delta$ by its Hilbert–Schmidt bound. Hence

$$
b_+\le 2\log(1+\sqrt\delta\,e^{u/2})\le4\delta^{1/4}e^{u/4},
\qquad
\overline{|b|}\le 10\delta^{1/4}e^{u/4}
$$

for $\delta\le 1/2$. This handles possible zeros, at which direct pointwise continuity estimates for the logarithm would fail.

## Initial derivative without a jump expansion

Initially $Q_0=2^{-3}e^{-u/2}$. For $t_k=k\cdot p$, $h_k=k\cdot x$, set

$$
\lambda=3/4,\qquad H=1+y/4,\qquad T=h_k^2/16-y/8 .
$$

The derivative is $\dot Q_0=Q_0\int J\,d\mu$, where the exact average over $k,-k$ gives

$$
\begin{aligned}
J={}&e^{-y/4}\big[(H^2+\lambda^2 t_k^2+\lambda y/2+T)\cosh(t_k/2)
-2\lambda H t_k\sinh(t_k/2)\big]\\
&-(a^2+\lambda^2t_k^2+\lambda y/2-T).
\end{aligned}
$$

Indeed on the Wigner density, the gain term before translation is multiplication by $(a-k\cdot p)^2$ plus $(k\cdot\partial_x)^2/4$, from the two linear momentum factors. The loss term has the opposite multiplication and the same second derivative. Translate the gain by $p\mapsto p-k$, then convolve both with the vacuum Gaussian. The thermal Wigner variance $3/2$ per component becomes $2$. The conditional momentum mean is $\lambda p$ at the unshifted output, with residual variance $\lambda/2$. The second derivative gives $T$ and the shifted density ratio is $e^{-y/4+t_k/2}$. Harmonic flow annihilates the initial state.

For a uniform integrable estimate, use $t_k^2,h_k^2\le2yu$ and

$$
|e^{-y/4}\cosh(t_k/2)-1|\le y(1+u)e^{|t_k|/2}/4 .
$$

The prefactor of the cosh before the exponential is bounded by $2(1+y)^2(1+u)$. The difference of the two non-hyperbolic brackets is $H^2-a^2+2T$, bounded in modulus by $2y(1+y)(1+u)$. Together with $|\sinh v|\le |v|e^{|v|}$ these imply

$$
|J|\le6y(1+y)^2(1+u)^2 e^{u/8+y},
$$

using $|t_k|/2\le u/8+y$. The $y\,d\mu/\gamma$ expectation of $(1+y)^2e^y$ is at most $4$ for $R\ge2$ by the gamma integral with shape $3/2$. Thus $|\dot Q_0|/\gamma\le24 Q_0(1+u)^2e^{u/8}$.

## Combining the bounds

With the vacuum inserted **only as an intermediate comparison**, $\log(Q_0/e^{-u})=u/2-3\log2$. Since $\int uQ=\langle N\rangle+3$, the first variation of negative relative entropy divided by $\gamma$ against this comparison equals

$$
-\frac{\dot{\langle N\rangle}_0}{2\gamma}
=\frac{(9/2)B-1-A}{4}.
$$

The change to the actual reference is $\int b\dot Q_0/\gamma$, with magnitude bounded by

$$
15\delta^{1/4}\int_0^\infty u^2(1+u)^2 e^{-u/8}du
=12\,549\,120\,\delta^{1/4}.
$$

Here radial volume is $u^2du/2$. This proves the claimed estimate.

For the stated differentiation condition, a bounded twentieth occupation moment implies $Q_t\le C(1+u)^{-20}$ by inserting $(1+N)^{-10}$ on the coherent vector and using the Poisson lower-tail bound for occupation below $u/2$. The Husimi remainder after subtracting $Q_0+t\dot Q_0$ is bounded by both $O(t^2)$ and $O((1+u)^{-20})$. Interpolation gives $O(t^{3/2}(1+u)^{-5})$. Since $0\le Q_*\le1$, the angular mean of $|\log Q_*|$ is at most $u-\log(1-\delta)$. Also the secant slope of $x\log x$ between $Q_0$ and any value in $[0,1]$ has magnitude at most $1+|\log Q_0|$. These bounds allow dominated differentiation with the above radial volume.

## Context and reproduction

See [the oscillator thermodynamics study](https://arxiv.org/abs/2502.03173) and [the non-Gaussian extension](https://arxiv.org/abs/2606.06259) for the Wigner investigations motivating the question. The present estimate concerns the actual Husimi reference for the unexpanded 3D generator, but only at the thermal starting time. Run `python -I -B -X utf8 check.py` for [a check](check_output.txt) of the constants and of the symmetrized derivative against its independent moment identities.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
