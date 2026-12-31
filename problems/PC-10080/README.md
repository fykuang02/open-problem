# How often do both components grow during a quantum Euler cascade?

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-10080](https://openrsi.foundation/openrsi-physics/commons/p/PC-010080/). Related threads include [#7721](https://github.com/OpenRSI-Foundation/physics-commons/issues/7721).

This note concerns part (c) in the near-plane regime. I use the splitting and the terminal free evolution in [Qian, #7721](https://github.com/QingyunQian/OpenProblemHunter/blob/ee7b9a39d70cd18c7e564c6e4cce70d08e5b6040/problems/PC-010080-result/proof.md). That proof gives an instant of joint growth. Here a time-distribution estimate gives joint inflation at almost all times in a shrinking window.

## Assumptions

Use normalized torus measure, $s>1$, fixed $m>0$, $0<\varepsilon\le1$ and the equation
$$
 i u_t=-(\varepsilon/2)\Delta u+\varepsilon^{-1}|u|^2u.
$$
Work in the Galilean frame of a fixed integral carrier. Assume along a sequence of smooth solutions on $[0,T]$ that the distance in Fourier $\ell^1$ from the orbit of constants $\sqrt m\,e^{i\theta}$ is at most $\delta\to0$, uniformly in time. Assume
$M=\|u(T)\|_{H^s}\to\infty$ and $\|u(0)\|_{H^s}=o(M)$.
These are the cascade inputs, in the spirit of [Giuliani and Scandone](https://arxiv.org/abs/2410.21080). We do not require any specific construction or deduce the Wiener hypothesis just from the density.

Let $b\to0$ with $bM^{2/s}\to\infty$, for example $M^{-1/s}$. The full interval $[T-b,T]$ is available eventually since the uniform Wiener bound and the cubic tame estimate imply $\|u(T)\|_{H^s}\le e^{CT}\|u(0)\|_{H^s}$. Write $E_b$ and $P_b$ for uniform averaging and probability on this terminal window.

## Statement

For $\rho=|u|^2$, $v=\varepsilon\nabla\arg u$, $\Lambda=\sqrt\rho\,v$, consider
$$
 (X_1,X_2,Y_1,Y_2)=M^{-2}\left(
 \frac{\|\rho\|_{H^s}^2}{4m},\ \|\sqrt\rho\|_{H^s}^2,\
 \frac{m\|v\|_{H^{s-1}}^2}{\varepsilon^2},\
 \frac{\|\Lambda\|_{H^{s-1}}^2}{\varepsilon^2}\right).
$$
Then $X_i+Y_j=1+o(1)$ uniformly, and for every continuous convex function on the real line,
$$
 \limsup E_b\Phi(X_i-Y_j)
 \ \le\ \frac{1}{2\pi}\int_0^{2\pi}\Phi(\cos\theta)\,d\theta .
$$
In particular each mean tends to $1/2$, and the limiting upper second moment of any such imbalance is at most $1/2$.

## Reduction to a cosine mixture

Apply a fixed phase rotation at $T$ so the carrier there is $\sqrt m$. With $\tau=T-t$, use $g(\tau)=e^{-i\varepsilon\tau\Delta/2}u(T)-\sqrt m$. The free group is isometric in both norms. Duhamel and the backward cubic estimate on this short interval give
$$
 \|u(T-\tau)-\sqrt m-g(\tau)\|_{H^s}=O(bM),\qquad
 \|u(T-\tau)-\sqrt m\|_{\ell^1_{\rm Fourier}}=O(\delta+b).
$$
The leading perturbations in the four fields are
$2\sqrt m\Re g,\Re g,\varepsilon m^{-1/2}\nabla\Im g,\varepsilon\nabla\Im g$
up to $O((\delta+b)M+1)$ in the indicated norms, allowing for constant terms. Indeed the analytic expansions of modulus, argument and $\bar u/|u|$ converge for small Wiener radius. In each term of order at least two place the derivative and all remaining weights on a largest frequency in the convolution bound, costing only a polynomial in the order, and place the other factors in Fourier $\ell^1$. For the last field use $\varepsilon\Im((\bar u/|u|)\nabla u)$. Returning to the original frame adds a constant to velocity and its product with $\sqrt\rho$ to $\Lambda$. The latter costs $O(M^{1-1/s})$ by interpolation with bounded $L^2$. Also $\|\nabla f\|_{H^{s-1}}^2=\|f\|_{H^s}^2-\|f\|_{H^{s-1}}^2$, with the subtracted term $O(M^{2-2/s})$ for the free components.

Consequently $X_i=(1+F)/2+O(e)$ and $Y_j=(1-F)/2+O(e)$, $e=\delta+b+M^{-1/s}$, where with $a_j=\widehat u_j(T)$,
$$
 F(\tau)=\Re\sum_{j\ne0}c_j e^{i\varepsilon |j|^2\tau},
 \qquad c_j=M^{-2}\langle j\rangle^{2s}a_j a_{-j}.
$$
The constant mode costs $O(M^{-2})$ here. By Cauchy–Schwarz $\sum|c_j|\le1$. Add the unused mass at zero. Jensen bounds $\Phi(F)$ by the corresponding mixture of $\Phi$ evaluated on phase-shifted cosines and at zero. The latter value is at most the arcsine mean. For each cosine a partial period costs at most $4\pi\|\Phi\|_{\infty,[-1,1]}/(b\varepsilon |j|^2)$ in the average. The total error is $O_\Phi(b^{-1}M^{-2/s})$, since
$$
 \sum_{j\ne0}|c_j|/|j|^2
 \le 2 M^{-2}\|u(T)\|_{H^{s-1}}^2=O(M^{-2/s}).
$$
Uniform continuity on a compact interval handles the field errors. This proves the assertion, with an additional $O_\Phi(e)$ error for locally Lipschitz tests.

## Joint inflation

If any of the four entries is at most $\alpha$ with $0<\alpha<1/4$, then $|F|\ge1-2\alpha-o(1)$. Test the mixture with $(|F|-1+4\alpha)_+$. The bad fraction satisfies
$$
 \limsup P_b(\min(X_1,X_2,Y_1,Y_2)\le\alpha)
 \le 2\,\Pr(|\cos\theta|\ge1-4\alpha)
 =\tfrac4\pi\arccos(1-4\alpha).
$$
The bound vanishes as $\alpha\downarrow0$, so any threshold tending to zero gives a vanishing bad fraction. The initial full norms in both conventions are $O(1+\|u(0)\|_{H^s})=o(M)$ by the same tame estimates. This proves simultaneous growth beyond any fixed multiple of the respective full initial norms on a fraction tending to one. Exceptional endpoints are compatible with this statement.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
