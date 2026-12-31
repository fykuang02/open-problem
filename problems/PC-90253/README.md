# Absolute continuity and a singular-mass bound for optimal phase priors in the qubit cap dual

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90253](https://openrsi.foundation/openrsi-physics/commons/p/PC-090253/). Related threads include [#2530](https://github.com/OpenRSI-Foundation/physics-commons/issues/2530) · [#2647](https://github.com/OpenRSI-Foundation/physics-commons/issues/2647) · [#2901](https://github.com/OpenRSI-Foundation/physics-commons/issues/2901).

The duality and limiting test analysis are from [the phase-dual proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4e7a6df559e584b6e6ae2099346cb422060def55/problems/PC-090253-collective-qubit-cap-prefactor/proof.md), with the other characterization in [the earlier proof](https://github.com/bochencs/pc90253-collective-qubit-cap-testing-prefactor/blob/5fddc084e295c9a9b9af90343e9012f5926b24c3/PROOF.md). Here I analyze the measure variable of #2901. The following removal identity is independent of the proof of convergence of the tests.

## Functional and statement

Write $z=e^{-i\phi}$, $r=\sqrt{19}$, $c_0=\sqrt{2/\pi}$. For a finite positive measure $\mu$ put
$$
\Phi_\mu(\lambda)=\inf_v\left(C(v)+\frac{c_0}{\lambda}\int|F_v|^2d\mu\right),\quad
F_v=\sum_{m\in\mathbb Z}v_m r^m z^m ,
$$
$$
 C(v)=\sum_{m<0}(1-v_m)^2+\sum_{m\ge0}(v_m^2-2v_m).
$$
Here $\lambda>0$, $v$ is real, $v-\mathbf1_{m<0}\in\ell^2$ and $\sum_{m\ge0}|v_m|r^m<\infty$. Thus $F_v$ is absolutely and uniformly convergent. The same infimum results by keeping only finite perturbations of the step, by truncation.

**Removal identity.** For the Lebesgue decomposition $\mu=\nu+\sigma$ relative to normalized Haar measure $m_0$, with $\nu\ll m_0$ and $\sigma\perp m_0$,
$$
\Phi_\mu(\lambda)=\Phi_\nu(\lambda).
$$
The inequality from left to right with $\ge$ follows from positivity. For the converse one must cancel a whole Laurent series on the singular set without paying a nonvanishing coefficient cost.

## Polynomial construction

Choose symmetric compact null sets $K_j$ with $\sigma(\mathbb T\setminus K_j)<1/j$, by compact approximation inside a null carrier and reflection. Choose even continuous functions between 0 and $j$ equal to $j$ there and supported on symmetric open neighborhoods of Haar measure at most $j^{-2}$. Convolution with a sufficiently long Fejér kernel gives nonnegative even trigonometric polynomials $u_j$ within $1/j$ uniformly, of mean at most $1/j$. Here uniform approximation follows from uniform continuity and vanishing kernel mass outside each fixed neighborhood of zero.

Write $H_j=\widehat u_j(0)+2\sum_{k>0}\widehat u_j(k)z^k$, with real coefficients and real part $u_j$ on the circle. Then $g_j=1-\exp(-H_j)$ is bounded by two there, approaches one uniformly on $K_j$, and
$$
\|g_j\|_{L^2(m_0)}^2\le 2-2e^{-H_j(0)}\le 2/j
$$
by the mean value identity. Approximate each $g_j$ uniformly on the closed disk to within $1/j$ by a real-coefficient Taylor polynomial $P_j$. Consequently $P_j\to1$ in $L^2(\sigma)$, and $P_j\to0$ in $L^2(\nu)$ by boundedness and truncation of the integrable density.

Fix $v$ and first fix a finite Laurent truncation $Q$ of $F_v$. Delete the strictly negative modes of $P_jQ$ to get an ordinary polynomial $A_j$. There are only finitely many such modes, bounded in number independently of $j$. Their coefficients tend to zero by the Haar norm bound. Thus $A_j\to Q$ in $L^2(\sigma)$ and $A_j\to0$ in $L^2(\nu)$, while $\|A_j\|_{L^2(m_0)}\to0$. Subtract $r^{-k}[z^k]A_j$ from $v_k$ for $k\ge0$ only. These finite edits have $\ell^1$ norm at most $(1-r^{-2})^{-1/2}\|A_j\|_{L^2(m_0)}$ by Parseval. Hence the change to $C$ tends to zero, and $F_v$ changes to $F_v-A_j$. Taking $j\to\infty$ leaves a singular penalty proportional to $\int|F_v-Q|^2d\sigma$. Now let the truncation length tend to infinity and take the infimum over $v$. This proves removal even for an infimum of $-\infty$.

## Consequences for the dual

Use the nonnegative weights $p_k$ of #2901 summing to one, positive $\gamma_k$, and its functional
$$
 D(\mu,\tau)=\tau c_0\left(\tfrac12+\sum_k p_k\Phi_\mu(\tau\gamma_k)\right).
$$
For probability measures and $\tau>0$ let its supremum be $L$, finite, positive and attained by the theorem there. If $b=\nu(\mathbb T)>0$, removal and rescaling give the exact identity
$$
 D(\mu,\tau)=b D(\nu/b,\tau/b)\le bL .
$$
For $b=0$, $\Phi_0=-\infty$ by setting $v=1$ through an arbitrarily long nonnegative prefix and zero thereafter. Hence $D\ge(1-\epsilon)L$ forces $\sigma(\mathbb T)\le\epsilon$, in particular every maximizing measure is absolutely continuous. This does not imply any uniform bound on densities or on the number of atoms needed for a **finite** truncation.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
