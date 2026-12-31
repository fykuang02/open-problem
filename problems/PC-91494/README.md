# Joint moderate deviations of conductance and the mass profile

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91494](https://openrsi.foundation/openrsi-physics/commons/p/PC-091494/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This is a research note for expert review.

Let $L=\sqrt n$, $a=L^{1/4}$ and let $W_n$ interpolate the partial sums $\sum_{j\le k}\xi_j/(La)$ at times $k/n$. Under the inputs below, $(Z_n/a,W_n)$ satisfies a large deviation principle in $\mathbb R\times C[0,1]$ with uniform path norm, speed $a^2=n^{1/4}$ and good rate
$$
 I(z,w)=\frac12 z^2+\frac12\int_0^1 |w'(t)|^2\,dt
$$
for absolutely continuous $w$ starting at zero with $w'\in L^2$, and infinity otherwise. Thus, for example, conditionally on $Z_n\ge a$, the logarithm of the probability of $\|W_n\|_\infty\ge b$ divided by $a^2$ tends to $-b^2/2$ for each fixed $b>0$. A large conductance excursion has no leading exponential discount for a concurrent macroscopic mass bias at this scale.

## Imported results

[Zhang and Cui, #14263](https://github.com/OpenRSI-Foundation/physics-commons/issues/14263), [§15, (20)](https://github.com/DelicateNorman/random-chain-conductance/blob/74529444b78bcfe46c5908289c10a5bab539a60d/proof.md), supply the positive finite variance limit. [Xie, #15396](https://github.com/OpenRSI-Foundation/physics-commons/issues/15396) obtains the scalar upper-tail result in the question. I rely on [Xie's proof, (2), (3), (8), (11)–(14), (18)](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91494/submission/proof.md), including its controlled approximation and variance concentration. These are dependencies of the theorem here, not independently verified asymptotic inputs.

Explicitly, write $S=LG_n$ and $V_n=L\operatorname{Var}_P S\to V\in(0,\infty)$ under the fair law $P$. Under any law $Q$ with predictable sign means $u_j$ satisfying $\sum u_j^2\le K a^2$ pathwise for fixed $K$, the cited representation gives predictable coefficients $c_j$ with
$$ S-E_P S=\sum c_j u_j+o_Q(a/\sqrt L),\quad
 L\sum c_j^2\to V,\qquad \max |c_j|\le P_\ell/L . $$
Here and below random limits are in probability and $P_\ell$ denotes a possibly changing polynomial in $\log L$. The coefficients may depend on the controls up through the past and are generated recursively as in (18). All frequencies use the same signs.

## Vanishing cross term

The key additional bound is
$$ \max_{k\le n}\left|\sum_{j\le k} c_j\right|=o_Q(\sqrt L). \tag{A} $$
It requires cancellation over **sites**. A norm bound alone would allow order $\sqrt L$.

In Xie's (18), $c_j$ is $1/L$ times an integral over $0\le x\le R=\sqrt{A\log L}$, with bounded deterministic weight and a prefix activity indicator. The integrand apart from these factors is a sum over $m=\pm1$ of
$$
 e^{2imx(j-1)/L}D_j,\qquad
 D_j=\exp\left(\frac{imx}{2L}\sum_{i<j}\xi_i\right)
 g_m((j-1)/n,y_{j-1}).
$$
Here $g_m$ are the first harmonic coefficients in (11) and $y$ the rotated disk state. Use the underlying unstopped states until the prefix ends. For fixed $x$, $|D_j|\le P_\ell$ and
$$
 D_{j+1}-D_j=\xi_j U_j+E_j,\qquad |U_j|\le P_\ell/L,\qquad
 |E_j|\le P_\ell/L^2
$$
with predictable $U_j$. Indeed expand the rotation and the exact step pullback in §3 of the cited proof to first order. Each first-order term costs $O(x/L)$ times a field derivative or a value, each second-order term $O(x^2/L^2)$ times values and derivatives through order two, and the time step costs $1/n$. The bounded field and time derivatives in (12) apply to each harmonic by Fourier extraction and the same product rule. This uses no bound on unweighted Euclidean derivatives near the disk boundary.

For any deterministic unit complex multipliers, the expected maximal partial sum of the modulated increments is at most $P_\ell(1+a)$. Indeed the centered part with $\xi_j-u_j$ costs $O(P_\ell\sqrt n/L)$ by the martingale maximal inequality. The mean part costs $P_\ell\sqrt{nK}a/L$ by Cauchy, and the errors sum absolutely. Abel summation against the geometric phase therefore bounds the expected maximal modulated sum of $D_j$ by $P_\ell(1+a)L/x$ for $x>0$ (the partial geometric sum is the difference of a constant and a unit phase divided by $1-e^{2imx/L}$). Taking a prefix cannot enlarge the maximum. Use the trivial $nP_\ell$ bound below $1/L$. Integrating and dividing by $L$ proves (A), even in first mean, since $P_\ell(1+a)=o(\sqrt L)$ after absorbing a logarithm.

## Finite observations

Take any fixed partition of $[0,1]$ with lengths $\Delta_i>0$. Use as observations the first coordinate and the path increments divided by $\sqrt{\Delta_i}$. Up to deterministic errors tending to zero, take increments between rounded-down sites. Form a matrix $D$ with rows
$$
 (\sqrt{L/V_n}\,c_j)_j,\qquad
 \left(\frac{\mathbf1_{j\ {\rm in\ block}\ i}}{L\sqrt{\Delta_i}}\right)_j.
$$
Then the observation vector $Y$ equals $Du/a+o_Q(1)$. Indeed the centered sign sums in the increments have variance $O(a^{-2})$ after normalization by martingale orthogonality. By (A) and the imported concentration, $DD^t\to I$ in $Q$-probability. The largest entry of $aD$ tends to zero deterministically.

For a closed set with squared distance $b>0$ from zero take any $0<K<b$. Under $P$ conditioned on the event, truncate its predictable means to zero permanently before exceeding $Ka^2$. Histories until this switch have the same probabilities. Under the truncated law the event has vanishing probability by the operator norm bound from $DD^t\to I$. Hence the untruncated conditional law exceeds the budget with probability tending to one, along lengths where the event has positive probability. By the entropy chain rule its entropy relative to $P$ is at least $(1-o(1))Ka^2/2$, since the sign entropy cost at mean $u$ is at least $u^2/2$. This gives the upper bound on letting $K\uparrow b$. Distance zero is trivial.

For any target $y$ in an open set use $u_j=a(D^ty)_j$ generated predictably, switching off before exceeding $Ka^2$ for $K>|y|^2$. The switch has vanishing probability since even the proposed sum of squares using the full realized matrix is $a^2(|y|^2+o_Q(1))$. Thus $Y\to y$ and the entropy is at most $(1+o(1))Ka^2/2$ by the quadratic expansion of sign entropy at zero. Applying the binary entropy inequality to the open event and letting $K\downarrow|y|^2$ proves its lower bound. This proves the finite-dimensional principle.

## Uniform topology

Let $P_m w$ interpolate $w$ on the mesh of $m$ equal intervals, with $m$ dyadic. For fixed $m,\epsilon>0$, maximal Azuma on each sign block and a union bound give
$$ \limsup_n a^{-2}\log P(\|W_n-P_m W_n\|_\infty>\epsilon)
 \le -c\epsilon^2 m $$
for a universal $c>0$. Indeed the interpolation error is at most twice the maximum change from the left endpoint, with rounding error at most $4/(La)$. The finite-dimensional rate of the interpolated pair is precisely $I$ restricted to that polygonal space.

For a closed set apply the polygonal upper bound to its closed $\epsilon$-neighborhood plus this error. First let $m$ increase, bounding the restricted infimum below by the unrestricted one on that neighborhood. Then let $\epsilon$ decrease. Sublevel sets of $I$ are compact by the square-root modulus from Cauchy and weak compactness of bounded derivative balls, so the infima converge to the required one. For an open set take a finite-rate point and an interior ball about it. For large $m$ its interpolant lies within a quarter radius and has no greater rate by Cauchy. Use the polygonal lower bound in a half-radius ball and subtract the error at a quarter radius, taking $m$ large enough that its exponential cost strictly exceeds the target rate. This proves the asserted principle. The conditional example follows by minimizing over $z\ge1$ and $\|w\|_\infty\ge b$ and approximating the minimizer $(1,bt)$ by strict inequalities.

The statement concerns exponential rates. It gives no prefactor or finite-length accuracy estimate. The script only tests matrix normalization and the summation identity used for (A).

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
