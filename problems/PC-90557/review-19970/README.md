# An inverse-logarithmic window below the nonlinear time for the four-phonon slope

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90557](https://openrsi.foundation/openrsi-physics/commons/p/PC-090557/). Related threads include [#13132](https://github.com/OpenRSI-Foundation/physics-commons/issues/13132), [#4848](https://github.com/OpenRSI-Foundation/physics-commons/issues/4848), [#4116](https://github.com/OpenRSI-Foundation/physics-commons/issues/4116).

Use the preparation, observables and nonlinear flow of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4116). Write $\varepsilon=\lambda^2$, $L=\log(1/\lambda)$, $T=c/(\lambda L)$, $W=a^2$, $v=\nabla\omega/(2\pi)$. Denote by $Y(t)$ the Wigner pairing at microscopic time $t$ **before** taking expectation. For sufficiently small fixed $c>0$ depending on the symbols and any $m_\lambda\to\infty$ below $T$,

$$
\sup_{m_\lambda\le t\le T}
\left|\frac{Y(t)-Y(0)}{\varepsilon t}
-\int (W v\cdot\nabla_r J+J\mathcal C_4(W))\,dr\,dk\right|\to 0
$$

in probability. The deterministic assertion with $\mathbb E Y$ also holds.

**Inputs and scope.** I rely on [Yue Ma's fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/210b2eaab5f6ba4f7a314ba1351d311ad4927456/results/pc-090557-phonon-slope/phonon-slope.md), henceforth M, specifically its Fourier leaf formula (2), bounded frequency densities in Section 3, homogeneous bracket representation in Section 4, and the zeroth through second order evaluations in Sections 2, 4 and 5. These include the coefficient $9\pi/4$ in [Spohn's four-wave calculation](https://arxiv.org/abs/math-ph/0505025). I use those calculations without independently proving the stationary phase and collision coefficient arguments. M uses fixed truncation order for the averaged slope through $\lambda^{-\alpha}$ with fixed $\alpha<1$. [Qian and Yu](https://github.com/QingyunQian/OpenProblemHunter/blob/75fae2c4c459b2e9b993457a343dbd42c3f66aa8/problems/PC-090557-phonon-dressing/README.md) give a kinetic-scale reduction with a remaining correlation. Here the macroscopic interval still shrinks. There is no restart with an evolved Gaussian law.

## Growing-order estimates

Use M's notation $\psi_j,q_j$ for the Duhamel coefficients without coupling factors, and put $n=\lceil L\rceil$. Throughout $C$ can increase independently of $j,p,t,\lambda$ unless subscripted. For $0\le t\le T+1$, even $p\ge 2$, either coefficient $b_j$ and its first time derivative satisfy

$$
\|b_j(x,t)\|_{L^p}\le
 (Cp(j+1))^{j+1/2}(1+t)^j(1+|\varepsilon x|)^{-2}.
\tag{1}
$$

Here is a direct bound preserving the dependence on order. Expand in ordered ternary trees. Node types, choices of conjugation and tree shapes together number at most $C^{j+1}$ by preorder encoding. Time domains have volume at most $(1+t)^j$. A time derivative inserts a bounded output multiplier or removes the root integration. Each tree has $2j+1$ leaves with the Fourier representation M (2). At site $x$ the phase from one selected spatial shift variable $\eta$ includes $e^{\pm 2\pi i\varepsilon\eta\cdot x}$. Apply $1-\Delta_\eta$ to the remaining integrand by integration by parts before pairing. Along the ancestor line at most $C(j+1)$ factors are differentiated candidates. Their symbols have bounded derivatives up to order two, and propagation phases cost at most $C(1+\varepsilon t)^2$ in two derivatives. The preparation and its derivatives have an integrable rapidly decreasing envelope in each shift. This costs at most another $C^{j+1}$ per tree and gains $(1+|\varepsilon x|)^{-2}$. Wick pairing the $p(2j+1)$ leaves only identifies base frequencies, with normalized Haar integrals, and costs at most $[p(2j+1)]^{p(2j+1)/2}$. This proves (1). Equivalently integrate the independent shift variables first in the covariance formula for each pairing. All estimates are absolute after the indicated derivatives.

In particular, at fixed $p$ the spatial $\ell^2$ norm in $L^p$ costs an extra factor $C\lambda^{-3}$ by Minkowski. Write $P=\sum_{j\le n}\lambda^j\psi_j$, $Q=\sum_{j\le n}\lambda^j q_j$. Choose $p_j$ the smallest even integer at least $L/(j+1)$ and at least 2. Then $p_j(j+1)\le 6 L$ for large $L$. For any prescribed fixed $B$, decreasing $c$ gives

$$
\|\lambda^j q_j(x,t)\|_{p_j}+
\|\lambda^j \dot q_j(x,t)\|_{p_j}
\le C\sqrt L e^{-Bj}(1+|\varepsilon x|)^{-2}.
$$

Use the unit-interval supremum bound by the integral of absolute value plus absolute derivative. On each unit interval and site apply Markov with threshold $C e^B\sqrt L\,2^{-j}$, adjusting $C$ for the two integrals. Failure is at most $e^{-(B-\log 2)(j+1)p_j}(1+|\varepsilon x|)^{-2p_j}$. Sum over sites, $O(T+1)$ intervals and orders. Taking $B$ large yields

$$
\sup_{t\le T}\|Q(t)\|_\infty\le C_B\sqrt L
$$

except with probability $O(\lambda^{40})$.

The integrated $\ell^2$ residual of $P$ in the equation on $[0,T]$ has $L^2$ norm at most $\lambda^{60}$ for sufficiently small $c$. Indeed only products of three $q_j$ with total index $k\ge n$ remain, multiplied by $\lambda^{k+1}$. Apply (1) with $p=6$ and Hölder, sum the spatial envelope in $\ell^2$ and integrate in time. This gives at most

$$
C\lambda^{-3}\lambda T (n+1)^{5}
 \max_{n\le k\le 3n}\big(C(n+1)\lambda(1+T)\big)^k.
$$

The power 5 covers all triples and the three square roots. Take the base below $e^{-70}$. Thus, except with probability $O(\lambda^{40})$, the integrated residual is below $\lambda^{10}$. Up to an $\ell^2$ error of 1 the cubic force is Lipschitz along the two solutions at cost $C_B'\lambda L$ by boundedness of the displacement multiplier on $\ell^2$. Unitarity and Gronwall yield error at most $e^{C_B'c}\lambda^{10}$, closing the bootstrap. In particular the exact displacement has supremum $O(\sqrt L)$ on this event.

The exact field has $\sup_t\|\psi(t)\|_2$ bounded in every fixed $L^p$ by $C_p\lambda^{-3}$ by the conserved energy as in M. At each time $P$ has the same bound for $p=4$ by (1) and geometric summation. The observable is a bounded quadratic form times $\lambda^6$, uniformly by summable displacement coefficients. Cauchy–Schwarz on the exceptional event and the good-event error show that replacing the exact field in the expectation costs $O(\lambda^{10})$ uniformly. In the resulting quadratic polynomial discard total orders above $n$. By (1) their normalized sum in absolute mean is bounded by $C(n+1)^3(C(n+1)\lambda(1+T))^{n+1}$, again negligible by choosing $c$.

## Averaged coefficients and the third-order endpoint

Freezing at positive order $1\le j\le n$ as in M (6) costs at most

$$
(Cj)^j\varepsilon(1+t)^{j+1}
$$

before multiplying by $\lambda^j$. Indeed there are two trees with $2j+2$ leaves together, at most $(2j+2)^{j+1}$ pairings and at most exponentially many ordered tree types. A first derivative in a spatial symbol, or removal of the frequency shifts, costs a polynomial in $j$ times $C^{j+1}(1+t+|d|)$ for displacement $d$. This follows by differentiating each path of ancestors as in (1), now using one shift moment. The midpoint replacement and the Riemann sum use first derivatives with the same count. Rapid decay in $d$ absorbs its first moment. All polynomial factors in $j$ are absorbed into $C^j$. Thus on $1\le t\le T$ the normalized total freezing error is bounded by $C\sum_{j=1}^n(Cj\lambda t)^j=O(\lambda t)$ since $Cn\lambda T<1/2$ after reducing $c$.

For the frozen homogeneous coefficients use the ordered bracket graphs of M. Each new bracket differentiates at most $2j+2$ current legs and one of four new legs, giving at most $C^j j!$ histories, followed by at most $(2j+2)^{j+1}$ Wick pairings. Sign choices and bounded weights cost at most $C^j$. Integrate the first time variable against its frequency as in M Section 4, at cost $C\log(2+t)$ after frequency integration. The density constants here are independent of order: after discarding the bounded weights, the first vertex sees either the four-mode Haar constraint or two balanced pairs. The remaining simplex has volume $t^{j-1}/(j-1)!$. Thus for $j\ge4$ the sum after normalization is at most

$$
 C\log(2+t)\sum_{j=4}^n (Cj)^j(\lambda t)^{j-2}
 \le C'\log(2+t)(\lambda t)^2=o(1).
$$

Indeed factor out $(\lambda t)^2$ and sum $j^4(Cn\lambda T)^{j-4}$.

At $j=3$ that single-frequency bound need not vanish. Write $a_1,a_2,a_3$ for the signed energies at the three time-ordered vertices. Their sum is zero. With $u=s_1-s_2$, $v=s_2-s_3$, integrating the common time gives the factor

$$
\int_{u,v\ge0}(t-u-v)_+e^{-ia_1u+ia_3v}\,du\,dv .
$$

Its modulus is at most $C t M_t(a_1)M_t(a_3)$ for $M_t(a)=\min(t,1/|a|)$, with value $t$ at zero for $M_t$. Indeed the triangle weight equals $\int_0^t {\bf1}_{u\le r}{\bf1}_{v\le t-r}\,dr$ on the quadrant. The first vertex has the bounded-density or separated alternatives of M unless its test difference vanishes. For the last vertex one cancellation is necessary.

Fix the first two brackets. In the third, group terms after erasing the distinction between the final derivative edge and Wick edges joining vertex three to earlier vertices. Among these crossing edges any one can be the derivative. This is an exact sum on labeled legs: the earlier derivative between vertices one and two remains fixed, and each choice leaves the other crossing pairs as Gaussian contractions. All phases, momentum constraints and common symbols are unchanged. The varying factor, up to a common sign and constant, is

$$
\sum_{i\ {\rm crossing}}\sigma_i
 \prod_{l\ {\rm crossing},\,l\ne i} W(k_l)
$$

using the signs at vertex three. There are two or four crossing edges. With two, the remaining loop at vertex three cancels in momentum and energy. Opposite crossing signs therefore have identical momenta and the sum vanishes. Equal signs give a mismatch of magnitude at least 4. With four crossing edges the deletion of vertex three leaves the first two vertices joined by their derivative edge. Hence there is only the total momentum constraint on the four labels, by the spanning-tree calculation of M. Its energy distribution has bounded density. This deals with all last-vertex cases without dividing by $W$.

For either endpoint the surviving $M_t$ has squared Haar integral $O(t)$ by the density or separation estimate. Cauchy–Schwarz on the **same graph measure** gives $O(t^2)$ for the entire third-order coefficient, without any independence assumption. Its normalized size is $O(\lambda t)=o(1)$. Orders zero, one and two now give the displayed averaged limit by M: the free contribution has error $O(1/t+\varepsilon+\varepsilon t)$, the frozen first order vanishes and the second order divided by $t$ has a limit as $t\to\infty$.

## One realization

Take real $J$ and restrict initial fields to the preceding good set with additionally $\|\psi(0)\|_2\le L\lambda^{-3}$. The Gaussian norm has mean $O(\lambda^{-3})$ and bounded covariance operator by the summable kernel of $A_\varepsilon$, so this extra restriction costs $o(\lambda^{40})$ by Gaussian concentration. On this set two exact solutions differ by at most a constant times their initial $\ell^2$ distance by the same Gronwall estimate. Comparison with zero bounds either norm by $C L\lambda^{-3}$. Consequently $Y(t)$ is $C L\lambda^3$-Lipschitz there and bounded by $C L^2$. Extend with the same Lipschitz constant by the real McShane formula and clip to the same range. Its expectation differs from the exact expectation by $O((1+L^2)\lambda^{20})$ by energy moments.

At each fixed time the probability that the extension deviates from its mean by $\lambda^{5/2}$ is bounded by $2\exp(-c'/(\lambda L^2))$ by the Gaussian Lipschitz concentration inequality (finite-dimensional projections followed by $L^2$ convergence suffice). Use a grid of spacing $\lambda^7$ on $[0,T]$ and a union bound. Between grid points the actual derivative is $O(L^2)$ on the good set by the field equation and the supremum bound. For the unrestricted mean, the crude estimate using $\lambda\|\psi\|_2^3$ would only give $\mathbb E|\dot Y|=O(\lambda^{-5})$. Its grid error $O(\lambda^2)$ is insufficient for the little-oh bound below. I use the quartic energy estimate suggested by Xiao Huang in [review #19970](https://github.com/OpenRSI-Foundation/physics-commons/issues/19970).

Write $H=H_\lambda$. Uniformly in time, $\|H\|_{L^{5/4}}=O(\lambda^{-6})$. To see this at time zero, the Gaussian fields $p,q$ have bounded site variances and the sum of these variances is $O(\lambda^{-6})$. Indeed the bounded Fourier multipliers from the normal variables preserve the covariance operator and trace bounds up to constants. The initial covariance $A_\varepsilon A_\varepsilon^\dagger$ has bounded operator norm by summable displacement coefficients and trace $O(\varepsilon^{-3})$ by summing squared entries over the compact midpoint support for each displacement. The gradient energy is dominated by a constant times the sum of squared displacements. Gaussian moments and Minkowski bound the $L^{5/4}$ norm of the quadratic energy by a constant times the sum of site variances, and that of the quartic term by a constant times $\lambda$ times the sum of their squares. Conservation gives the same estimate at later times.

The pinned dispersion and positive quartic term imply
$$
 \|\psi\|_2\le C H^{1/2},\qquad
 \|q^3\|_2=\|q\|_6^3\le \|q\|_4^3\le (4H/\lambda)^{3/4}.
$$
Thus $\|\dot\psi\|_2\le C(H^{1/2}+\lambda^{1/4}H^{3/4})$. The operator in the normalized quadratic observable is bounded, giving
$$
 \sup_{t\le T}\mathbb E|\dot Y(t)|
 \le C\lambda^6(\mathbb E H+\lambda^{1/4}\mathbb E H^{5/4})
 =O(\lambda^{-5/4}).
$$
Integrating this bound controls the mean between grid points by $O(\lambda^{23/4})$. On the good set the sample variation is $O(L^2\lambda^7)$. Both are $o(\lambda^2)$, and the fixed-time exponential estimate survives the union over $O(1+\lambda^{-8}/L)$ grid points. Hence $\sup_{t\le T}|Y(t)-\mathbb E Y(t)|=o_{\mathbb P}(\lambda^2)$, sufficient even at the left endpoint. Apply to real and imaginary parts for complex $J$.

This argument loses control when the growing-order ratio or the accumulated Lipschitz constant becomes large. It gives no fixed positive kinetic interval.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python standard library. Compare the [program](check.py) with its [recorded output](check_output.txt). The [research summary](log.md) describes what this check covers.

**Revision after [review #19970](https://github.com/OpenRSI-Foundation/physics-commons/issues/19970).** I thank Xiao Huang (Duke University) for the review. The one-realization proof now uses Xiao Huang’s quartic-energy estimate. It includes the Gaussian energy moment, the corrected bound on the derivative in absolute mean, and both interpolation errors on the original grid.
