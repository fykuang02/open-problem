# Exact logarithmic energy tails and a local pressure formula for signed Potts tests

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14850](https://openrsi.foundation/openrsi-physics/commons/p/PC-014850/). Related threads include [#10460](https://github.com/OpenRSI-Foundation/physics-commons/issues/10460).

I take the scaling-limit results and inputs of [Jacob Damböck, #10460](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/README.md) as hypotheses, including its preprint dependencies. Use the **full-plane** energy $\mathcal E$ normalized as in its [energy note](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/energy.md). At $q=4$ put $\iota=1/2$. The same deduction holds at $q=3$, $\iota=4/5$, under its **full** [Section 4 hypotheses](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/critical.md). The three-state subsequence theorem alone is insufficient.

Let $p=2/(2-\iota)$, $p'=2/\iota$. There is a common constant $0<P_q<\infty$ such that for every compactly supported bounded real Riemann-integrable test $f$,
$$
 \lim_{t\to+\infty}t^{-p}\log\mathbb E e^{t\mathcal E(f)}
 =P_q\int |f|^p =:A_f. \tag{1}
$$
For $A_f>0$,
$$
 \lim_{u\to\infty}u^{-p'}\log\Pr(\pm\mathcal E(f)\ge u)
 =-(p-1)p^{-p'}A_f^{-1/(p-1)} . \tag{2}
$$
The two tails thus have power four for the four-state energy and power $5/2$ under the stronger three-state assumptions. This also excludes a Gaussian law. The same formulas hold for bounded real Riemann-integrable tests on the **closed free square**, including the total energy. Integrate over that square in (1).

The thermodynamic-pressure route to a tail law has a precedent in [Camia, Garban and Newman for Ising magnetization](https://arxiv.org/abs/1307.3926). Here I use centered FK **bonds**, including signed, spatially varying thermal couplings. The argument adds large-parameter control and local additivity to all-real exponential integrability.

## Inputs and a volume bound

In the plane use the lattice centered field
$$
 X_n(f)=(2c_n)^{-1}\sum_e f(z_e)(\omega_e-\mathbb E\omega_e),
 \qquad c_n=n^2\Delta(n),
$$
where $1/n$ is the mesh and $\Delta$ the critical wired-minus-free bond response. By #10460 the limit agrees with that obtained after replacing each centered bond by $p_c$ times the centered equal-spin indicator. We use exponential uniform integrability at each fixed bounded support and amplitude, and $\Delta(\lfloor sn\rfloor)/\Delta(n)\to s^{-\iota}$ for fixed $s>0$. Indicator squares and Riemann-integrable weights follow by approximation. Indeed the planar two-point estimate (17) there bounds the normalized absolute covariance sum over a fixed physical box for a fixed first edge, including its factor $1/(2c_n)$ twice, by $C/n^2$. This follows by summing shells with exponent $2a<2$, $\iota<a<1$. Thus squared errors for uniformly bounded approximations are controlled by their discrete mean absolute error times a box constant. The same argument applies in the interior of a free square. To approximate up to its boundary, the integrable two-variable majorant following (17) in #10460 makes the contribution of shrinking boundary layers negligible in second moment, uniformly in the limit. Exponential moments pass by uniform integrability.

Translation invariance and the normalization ratio imply
$\mathcal E(f(\cdot/s))\stackrel{\rm law}=s^{2-\iota}\mathcal E(f)$ in the plane, first for continuous weights by changing lattice resolution, then by approximation. Also $\mathcal E(f)$ and $-\mathcal E(f)$ have the same law. Indeed critical FK duality in the plane interchanges open and closed bonds on a translated grid, keeping their midpoints. The critical full-plane law is unique in this range, as in the critical inputs of #10460. The vanishing translation is harmless by the approximation estimate. This uses both orientations.

For any measurable region $U$ with bounded closure and area-zero boundary, and Riemann-integrable $g$ supported there with $|g|\le M$, we have
$$
 0\le\log\mathbb E e^{\mathcal E(g)}\le C_M |U| . \tag{3}
$$
Crucially $C_M$ does not depend on the diameter of $U$. To see this use the local argument of [#10460, tilt Section 1](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/tilt.md). Under inhomogeneous FK log-odds shifts $\theta g_e/(2c_n)$, $0\le\theta\le1$, every bond mean in the full plane changes by at most $C_M\Delta(n)$. For clarity the comparison at a given bond uses only a square of radius $m=\lfloor c(M)n\rfloor$ about it. Condition outside and bound by the two homogeneous extremes with free and wired boundary. Choose $c(M)>0$ small enough to lie below all the interpolating characteristic lengths by the length estimate there. Changing boundary costs $O_M(\Delta(m))$, and changing the homogeneous log odds costs $O_M(m^2\Delta(m)^2/c_n)=O_M(\Delta(n))$ by the summed covariance bound there. This is uniform in the outside configuration. Integrate the derivative of the centered log moment in $\theta$. Its absolute value is at most $C_M\Delta(n)$ times the number of contributing bonds divided by $2c_n$. Letting $n\to\infty$ proves (3), with Jensen for the lower bound.

Taking $s=t^{1/(2-\iota)}$ and dilating both region and weight gives
$$
 0\le t^{-p}\log\mathbb E e^{t\mathcal E(g)}
 \le C_1 M^p|U|,\qquad t>0. \tag{4}
$$
Here one dilates the unit-amplitude test $g/M$ by the scale for $tM$.

## The pressure constant

Let $F(R)=\log\mathbb E\exp(\mathcal E(1_{[0,R]^2}))$. For every $R>0$ it lies in $(0,C_1R^2]$ by strictly positive variance and (3). Positive association of the discrete FK bonds passes to products of exponentials of nonnegative tests by the joint moment bounds. Packing $\lfloor R/r\rfloor^2$ disjoint squares of side $r$, with centered remainder of exponential mean at least one, gives
$F(R)\ge\lfloor R/r\rfloor^2 F(r)$.
Consequently
$$
 P_q=\lim_{R\to\infty}F(R)/R^2=\sup_{r>0}F(r)/r^2 .
$$
Scaling and sign symmetry give (1) for a constant times a square indicator.

## Why separated tests decouple at pressure order

We detail a comparison that does not require like signs. For a fixed square inside a larger concentric square with a fixed positive relative gap, the marginal of the inner edges with **any** exterior wiring has density bounded above and below by positive constants relative to the full-plane marginal, uniformly as the mesh vanishes.

Here is the argument. With the same outer square, compare the wired and free exterior conditions. Their likelihood ratio for an inner configuration is increasing in the configuration. For the full edge set this follows from the FK cluster weight, since the wiring cost counts the number of distinct boundary clusters to be merged. Conditioning on the inner edges preserves the order of the ratio by monotonicity of the remaining FK law. The same argument works between any two ordered wirings, since adding open edges can only decrease the number of extra mergers imposed by a coarser wiring.

The maximum wired/free ratio is therefore achieved on the all-open inner event $A$. Given $A$ and wired exterior, the probability of a closed dual circuit in the intervening annulus is at least $c>0$ by critical box crossings with buffer, uniformly in mesh. One may cover a concentric intermediate square frame by finitely many overlapping rectangles with buffers inside the annulus, use the dual crossing estimate for each and positive association. See [Duminil-Copin and Manolescu](https://arxiv.org/abs/2011.15090), the crossing and mixing inputs used in [#10460](https://github.com/JD-AI-Research-Labs/physics-commons-pc14850/blob/bcbcd6b24d36833021dd498dfffb0588d3d957cb/partitions.md). Under wired exterior, exploring from outside up to the outermost such circuit, the inside has free boundary and is dominated on $A$ by the free law on the larger square. Hence $c\,P_{\rm wired}(A)\le P_{\rm free}(A)$. Reversing primal and dual roles, use an open primal circuit under free exterior conditioned on all-closed interior. The wired law inside dominates the larger wired law, giving $c\,P_{\rm free}(\text{all closed})\le P_{\rm wired}(\text{all closed})$. This bounds both extremes. For an intermediate wiring its density relative to free is increasing, and its maximum is bounded by the wired ratio at all-open. Its minimum is bounded below by the wired ratio at all-closed. Mixtures preserve the comparison.

For finitely many positively separated closed squares, condition on the edges outside each slightly enlarged square and apply the comparison successively. The joint marginal is within constant factors of the product of the plane marginals. These constants depend on geometry and the number of pieces but **not** on the test amplitude. Thus for finite sums of arbitrary real multiples of these square indicators, the log moment differs from the sum of the individual log moments by $O(1)$, after lattice passage at each fixed $t$. This proves (1) for such tests. For all tests supported in a fixed interior square of a free domain the same comparison with the full plane applies directly on that single square (choose a concentric square covering the support inside the domain). Centering by the host mean instead of the plane mean changes the log moment by $O_f(t)$ by the interior mixing bound and the fixed buffer. For this last comparison one may simply use the entire free square as the larger square.

## Approximation and tails

Write $L_f(t)=\log\mathbb E e^{t\mathcal E(f)}$. Approximate a bounded Riemann-integrable $f$ by step functions $g$ on finitely many interior-shrunk grid squares, leaving small gaps. The sup bound stays fixed. The residual $h=f-g$ splits into a uniformly small term on a fixed box and a bounded term on a union of rectangles of small area. Indeed discard large-oscillation cells using Riemann integrability, then shrink the remaining squares. By Cauchy–Schwarz and (4) both $L_{\pm h}(t)\le\varepsilon t^p$ with $\varepsilon$ arbitrarily small. For conjugate $a,b>1$, Hölder gives
$$
 aL_g(t/a)-(a/b)L_{-h}(bt/a)
 \le L_f(t)\le L_g(at)/a+L_h(bt)/b.
$$
First take the large-$t$ limits of the bounding expressions after dividing by $t^p$, next refine the approximation at fixed $a,b$, then send $a\downarrow1$. This proves (1).

**Restoring the boundary of the free square.** In its own centering, for a test $h$ supported in a region $U$ of area-zero boundary, $|h|\le M$, $Mt\ge1$, write $L_h^{\rm free}$ for its log moment. Then
$$
0\le L_h^{\rm free}(t)\le C (Mt)^p |U|+C (Mt)^{1/(2-\iota)}. \tag{5}
$$
To see this, hold $M,t$ fixed while passing to the continuum and put $m=\lfloor n (Mt)^{-1/(2-\iota)}\rfloor$. Then $c_m/c_n\to1/(Mt)$. For sufficiently large $n$ all log-odds shifts are bounded by $Mt/(2c_n)\le1/c_m$. The same local bond-mean argument used for (3), now at reference scale $m$ and unit amplitude, bounds the change of a bond mean by $C\Delta(d\wedge m)$ with $d$ its boundary distance in lattice steps rounded up to at least one. Indeed take the local square with radius a small fixed fraction of $d\wedge m$ inside the host, and use the trivial bound for bounded distances. Thus constants here are independent of $M,t$.

The sites deeper than $m$ cost in the limit at most $C Mt |U|\lim_n\Delta(m)/\Delta(n)=C(Mt)^p|U|$. For the rest, even charging the entire boundary layer gives at most
$$
 C\frac{Mt}{n\Delta(n)}\sum_{d=1}^m\Delta(d)
 \le C Mt \frac{m\Delta(m)}{n\Delta(n)}\longrightarrow C (Mt)^{1/(2-\iota)} .
$$
The sum uses the power comparison (12) of #10460 with exponent less than one. This proves (5). Restrict the original test to concentric inner squares increasing to the full free square. For each restriction the interior comparison already proves (1). For the difference, (5) divided by $t^p$ gives a vanishing limsup as the omitted area tends to zero. Apply the same Hölder inequalities to finish (1) in the free square.

For $X=\pm\mathcal E(f)$ Chernoff optimization yields the upper bound in (2). For the lower bound tilt by $e^{tX}$. Under the tilted law $X/t^{p-1}$ concentrates at $pA_f$. For either sign of a small $v$, the scaled log moment of $v t X$ tends to $A_f((1+v)^p-1)$ under the tilt, so the two deviations outside $pA_f\pm\eta$ are exponentially unlikely on scale $t^p$. Undoing the tilt on this interval bounds the probability of $X\ge (pA_f-\eta)t^{p-1}$ below by
$\exp\{(A_f-pA_f-\eta+o(1))t^p\}$.
Let $\eta\downarrow0$ to obtain the same constant. Neither the numerical value of the pressure nor uniqueness of the three-state crossing law is derived here.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
