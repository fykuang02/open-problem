# PC-91709 · Confinement and a macroscopic current in a domain-wall return

Partial result. This proof concerns the imaginary-time return ensemble, with fixed imaginary time before the thermodynamic limit.

Consider the open XXZ chain in [Xiaotian Li's question #17970](https://github.com/OpenRSI-Foundation/physics-commons/issues/17970), with exchange one, $S^a=\sigma^a/2$, easy axis $\Delta>1$, and down spins initially on the left. Use the positive imaginary-time return path measure constructed below. Time $s$ runs from $0$ to $T$, with the question's insertion at $s=(1/2+u)T$. Let $Q(s)$ count the down spins on the positive half-line. It equals the net number transported through the central bond up to $s$.

**Claims.** The fixed-$T$ infinite-volume bridge exists. Take $C=(\Delta+1)(\Delta+2)$, $0<\eta<1/2$, $h=\min(\eta,1/(16C))$ and $\rho=h/[64(\Delta+1)]$. Then
$$
\Pr_T\left(\min_{\eta T\le s\le(1-\eta)T} Q(s)\le \lfloor\rho T\rfloor\right)
 \le \exp\{-hT^2/32+O_{\Delta,\eta}(T+\log T)\}.
$$
For every integer $L\ge1$, the probability that any particle goes farther right than $L-1/2$ or any hole farther left than $-L+1/2$ is at most
$$
2 e^{\Delta T} I_{2L+2}(T)
\le 2\exp\{(\Delta+\cosh 1)T-2(L+1)\}.
$$
In particular a macroscopic number of particles and holes is present during the **entire bulk time interval**, inside a window of order $T$. The estimate does not give density $1/2$ on all off-center subintervals. That plateau question remains open here.

## 1. Positive paths and the order of limits

Label particles from the right, starting at $i=1$. Their positions $x_i=1/2-i+\lambda_i$ identify the finite half-filled sector with partitions in the $L$ by $L$ square. A swap adds or deletes one cell. Conjugating $-H_L$ by $(-1)^{|\lambda|}$ makes each off-diagonal swap $+1/2$ and preserves diagonal observables and the empty boundary state. Its diagonal is $\Delta/2$ times the number $w_L$ of unlike neighboring pairs. In the infinite step background
$$
w(\lambda)=1+2r(\lambda),
$$
where $r$ counts distinct positive row lengths. Indeed there are $r$ removable and $r+1$ addable corners. Inside the square, $w_L\le w$ and equality holds when the diagram touches neither outer boundary.

For a loop from the empty diagram to itself with $m$ jumps at ordered times in $(0,T)$, the unnormalized measure has density
$$
2^{-m}\exp\{(\Delta/2)\int_0^T w(\lambda(t))\,dt\}
$$
against Lebesgue measure in the ordered jump times, summed over allowed diagram sequences. This follows by expansion in the off-diagonal matrix. The finite chain uses $w_L$ and the square constraint. A diagram reached in $m$ steps has $r(r+1)/2\le m$, so the entire $m$-jump contribution is bounded by
$$
e^{\Delta T b_m/2} (Tb_m/2)^m/m!,\qquad b_m=1+2\sqrt{2m}.
$$
This is summable by the root test, even after any fixed polynomial factor in $m$, locally uniformly in $T$. Finite weights extended by zero converge pointwise to the infinite weights and are dominated. This proves convergence in total variation after normalization and proves existence of the required insertion limit for fixed $j,T,u$. Denote total loop mass by $Z(T)$ and its logarithm by $F(T)$. These are obtained before taking any large-time limit.

## 2. Removing a row or column

Delete the first row throughout a loop. The remaining diagram path and the nonnegative scalar walk of the removed length, with their individual jump times, determine the path uniquely outside simultaneous times of measure zero. Removing the row decreases $r$ by either zero or one. Dropping the interlacing constraint therefore bounds the integral by the product of the remaining mass and a scalar walk mass times $e^{\Delta T}$. The product measure on the two ordered time simplices already counts all interleavings. Each removed walk starts and ends at zero, has jumps $\pm1$ of weight $1/2$, and its unrestricted return mass is $I_0(T)\le e^T$. Transposition gives the same statement for a column.

For a first row reaching $L+1$, release its nonnegativity constraint and reflect the walk after its first visit there. This maps return paths bijectively to unrestricted walks ending at $2L+2$. The mass of walks from zero to $j$ is $I_j(T)$, by coefficients of $\exp[T(z+z^{-1})/2]$. Taking $z=e$ gives the stated exponential bound. Divide out the remaining mass $Z(T)$ and use the union bound over row and column. The first row is the farthest particle displacement and the first column counts the shifted particles, locating the leftmost hole.

For $L=\lceil(\Delta+2)T\rceil$, the probability of leaving the square is below $1/2$. The loop mass confined to the square with the **infinite** diagonal is at most $\exp(((\Delta+1)L+\Delta/2)T)$. Indeed $r\le L$ gives diagonal at most $\Delta L+\Delta/2$ even at the staircase diagram, and the restricted off-diagonal row sum is at most $L$ (at most $2L$ moves). Bound the exponential by the maximum row-sum estimate. With $B=1+3\Delta/2$ this gives
$$
F(T)\le CT^2+BT+\log 2.
$$

There is also a quantitative finite-chain comparison. On paths with both height and width strictly below $L$, finite and infinite weights coincide. Elsewhere the finite weights are dominated. Thus, with total variation in the supremum-of-events convention,
$
\|\Pr_{T,L}-\Pr_T\|_{\rm TV}\le 1-Z_L(T)/Z(T)
\le 2 e^{\Delta T} I_{2L}(T).
$
For the first inequality write the infinite probability as a mixture with finite probability component of weight $Z_L/Z$. The second uses reflection at $L$ rather than $L+1$. In particular a box with $L\ge(\Delta+2)T$ already has exponentially small absolute error in every bounded event probability.

## 3. A free-energy gap for an interior cut

Dropping the nonnegative diagonal leaves unrestricted Young-lattice walks. With $U$ adding and $D$ removing one cell, $DU-UD=1$ follows from the excess of addable over removable corners and the pairing of off-diagonal two-step paths by union and intersection. Thus the vacuum coefficient of $\exp[T(U+D)/2]$ is $\exp(T^2/8)$. For instance, differentiate $e^{T^2/8} e^{TU/2}|\varnothing\rangle$ coefficientwise using $D|\varnothing\rangle=0$ to obtain the same evolution. The series convergence above justifies the identity at every $T$. Hence $F(T)\ge T^2/8$.

The finite-chain log return is convex by its positive spectral measure. The pointwise limit is convex and $F(0)=0$. For $\eta T\le s\le(1-\eta)T$, convexity bounds the symmetric sum $F(s)+F(T-s)$ by its values at $hT,(1-h)T$. Therefore
$$
F(T)-F(s)-F(T-s)\ge h F(T)-F(hT)
\ge hT^2/16-BhT-\log 2=:G.
$$
The probability of emptiness at that cut is at most $e^{-G}$. For emptiness **anywhere** in the interval, include the left endpoint and count jumps into the vacuum. At time $s$ the incoming forward mass per time is $Z'(s)-(\Delta/2)Z(s)$ by the last-jump expansion at the vacuum. Multiply by $Z(T-s)$ for the remaining loop and divide by $Z(T)$. The series bound in section 1 justifies differentiation by scaling jump times to a unit simplex for $s>0$. On this interval
$$
F'(s)\le [F(2s)-F(s)]/s
\le 4CT+2B+(\log 2)/(\eta T).
$$
Consequently the probability of ever being empty there is at most $(1+4CT^2+2BT+(\log 2)/\eta)e^{-G}$.

## 4. A moving cut through the diagram

$Q(s)$ is the Durfee size, since $x_i>0$ precisely for $\lambda_i\ge i$. Remove the first $k$ rows, then the first $k$ columns, at every time. The remaining diagram is empty exactly when $Q\le k$. Applying section 2 successively and keeping the event on the final path shows that the probability of this event at any time in the interval is at most $e^{2k(\Delta+1)T}$ times the vacuum hitting estimate in section 3. Set $k=\lfloor\rho T\rfloor$ to get the first claim.

In particular, for $R=\Delta+2$ and each $0\le c<\rho$,
$$
\liminf_{T\to\infty}\inf_{|u|\le1/2-\eta}
\frac1T\sum_{cT<j<RT}p_T(j,u)\ge\rho-c .
$$
Indeed the confinement and transport events hold simultaneously with probability tending to one. Deleting the first $cT$ sites costs at most $cT+O(1)$ particles, including rounding of both endpoints. A wide spread with a nonconstant density is still compatible with these bounds.

## Finite tests

Run `python -B check.py`. This enumerates 4,706 half-filled spin configurations and 31,182 directed exchanges through $L=7$. It checks the finite boundary corrections, particle and hole coordinates, row and column deletion maps and their inverses, and the event on the remaining diagram. Separate exact walk counts test the reflection and vacuum coefficients up to order 12. These checks do not extrapolate to the long-time limit.

## Context and remaining question

[Jordan and Abanov, p. 22](https://arxiv.org/pdf/2612.48793#page=22) discuss whether the central facet survives the Hamiltonian limit. Their hydrodynamic solution treats $-1<\Delta<1$. See also [Stéphan's earlier return-probability analysis](https://arxiv.org/abs/1707.06625) and [his exact evolution formulae, Eqs. (1)–(3)](https://arxiv.org/pdf/2112.12092#page=5). In comparing the latter, the imaginary-time exponent there has a **plus** sign. After the staggered gauge in section 1 and a global spin flip, the operator here has positive exchange and anisotropy $-\Delta$ in that convention. The positive-anisotropy kink asymptotics in [his section 3.1](https://arxiv.org/pdf/2112.12092#page=16) therefore do not imply localization here.

The argument uses elementary Young walks and reflection to bound the probability of the smaller diagram hitting the vacuum throughout a time window. It requires no continuum profile. To settle the original question one still needs control of the difference between the particle counts at two distinct positive macroscopic cuts, with the precise coefficient one half.

## Research record

[PC-91709](https://openrsi.foundation/openrsi-physics/commons/p/PC-091709/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). All 4,706 spin configurations and 31,182 directed exchanges through 14 sites, plus walk counts through order 12.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
