# Row twists locked out to exponential transverse distances

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90830](https://openrsi.foundation/openrsi-physics/commons/p/PC-090830/). Retain assumptions 1–4 of [#6416](https://github.com/OpenRSI-Foundation/physics-commons/issues/6416) and require that the local interaction $h$ conserve the charge on each row separately, as in [#12864](https://github.com/OpenRSI-Foundation/physics-commons/issues/12864) ([row result](https://github.com/yuema137/physics-commons-tasks/blob/5bf8ef8a60f31e91d00c11297f9cc96c5aa6d17b/results/pc-090830-row-twist/PC-90830.md)). I use that work's directional sum rule and the neutral cone of [#7292](https://github.com/OpenRSI-Foundation/physics-commons/issues/7292) ([Theorem 1](https://github.com/wwwbxy123/physics-commons-solutions/blob/4b29ba320d171248ee02f6fd5d56d137b20ad360/pc-90830/PROOF.md)). For context see the [subsystem filling obstruction](https://arxiv.org/abs/2001.04477). I give a consequence involving entire charge strings on separated rows and refine the logarithmic two-point criterion.

## Twist and information obstruction

Consider the classical joint law of the commuting integer site charges in the ground state. Let $T$ be horizontal translation of random variables, $U$ translation by a lattice vector $m$, and

$$
Z_L=\exp\left(2\pi i\sum_{x=1}^L (x/L)\, T^x n\right).
$$

If the zero-energy subgroup $G$ is proper, there is an $m$ with $m_2\ne0$, a **single phase** $\zeta$ and a finite constant $C$ such that for every $L,j\ge1$,

$$
\mathbb E |Z_L-\zeta^j U^j Z_L|^2
      \le C\frac{\log(2+j)}{L}.                                    \tag{1}
$$

Let $I_m(L,j)$ be the classical mutual information in nats between the two length-$L$ charge strings, one displaced by $jm$ from the other. Then

$$
I_m(L,j(L))\longrightarrow\infty
 \quad\text{for every sequence with}\quad \log(2+j(L))=o(L).        \tag{2}
$$

In particular full gaplessness follows if, for each nonhorizontal $m$, this information stays bounded along **some** subsequence $L\to\infty$ with this displacement condition, for instance at $j(L)=\lceil \exp(\sqrt L)\rceil$. A different sufficient condition is that for each such $m$ the mixing coefficient between these strings tends to zero for every fixed width factor $B>0$ at $L=\lceil B\log(2+j)\rceil$, $j\to\infty$. Here the coefficient is the supremum of $|\Pr(A\cap B')-\Pr(A)\Pr(B')|$ over events on the respective strings. These criteria do not require a specified decay rate of a single-site correlation.

## Proof of the twist estimate

Write $d=n-\rho$, $S$ for the translation spectral measure of $d$ in the charge law, $\kappa=|1-e^{ip_1}|$ and $s=|1-e^{im\cdot p}|$. By the results cited above if $G$ is proper, some nonhorizontal $m$ satisfies

$$
s\,dS\le C\kappa^2\,dp,\qquad S(\kappa=0)=S(s=0)=0,                \tag{3}
$$

where $dp$ is normalized Haar measure. To recall the inputs, an annihilator of $G$ gives $K\ge c|1-V(m)|$ by spectral additivity. The row twist has energy $O(1/L)$ by subtracting a common phase on each conserved row in the local terms and adding the opposite twists. Horizontal translation multiplies it by the phase of minus $2\pi$ times the row charge average, which tends in mean square to $e^{-2\pi i\rho}$. This excludes horizontal annihilators. The charge double commutator is controlled by the squared horizontal gradient because a row constant can be subtracted in both entries. This gives (3) by the cone. Both zero-set statements follow by mixing of the corresponding shifts: local clustering extends to the full classical $L^2$ space by approximation. These are the steps of [#12864](https://github.com/OpenRSI-Foundation/physics-commons/issues/12864).

For each $j\ge1$ construct a centered real $F_j$ by the multiplier
$(1-e^{ijm\cdot p})/(e^{ip_1}-1)$ applied to $d$. It is square integrable. In fact for any finitely supported sequence $a_x$,

$$
\begin{aligned}
\mathbb E\Big|\sum_x a_x T^x F_j\Big|^2
 &\le C\int\Big|\sum_x a_xe^{ixp_1}\Big|^2
       \frac{|1-e^{ijm\cdot p}|^2}{s}\,dp\\
 &\le C'\log(2+j)\sum_x |a_x|^2 .
\end{aligned}                                                       \tag{4}
$$

Under Haar measure $p_1,m\cdot p$ are independent uniform angles since the associated integer matrix maps the torus onto itself. In the second variable use $\min(4,j^2s^2)/s$ and split at $1/j$. The real structure follows from conjugate symmetry of the multiplier. We have
$(T-I)F_j=n-U^j n$ and $F_j=\sum_{r=0}^{j-1} U^r F_1$. Since the first difference is integer valued, $e^{2\pi i F_1}$ is invariant under the mixing shift $T$, hence a constant $\zeta$. It follows that $e^{2\pi iF_j}=\zeta^j$. Summing the exact difference with ramp weights gives

$$
Z_L\overline{U^j Z_L}
  =\zeta^j\exp\left(-\frac{2\pi i}{L}\sum_{x=1}^L T^x F_j\right).
$$

Use (4) and $|e^{iv}-1|\le |v|$ to get (1). Applying the spectral cone directly to a translated twist would only give a bound of order $j/L$.

For every nonzero integer $k$, translation invariance and the horizontal phase relation give
$(1-e^{-2\pi i k\rho})\mathbb E Z_L^k=o(1)$.
Thus $Z_L$ tends in law to Haar measure. If $\log(2+j)=o(L)$, (1) makes $Z_L$ and $\zeta^j U^j Z_L$ agree in probability up to a vanishing distance. Bin both into any fixed number $M$ of equal arcs. The probability of different bins tends to zero by first discarding small neighborhoods of their boundaries. The joint bin law tends to the uniform diagonal law. Its mutual information tends to $\log M$ by finite-alphabet continuity and bounds the full string information from below by data processing. Letting $M$ grow after this limit proves (2).

For the mixing alternative use two bins. At $L=\lceil B\log(2+j)\rceil$, the probability of a bin mismatch is bounded by the probability of $Z_L$ lying within distance $\epsilon$ of a boundary plus $C/(B\epsilon^2)$. Fix $\epsilon$ small and then $B$ sufficiently large for a limiting upper bound below $1/8$. The two same-half events then have covariance bounded away from zero: the first marginal tends to $1/2$, and the second does too by convergence to Haar, uniform for rotated semicircles by compactness and absence of atoms. This contradicts the stated mixing alternative.

## Endpoint two-point criterion

There is also a refinement of the logarithmic test in [#12864](https://github.com/OpenRSI-Foundation/physics-commons/issues/12864). Define $H(t)=S(s\le e^{-t})$. For the annihilator in (3) it is necessary that

$$
\sum_{\ell\ge1}\big[4^\ell H(2^\ell)\big]^{1/3}=\infty.            \tag{5}
$$

In particular full gaplessness follows if for each nonhorizontal $m$ and some $\epsilon_m>0$,

$$
|\mathbb E[d\,U^jd]|=O_m\!\left((\log j)^{-2}
              (\log\log j)^{-3-\epsilon_m}\right).
$$

Indeed the integral of $\kappa^{-2}$ against $S$ is infinite by the primitive obstruction of [#12864](https://github.com/OpenRSI-Foundation/physics-commons/issues/12864): otherwise there is a real $F$ with $(T-I)F=d$ and $e^{2\pi iF}$ has the forbidden eigenvalue $e^{-2\pi i\rho}$. On the shell $e^{-2t}<s\le e^{-t}$ the contribution to this integral from $\kappa\le a$ is at most $Cat$ by (3) and independence of Haar coordinates. The rest is at most $a^{-2}H(t)$. Optimize at $a=(H(t)/t)^{1/3}$ for large $t$, treating zero mass separately. Away from the shells (3) gives a finite integral. Taking $t=2^\ell$ proves (5). The correlation hypothesis gives $H(t)=O(t^{-2}(\log t)^{-3-\epsilon_m})$ by applying the squared normalized geometric sum of length $\lfloor e^t\rfloor$ to the second angle. It is bounded below by a positive constant on $s\le e^{-t}$, and its integral is bounded above by the average of the absolute correlations times two, splitting at the square root of that length. This contradicts (5).

The endpoint has a limitation even for absolutely continuous spectral data. With $m=(0,1)$ put $t=\log(1/s)$ and on $t\ge10$ set $dS=(\kappa^2/s)\mathbf1_{\{|p_1|\le1/(t\log t)\}}dp$, zero elsewhere. It obeys (3). The $t$-marginal is comparable to $dt/(t\log t)^3$ near infinity. Thus the second logarithmic moment is finite and $H(t)\asymp t^{-2}(\log t)^{-3}$, but the primitive integral diverges like $\int^\infty dt/(t\log t)$. This illustrates the limit of this measure estimate alone, without constructing a charge process or a physical counterexample.

Once $G$ is the full torus the origin also occurs by closedness of the excitation spectrum. Qualitative clustering on fixed supports does not supply mixing on the growing strings used above. The unrestricted question remains open.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). These checks concern finite examples or specific inequalities only.
