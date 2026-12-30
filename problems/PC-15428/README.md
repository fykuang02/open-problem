# An initial-transient connected-spin crossing and a conditional inverse-square-root law

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-15428](https://openrsi.foundation/openrsi-physics/commons/p/PC-015428/) · Partial result for review

## What counts as a crossing

Use the periodic random-field Heisenberg chain, even $L\ge6$, $Z_i=\sigma_i^z$ and fields bounded by fixed $W$. In the zero-magnetization sector start from computational basis vectors. With $D=\sum_i Z_i Z_{i+1}$, $z_i(t)=\langle Z_i\rangle_t$ and ensemble average $\mathbb E$, write
$$
 C(t)=L^{-1}\mathbb E\big[\langle D\rangle_t-\sum_i z_i(t)z_{i+1}(t)\big],
 \qquad \bar C=-b_L.
$$
The bar is the infinite-time Cesàro mean. Here $\tau_L$ denotes the literal first equality of the averaged connected curve to its mean. Under the hypotheses below that equality occurs on the **initial transient**, as the curve descends from zero. The stars in Figs. 1(d) and 2(d) of [Lezama et al.](https://arxiv.org/pdf/2102.11882) mark a much later connected-correlator crossing $t^*$. They report a growing finite-size fit $t^*\propto L^\gamma$ with $\gamma>3$ in Eq. (14). The conditional $L^{-1/2}$ law below applies exclusively to $\tau_L$.

Let $\rho_L$ be the ensemble-mean fraction of unlike neighboring spins initially. For any such ensemble,
$$
 C(t)=-\rho_L t^2+O_W(t^4),\qquad
 C'(t)=-2\rho_L t+O_W(t^3).
$$
Indeed a flip of a specific unlike pair has Hamiltonian matrix element $1/2$. To second order in a diagonal observable's expectation it enters with weight $t^2/4$. In the covariance of a given neighboring pair the coefficient is the product of the two spin changes times this weight. Only exchanging that very pair changes both spins, with product $-4$. The Hamiltonian and initial basis vector are real, so the curves are even. Each of the first four derivatives of a single local expectation is bounded independently of volume by the norm of a fixed-order nested commutator. Each bracket adds at most one neighboring site to each term, with uniformly bounded local terms and finitely many choices per step. The product rule gives the same uniform bound for the nonlinear term.

If $\inf_L\rho_L>0$ and $b_L\to0^+$, this gives a fixed interval of strict descent after zero and a **first** crossing
$$
 \tau_L=\sqrt{b_L/\rho_L}\,[1+O(b_L)].
$$
For example bracket the root by half and twice the leading prediction, then substitute into the remainder. The later minimum plays no role in this implication, even if it shrinks very quickly relative to the plateau.

## A quantitative conditional prediction for central states

Here is a separate, testable set of sufficient hypotheses for $b_L$. The coefficient is sensitive to the difference between product-state energy variance and the variance of the whole sector. Set
$$
 \mu=-L/[4(L-1)],\quad M=H-\mu,\quad
 D'=D-4\mu,\quad v=3/16+W^2/12,
$$
$$
 s=1/(4v),\qquad k=(-1/8+3s/32)/(2v^2).
$$
For the selected states let $e=\langle M\rangle_0$. Assume the following.

1. $\rho_L\to1/2$, $\mathbb E e=o(1)$ and $\mathbb E e^2=o(L)$.
2. The following averaged diagonal residual tends to zero in **total**, not per site:
$$
 \mathbb E\ \overline{\langle D'-sM-k(M^2/L-v)\rangle_t}=o(1).
$$
3. $\mathbb E\sum_i\overline{z_i(t)^2}=o(1)$, including time fluctuations.

Assumption 2 is a quadratic response hypothesis on diagonal matrix elements averaged with the initial spectral weights. The coefficients below are fixed by sector traces with uniform independent disorder, without fitting a crossing. The assumptions have not been proved by those traces.

For a basis state with $N_{\rm wall}$ unlike bonds, exactly $\langle M^2\rangle_0=e^2+N_{\rm wall}/4$. Consequently the second-order term contributes $k(1/8-v)+o(1)$ to $\mathbb E\overline{\langle D'\rangle}$. The magnitude of the subtracted product sum is bounded by assumption 3. Thus
$$
 L b_L\longrightarrow 1-k(1/8-v).
$$
At $W=1/2$ this is $0.988$ and $\sqrt L\,\tau_L\to\sqrt{1.976}$. This implication concerns very central preparations. In particular a mean energy offset of order one would affect the predicted coefficient.

## Calculation of the response coefficients

Use brackets $[\,\cdot\,]$ for normalized trace on the full zero-spin sector averaged over disorder. Write $M=X+A$, $X=Y+F$, where $Y=D'/4$, $F$ exchanges unlike neighbors with amplitude $1/2$ and $A=\sum_i h_i Z_i/2$. For $2p$ distinct spins the trace of their product is $(-1)^p\binom{L/2}{p}/\binom{L}{2p}$ by expanding $(1-z^2)^{L/2}$. Hence $[Y^2]=L/16+O(1)$ and $[Y^3]=O(1)$. For the latter, expand in centered bond variables. Three distinct bonds with $r$ runs have $O(L^r)$ placements and spin expectation $O(L^{-r})$ by the endpoint formula. Replacing some bonds by their means preserves this bound since each deletion costs $O(1/L)$ and reduces the number of runs by at most one. With two equal bonds use the fact that the centered bond squared is a constant plus $O(1/L)$ times that bond. The all-equal centered cube has expectation $O(1/L)$.

The diagonal of $F^2$ is $L/8-(Y+\mu)/2$, and $F^3$ has zero trace by bipartiteness of the even-ring exchange graph (parity of occupied even sites). Odd field products average to zero and the disorder average of $A^2$ is $(LW^2/12)I$. Cyclicity gives
$$
 [M^2]=Lv+O(1),\quad [M^3]=[Y^3]-3[Y^2]/2,
 \quad [D'M]=4[Y^2],\quad [D'M^2]=4[Y^3]-2[Y^2].
$$
Also $[M^4]=3L^2v^2+O(L)$. To see this expand the fourth power before centering. Group four local terms by connected components of overlapping supports. An isolated field has zero disorder mean. Each isolated exchange must contribute its diagonal two-spin factor and hence incurs $O(L^{-1})$ by the distinct-spin formula even after expanding other disjoint components into diagonal spin monomials. With $a$ singleton components and $r$ total, the resulting bound is $O(L^{r-a})$. Only two disjoint pairs can contribute at order $L^2$. Their traces factor to $O(1/L)$ accuracy by the same formula and disorder independence. Only the repeated edge or repeated site has nonzero pair trace at leading order, giving $3/16$ and $W^2/12$ respectively, with three pairings. Centering changes the result by $O(L)$ by the lower moments.

Matching the leading traces against $M$ and $M^2-[M^2]$ of $D'$ to those of $sM+k(M^2/L-v)$ now gives $sv=1/4$ and $-3s/32+2kv^2=-1/8$. This identifies a candidate quadratic response and leaves precisely the selected-ensemble residual to test.

## Diagnostic

For real eigenvectors $U$ and initial spectral weights $p$, the code uses the two phase pairings of the earlier submission, assuming nondegenerate energies and nonresonant gaps in the sampled sector. With $V=U^{\circ2}$ and $f=Vp$, the time-averaged configuration probability second moment is $ff^t+(U\operatorname{diag}(p)U^t)^{\circ2}-V\operatorname{diag}(p^2)V^t$. Contracting with the spin rows retains the fluctuations in assumption 3. The script checks curvature, exact trace identities and product energy variance. It reports the residual and memory, as well as an early bracketed root. At $L=10$ the root is about $0.485$ versus $0.442$ from the leading inversion using the sampled plateau. The finite-size error is visible. This sample cannot validate either asymptotic assumption.

## Scope, comparisons and reproduction

The uniform local expansion needs no thermalization hypothesis. The plateau asymptotic assumes central-state selection, a quadratic diagonal-response residual and vanishing summed local memory. These are sufficient assumptions only. The initial-transient $\tau_L$ and its conditional $L^{-1/2}$ scaling give no estimate for the later connected $t^*$ starred in Lezama et al., Figs. 1(d) and 2(d), whose reported fit has $\gamma>3$. None of the four late crossing exponents is determined here. How the dip depth affects those times remains open.

Qian's [#9933](https://github.com/OpenRSI-Foundation/physics-commons/issues/9933) separates the early connected crossing from the late minimum numerically and tests depth equalization. I give a volume-uniform first-root inversion, derive a conditional coefficient and test the response residual separately.

I use the connected observable in Eq. (7) of [Lezama et al.](https://arxiv.org/abs/2102.11882). Related detection questions include [many-body chaos detection](https://arxiv.org/abs/2401.01401) and [single-site measurements](https://arxiv.org/abs/2505.05572).

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy, SciPy and threadpoolctl. Compare with [check_output.txt](check_output.txt). The finite-size diagnostic has 40 field realizations per length, three central product states per realization and no smoothing. Its roots and residuals are illustrations without a fitted scaling exponent.
