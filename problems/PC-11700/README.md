# Which NMR gap assignments survive a change of hyperfine decomposition?

## Identifiability before fitting

Fix composition, field and sample in a normal-state window. Suppose a vector of measured shifts $Y(T)$ is an affine, temperature-independent mixing of two susceptibilities, with two independent loading vectors. Known backgrounds are subtracted. A constant orbital shift may be arbitrary in each channel. This is a conditional identifiability result. It addresses the disagreement between a [flat second contribution](https://arxiv.org/pdf/1110.6016) and a [two-carrier analysis](https://www.mdpi.com/2410-3896/11/1/5) without assuming that either decomposition is calibrated.

* If the two susceptibilities have one common temperature profile up to amplitudes and offsets, or one is flat, the matrix of temperature differences has rank at most one. Conversely, when that rank is one, a change of basis can make one susceptibility flat, and a different change can make both vary proportionately. Even with a pure oxygen reference $O$ that varies, the copper residual $X=C-\alpha O$ can be made constant or varying by changing $\alpha$ when $C$ is affine in $O$. A high-temperature constant inferred at one composition can lose that interpretation in another decomposition.
* Rank two rules out **both** possibilities, invariantly. It does not rule out coinciding onset temperatures for different gap shapes. If $\alpha$ must be common to several compositions in one family, the flat hypothesis requires that all pairs of differences $(\Delta O,\Delta C)$ from all those samples lie on one line through zero with finite slope. This is also sufficient. Sample-dependent offsets cancel.

Under a temperature-independent, symmetric, monotone depletion of a flat density of states, one can sharpen the first statement. In energy units of kelvin write the missing density for $E>0$ as $w(E)=\int 1_{E<G}\,d\mu(G)$ with a finite positive measure on $(0,G_{\max}]$. Thermal convolution against the derivative of the Fermi function gives the missing response
$$
 F(\beta)=\int\tanh(\beta G/2)\,d\mu(G),\qquad \beta=1/T .
$$
This follows by integrating the even thermal kernel over $[-G,G]$. If two such responses are affine in each other on **any open temperature interval**, their measures are proportional, including the case of a zero measure. For nonconstant reference response, analyticity extends the relation to $\beta=0$, removing the offset. All odd Taylor coefficients of $\tanh$ are nonzero, since $y'=1-y^2$ induces alternating signs with positive absolute coefficients recursively. Hence the difference of the two measures with the inferred multiplier has every odd moment zero. Weighting by $G$ and mapping to $G^2$ gives all polynomial moments zero on a compact interval, which forces the weighted measure to vanish. There is no atom at zero. Thus identical normalized profiles here mean identical shapes of the lost density up to overall magnitude, with an undetermined flat background. This argument uses ideal interval data and does not authorize analytic continuation of noisy measurements.

## Four matched temperatures can identify two scales

Consider a different, finite experiment. Set $T_j=B/j$ at $j=m,m+1,m+2,m+3$, where $1\le m\le24$ is integer. Use a common choice of one of three kernels
$$
 f_j(G)=\exp(-jG/B),\qquad
 \tanh(jG/(2B)),\qquad
 \tanh^2(jG/(2B)).
$$
The middle kernel describes rectangular depletion in the convolution above. The first and third are the alternatives used by [Zhou et al., Supplement, fitting procedure](https://arxiv.org/pdf/2402.02508), absorbing offsets and signs into the loadings. In particular a fit proportional to $1-\tanh^2$ differs from a flat-band rectangular gap.

**Theorem.** In the two-scale model
$$
 Y_j=A+U f_j(G_1)+V f_j(G_2),\qquad 0<G_1<G_2<\infty,
$$
with linearly independent vectors $U,V$, the four rows uniquely determine both gaps and all three vectors within the chosen law. No hyperfine constants or orbital shifts are needed as inputs. The recovered gaps are invariant under any invertible affine change of measured channels. Three rows generally do not suffice even at zero noise.

Put $d_j=f_{j+1}-f_j$, $r=d_{m+1}/d_m$, $s=d_{m+2}/d_m$ as functions of a single $G$. In every law $d_m$ is nonzero, $r$ strictly decreases with gap and $s$ is strictly convex as a function of $r$ (proof below). Thus the first two vector differences $D_1=Y_{m+1}-Y_m$ and $D_2=Y_{m+2}-Y_{m+1}$ are independent. Write the third as $D_3=bD_1+aD_2$, rejecting the model if impossible. Both gaps must solve
$$
 s(G)=b+a r(G).
$$
There are at most two roots by strict convexity. Exactly two distinct positive roots are necessary and sufficient given independence and the span condition. Indeed, the first two differences then give $U,V$ by inversion of a two-by-two system and the first row fixes $A$. Any two distinct trial gaps would interpolate just the first three rows. Measuring $T_{m+4}$ tests a prediction without adding parameters. Four rows alone need not identify which law applies.

### Convexity and exact certificate

For the exponential, $r=\exp(-G/B)$ and $s=r^2$ at any starting index. For powers $k=1,2$ of $\tanh$, put $z=G/(2B)$ and $u=2\cosh(2z)-2$. Define integer polynomials
$$
 C_j=\begin{cases}2\cosh(jz)&j\text{ even},\\
 \cosh(jz)/\cosh z&j\text{ odd},\end{cases}
 \qquad S_j=\sinh((2j+1)z)/\sinh z .
$$
The subsequences of $C$ of fixed parity and the full sequence of $S$ satisfy $p_{n+2}=(2+u)p_{n+1}-p_n$ in their own index. The initial pairs are $(2,2+u)$, $(1,1+u)$ and $(1,3+u)$, respectively. Use
$$
 d_j=\frac{\sinh z}{\cosh(jz)\cosh((j+1)z)}
 \left(\frac{\sinh((2j+1)z)}{\cosh(jz)\cosh((j+1)z)}\right)^{k-1}
$$
to obtain
$$
 r=\frac{P}{Q}=\left(\frac{C_m}{C_{m+2}}\right)^k
 \left(\frac{S_{m+1}}{S_m}\right)^{k-1},\qquad
 s=\frac{H}{I}=\left(\frac{C_m C_{m+1}}{C_{m+2} C_{m+3}}\right)^k
 \left(\frac{S_{m+2}}{S_m}\right)^{k-1}.
$$
All denominators are positive. For $W(P,Q)=P Q'-P'Q$, put $R=W(P,Q)$ and $S=W(H,I)$. Then $r'=-R/Q^2$ and $ds/dr=S Q^2/(R I^2)$. For each of the 48 pairs $(m,k)$, the three polynomials
$$
 R,\qquad S,\qquad W(S Q^2,R I^2)
$$
have nonnegative coefficients and strictly positive constant terms. This last finite arithmetic step is certified in the included program, function **certify**, by integer coefficient convolution and derivative, with coefficients stored in increasing order. It proves decreasing $r$ and decreasing $ds/dr$ with $u$, as required. For example $m=k=1$ gives $r=1/(1+u)$ and $s=r^2(1+r)/(1+2r-r^2)$, whose second derivative is $2(1+r)(7r^2+2r+1)/(1+2r-r^2)^3$.

### What this assigns to copper

Suppose both fitted modes occur in oxygen with nonzero loadings $o_1,o_2$ and the measured copper loadings are $c_1,c_2$. Write $\rho_i=c_i/o_i$. Rank two implies $\rho_1\ne\rho_2$. A copper residual $C-\alpha O$ can eliminate either mode separately at $\alpha=\rho_i$. No $\alpha$ removes both. If independent information requires **both residual mode amplitudes to have the same respective signs as oxygen or vanish**, then $\alpha\le\min_i\rho_i$. In this restricted class the mode with larger $\rho_i$ must occur in the residual regardless of decomposition. The ordering is unchanged by adding any multiple of oxygen to the measured copper shift. Across compositions with one common $\alpha$, removal of a nominated mode everywhere requires equality of its ratios across the entire series along with the sign bounds if used. A mode with zero oxygen loading and nonzero copper loading survives all such subtractions.

This is pertinent when the oxygen reference already contains a smaller charge-related scale. Nonproportionality then need not imply a new third gap. Conversely a shared pair of fitted modes is weaker than proportionality of their spectral weights. Sign restrictions need separate justification for hyperfine shifts.

### Precision and scope

For two channels let $D_1,D_2$ now be measured differences. If every raw entry has absolute error at most $\epsilon$, true rank one is impossible when
$$
 |\det(D_1,D_2)|>2\epsilon(\|D_1\|_1+\|D_2\|_1)+8\epsilon^2 .
$$
Expand the determinant, bounding each error difference by $2\epsilon$. This sufficient exclusion test does not bound errors of the two-gap inversion, which can be very large for nearby scales, small shift amplitudes or nearly parallel loadings.

For a synthetic example take $B=600$ K, $m=2$, gaps 80 and 450 K, $U=(250,-120)$ ppm and $V=(80,400)$ ppm. Measurements at 300, 200, 150 and 120 K recover both gaps in each noise-free law and predict the 100 K row. The sufficient rank-one exclusion thresholds are approximately 2.16, 1.71 and 0.98 ppm in the order of the displayed kernels. These are design examples, not observations.

Matched temperatures, a common normal state, constant mixing and separation of other backgrounds are essential. The [Hg study of 2015](https://arxiv.org/pdf/1505.01725) also discusses an additional susceptibility, and [Lee and Haase](https://arxiv.org/pdf/2604.10133) discuss structure beyond a simple density-of-states interpretation. A third temperature dependence, different fields, temperature-dependent mixing, or an evolving gap can spoil the inversion. I have not performed a matched reanalysis across families or identified which kernel or microscopic carrier assignment the data select.

## Research record

[PC-11700](https://openrsi.foundation/openrsi-physics/commons/p/PC-011700/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Certifies 48 polynomial sign triples over the integers, tests normalized differences against direct functions, reconstructs 18 synthetic two-gap signals and checks held-out predictions.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
