# Local visibility and a quantitative field-response bound for mixed metastate samples

Feng-Yuan Kuang (Huazhong University of Science and Technology)
[PC-004162](https://openrsi.foundation/openrsi-physics/commons/p/PC-004162/) · OpenAI Codex assisted with research, proofs, writing and checks.

## Scope

The construction in [Titov, #355](https://github.com/OpenRSI-Foundation/physics-commons/issues/355) uses only two shapes. The [scope decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/2119) restores independent Gaussian components on every finite set as in [Read](https://arxiv.org/pdf/2406.13071). Assume the translation-invariant joint disorder and metastate law, covariance under finite resampling, and $\sum_{Y\ni0}\mathbf E|J_Y|<\infty$. The statements quantify visibility and response in a mixed sample, including a Type b state if one exists.

As the [review of #16163](https://github.com/OpenRSI-Foundation/physics-commons/issues/16163#issuecomment-8257788012) points out, rare strongly ferromagnetic regions with weak remaining interactions can already yield arbitrarily large zero-field covariance norms in pure states. I withdraw the proposed use of divergence as a diagnostic for mixing.

Write $\Gamma$ for the sample and $w$ for its law of extremal components $\alpha$. At inverse temperature $\beta>0$ use couplings with energy sign $-J_X s_X$, where $s_X$ is the product on $X$.

**Visibility.** Almost surely, for $w\otimes w$-almost every pair of distinct components,
$$
 \alpha(s_X)\ne\alpha'(s_X)\quad\text{simultaneously for every finite nonempty }X .
$$
In particular in an atomless decomposition every individual cluster expectation has an atomless distribution under $w$. In a mixed sample the variance over components is strictly positive at every site.

**Response.** For every mixed sample outside a null set, take centered growing cubes $\Lambda$ with $N=|\Lambda|$. Put
$$
 B_\Lambda=\beta\sum_{Y:\ Y\cap\Lambda\ne\emptyset,\ Y\not\subseteq\Lambda}|J_Y|,\qquad
 v_i=\operatorname{Var}_w(\alpha(s_i)).
$$
Write $V_\Lambda=\sum_{i\in\Lambda}v_i$ and let $\Gamma_h$ be the tilt of $\Gamma$ by $\exp(\sum_{i\in\Lambda}h_i s_i)$. For every cube, some dimensionless field $h$ satisfies both
$$
 \|h\|_\infty\le\frac{16B_\Lambda}{V_\Lambda},
 \qquad
 \|\operatorname{Cov}_{\Gamma_h}((s_i)_{i\in\Lambda})\|_{\rm op}
 \ge\frac{V_\Lambda}{8B_\Lambda}.
$$
The field may depend on the sample and the cube. Almost surely on mixing, $V_\Lambda/N$ has a positive limit and $B_\Lambda/N\to0$. Suppose additionally that $\sum_{Y\ni0}\operatorname{diam}(Y)\mathbf E|J_Y|<\infty$ and the probability of a mixed sample is positive. For every $0<\delta<1$ some $c_\delta>0$ works for all sufficiently large side lengths $L$. With conditional probability at least $1-\delta$ given mixing, there is a field of sup norm at most $2/(c_\delta L)$ attaining a covariance norm at least $c_\delta L$.

## Proof of visibility

Fix $X$ and a finite box $D$ containing it. Independently resample the full couplings for nonempty subsets of $D$. Conditional on the original disorder and sample, the dimensionless increments have a nonsingular density by convolution with the independent nondegenerate Gaussian pieces. Their tilt $W$ can realize every strictly positive function on configurations of $D$ up to scalar, since the nonconstant Ising monomials span functions modulo constants. Under reweighting the pure components become $\alpha_W(f)=\alpha(W f)/\alpha(W)$ and their sampling weights change by the positive factor $\alpha(W)/\Gamma(W)$. This follows by linearity and uniqueness of decomposition, since finite tilts biject Gibbs simplices and preserve extremality by the inverse tilt.

Suppose two original marginals $p,q$ on $D$ differ. All their entries are positive by finite temperature and absolute summability. The tilted means of $s_X$ cannot agree for every $W$. Cross-multiplication and comparison of coefficients of $W(a)W(b)$ would give $p(a)q(b)=p(b)q(a)$ whenever $s_X(a)$ and $s_X(b)$ have opposite signs. The bipartite graph is connected, forcing $p=q$. Hence equality occurs on a null set of increments, by the zero-set property of nonzero real analytic functions. Alternatively, normalize one weight to one and use the polynomial zero-set theorem in the other weights, whose logs are nonsingular linear coordinates.

By Fubini this holds for almost all pairs after resampling, since changing their weights preserves null sets. Distinctness on $D$ is preserved in both directions by tilting on $D$. Joint invariance therefore says the original pair law assigns zero probability to agreement on $s_X$ with different marginals on $D$. Exhaust space by such boxes and take the countable intersection over $X$. Finally the collision probability of two independent scalar draws is the sum of squared atom masses, proving the atomless assertion.

## Proof of response

For a pure draw define
$$
 F(h)=\log\alpha(e^{h\cdot s})-\log\Gamma(e^{h\cdot s}).
$$
For every boundary configuration the finite-volume Gibbs density relative to the free box lies between $e^{-2B_\Lambda}$ and $e^{2B_\Lambda}$, including its normalizer. Integrating over either exterior law gives $|F(h)|\le4B_\Lambda$ for **all** $h$. Also $F(0)=0$, $d=\nabla F(0)$ is the vector of component deviations and $\nabla^2 F$ is the difference of the two tilted covariance matrices. Thus for any $t>0$,
$$
 4 B_\Lambda\ge F(td)\ge
 t\|d\|^2-\tfrac12 t^2\|d\|^2
 \sup_{0\le u\le t}\|\operatorname{Cov}_{\Gamma_{ud}}(s_\Lambda^{\rm vec})\|_{\rm op}.
$$
Choose a draw with $\|d\|^2\ge\sum_i v_i$ (its mean), and $t=8B_\Lambda/\|d\|^2$. Continuity on this compact segment gives a maximum. Substitution gives
$$
 \max_{0\le u\le t}\|\operatorname{Cov}_{\Gamma_{ud}}((s_i)_{i\in\Lambda})\|_{\rm op}
 \ge\frac{\|d\|^2}{8 B_\Lambda}\ge\frac{V_\Lambda}{8 B_\Lambda}.
$$
Since $|d_i|\le 2$, the whole segment has sup norm at most $16B_\Lambda/V_\Lambda$. The positive Gaussian pieces ensure $B_\Lambda>0$ almost surely. The physical field increment corresponding to $h$ is $h/\beta$.

The pointwise spatial ergodic theorem gives a limit of $N^{-1}\sum_i v_i$ equal to the conditional mean given invariant events. It is positive almost surely on the translation-invariant mixed event by visibility. For $B_\Lambda$, truncate shapes at diameter $r$. The truncated contribution is bounded by the sum of the stationary integrable incident absolute strengths in the inside boundary layer of thickness $r$, hence has zero limiting density by subtracting two cube averages. The remainder per site has limsup at most the spatial mean of the incident tail, which decreases to zero almost surely by integrability. Under the extra moment condition one can sum expected incident tails over distances to the boundary, giving $\mathbf E B_\Lambda=O(N^{1-1/d_{\rm lat}})$ in lattice dimension $d_{\rm lat}$. Condition on mixing with probability $p>0$. For all large $L$ choose a common $a>0$ such that $V_\Lambda\ge a L^{d_{\rm lat}}$ with conditional probability at least $1-\delta/2$. If $\mathbf E B_\Lambda\le C L^{d_{\rm lat}-1}$ with $C>0$, Markov's inequality gives $B_\Lambda\le b L^{d_{\rm lat}-1}$ at the same confidence for $b=2C/(p\delta)$. On the intersection take $c_\delta=a/(8b)$.

This estimate does not place the witness at zero field, give a rate for the zero-field norm, or show that a pure sample cannot have comparable response. The existence question remains open.

The check tests the separating coefficients on all distinct positive two-spin marginals of denominator eight and a finite tilted mixture.

## Verification

Run `python -B check.py` with Python 3 and assertions enabled. [Recorded output](check_output.txt) · [Research log](log.md).
