# Local visibility and a response constraint on mixed metastate samples

Feng-Yuan Kuang (Huazhong University of Science and Technology)
[PC-004162](https://openrsi.foundation/openrsi-physics/commons/p/PC-004162/) · OpenAI Codex assisted with research, proofs, writing and checks.

## Scope

The construction in [Titov, #355](https://github.com/OpenRSI-Foundation/physics-commons/issues/355) uses only two shapes. The [scope decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/2119) restores independent Gaussian components on every finite set as in [Read](https://arxiv.org/pdf/2406.13071). Here are two necessary conditions in this setting. They apply to any nonpure metastate sample, including a Type b state. They do not settle existence.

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
Let $\Gamma_h$ be the tilt of $\Gamma$ by $\exp(\sum_{i\in\Lambda}h_i s_i)$. Then
$$
 K_\Lambda=\sup_{h\in\mathbb R^\Lambda}
 \|\operatorname{Cov}_{\Gamma_h}(s_\Lambda^{\rm vec})\|_{\rm op}
 \ \ge\ \frac{\sum_{i\in\Lambda} v_i}{8 B_\Lambda}.
$$
In fact the lower bound can be witnessed along straight segments starting at zero with endpoint sup norm tending to zero (up to an arbitrarily small relative loss). Here $B_\Lambda=o(N)$ and the numerator has positive limiting density. If additionally $\sum_{Y\ni0}\operatorname{diam}(Y)\mathbf E|J_Y|<\infty$, the lower bound grows at least linearly in side length in probability conditional on mixing, in the sense of a positive lower quantile for every fixed confidence. Thus a uniform susceptibility bound in even a vanishing neighborhood of fields of the scale specified below excludes such samples.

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
Choose a draw with $\|d\|^2\ge\sum_i v_i$ (its mean), and $t=8B_\Lambda/\|d\|^2$. Rearranging gives the stated bound with endpoint sup norm at most $16 B_\Lambda/\sum_i v_i$. The positive Gaussian pieces ensure $B_\Lambda>0$ almost surely. Equivalently the same response is obtained for physical field increments divided by $\beta$.

The pointwise spatial ergodic theorem gives a limit of $N^{-1}\sum_i v_i$ equal to the conditional mean given invariant events. It is positive almost surely on the translation-invariant mixed event by visibility. For $B_\Lambda$, truncate shapes at diameter $r$. The truncated contribution is bounded by the sum of the stationary integrable incident absolute strengths in the inside boundary layer of thickness $r$, hence has zero limiting density by subtracting two cube averages. The remainder per site has limsup at most the spatial mean of the incident tail, which decreases to zero almost surely by integrability. Under the extra moment condition one can sum expected incident tails over distances to the boundary, giving $\mathbf E B_\Lambda=O(N^{1-1/d_{\rm lat}})$ in lattice dimension $d_{\rm lat}$. Markov's inequality and positivity of the limiting variance density give the quantile claim on a mixed event of positive probability.

This detects sensitivity to specially chosen fields. It does not give divergence at the original disorder or on a fixed fraction of the resampling law. No uniform covariance bound follows from summable first moments alone.

The check tests the separating coefficients on all distinct positive two-spin marginals of denominator eight and a finite tilted mixture.

## Verification

Run `python -B check.py` with Python 3 and assertions enabled. [Recorded output](check_output.txt) · [Research log](log.md).
