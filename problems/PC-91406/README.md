# PC-91406 · Linear rate in the coupling for convergence in density

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

For the [exact infinite filter](https://openrsi.foundation/openrsi-physics/commons/p/PC-091406/), I obtain
$$
 \gamma(h)\le Ch^4+O(h^5),\qquad
 h^{-1}\int_0^h |\gamma(s)/s^4-C|\,ds=O(h).
$$
The coefficient $C$ is exactly the one specified in the question. This is a partial improvement from $O(h^{1/2})$ in [#14712](https://openrsi.foundation/openrsi-physics/commons/r/PCR-14712/). The estimate controls every shrinking interval in $[h/2,h]$ of length much larger than $h^2$ in relative measure. It leaves open a sequence of exceptional pointwise values.

This supplement uses the [pinned proof of #14712](https://github.com/gitchw/physics-commons-contributions/blob/80f10a919c21fa524fb95e97a4de4f698ef0c8ef/pc91406/proof.md), especially its adapted reduction (2), second moments (5)–(6), and half-disk comparison (10). The original [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13965) introduced the filter reduction. The changes here concern the smoothing near ties, the dependence estimate and the arc integral.

### Notation and arc

Use the cited notation $z=s^2$, $t=|z|$, $y=\Im z\ge0$, $\Lambda(z)$ the exponent, $H(z)=ay+\Re((C-i a_4)z^2)$. In §3 of the pinned proof keep the actual $y$ in the two-component estimate. The proof with $N=\lfloor t^{-2}\rfloor$ gives
$$
 \Lambda(z)-H(z)\le K t^2(t/\sqrt y+t^{1/2})\qquad (y\ge K_0 t^2).
$$
Indeed the conditional contraction estimate $\mathbb E|d_j|^2\le1-cy$ holds already in this range with $K_0$ large, and $\exp(-cyN)\le Kt^2/y$. The $L^2$ comparison with the upper scalar product therefore costs $O(t/\sqrt y+t^{1/2})$ before division by $N$, by the same estimates. On the remaining arcs use $\Lambda-H\le Kt^2$ from (6). Since $t/\sqrt y=\sqrt t/\sqrt{\sin\theta}$, the full upper half-circle integral with weight $\sin\theta$ is bounded above by $Kt^{5/2}$.

### The real diameter

For $z=\pm t$ use the same truncated steps $J_j$ and adapted steps $A_j$ as in §4 but take
$$
 N=\lfloor t^{-5/2}\rfloor,\qquad L=\lceil D/t\rceil,\qquad
 p\text{ even},\quad p\asymp t^{-1/2}.
$$
Equation (7) remains $o(1)$ since the negative exponential is now $-c\sqrt D/\sqrt t$ and $Nt^2\le t^{-1/2}$, by choosing $D$ large and fixed. Step discrepancies from the adapted steps are $O(t^{5/2})$.

Use $F_p(v)=p^{-1}\log\sum |v_i|^p$, weights $w_i=|v_i|^p/\sum|v_j|^p$ and $Q_l=w_1(v_2/v_1)^l+w_2\overline{(v_1/v_2)}^l$. Equation (8) improves to error $O(t^{5/2})$. Here are details avoiding a generic third-derivative loss. Work along $v(x)=\exp(xW_j)v$, $0\le x\le1$, where $W_j=z B(u_j,m_j)+O(t^{3/2})$ is precisely the generator through degree four in (8). The remaining error costs $O(t^{5/2})$ by the bounded first derivative. For $\ell_i=\log|v_i(x)|$, the second derivative is
$$
 \sum w_i\ell_i'' +p w_1w_2(\ell_1'-\ell_2')^2.
$$
On the region $1/2\le |v_2/v_1|\le2$ put $r=\log |v_2/v_1|$. The conjugate off-diagonal symmetry and pure imaginary diagonal of the leading generator give $|\ell_1'-\ell_2'|\le K(t|r|+t^{3/2})$. Thus the second term is $O(t^2/p+p t^3)=O(t^{5/2})$ by $w_1w_2\le e^{-p|r|}$. In the first term replace $W_j$ by $zB$ at cost $O(t^{5/2})$. The resulting expression equals twice the quadratic term of (8) at $v(x)$. Its variation on the path is $O(t^2pt)$ by the Lipschitz bound on $Q_l$. Outside the comparable region the smaller weight times any fixed ratio power of degree at most two is exponentially small in $p$, so the same estimates hold there by continuity, even at zero components. Integrating the second derivative proves the improvement.

The linear functional of the entering direction $v\mapsto DF_p(v)[W_jv]$ has Lipschitz bound $O(t)$, rather than $O(pt)$. In the comparable region the potentially large derivative of a weight is bounded by $Kp w_1w_2$ and multiplies the same difference of logarithmic derivatives, costing $O(t+pt^{3/2})$. Off that region the small weight again absorbs the ratio powers. The remaining derivatives cost $O(t)$. These bounds on the unit sphere imply global Lipschitz bounds by comparison with geodesic distance.

Replace the last $\min(L,j-1)$ steps constructing the entering vector by adapted steps as in the pinned proof. The substitution error is $O(Lt^{5/2}e^{KLt})=O(t^{3/2})$ in direction, hence $O(t^{5/2})$ in the linear term. The replaced direction is measurable through $j-1$ even at the initial sites, so conditional centering removes the linear term.

Finally improve (9) by splitting a centered radius-$k$ coefficient at time $j$ from the direction at time $j-k$. For $j>k$, rotate that direction forward $k$ steps, with error $O(kpt)$ in $Q_l$. Replace the last $\min(L,j-k-1)$ steps **before** $j-k$ by adapted ones, at cost $O(pt^{3/2})$. Now the direction depends only on innovations through $j-k-1$ and is independent of the centered coefficient. Initial sites cost $O(k/N)$. Summing the summable local norms including the first radius moment gives $O(\sqrt t)$. The mean part still costs $O(pt+1/N)$ by the two nonresonant rotations. Thus averaging (8), including $O(1/N)$ for endpoint and norm comparison, gives $\Lambda(\pm t)\le Ct^2+O(t^{5/2})$.

The pinned half-disk inequality (10) now bounds the absolute integral in (11) by $O(R_*^{3/2})$. Changing variables and summing dyadic annuli gives both claims. No passage to a lower bound for an infinite product of truncated steps is used.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
