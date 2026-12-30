# PC-6405 · All fixed even moments and the first kurtosis correction in folded XXZ

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006405/) · [related result #7511](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7511/) · [earlier note #12072](https://openrsi.foundation/openrsi-physics/commons/r/PCR-12072/)

**Partial result.** We use the microscopic folded-current formula of [Ishiyama et al.](https://arxiv.org/abs/2609.37512) and the determinant estimates and notation of [our previous analysis, §§1–4](../README.md). The order of limits, current normalization and infinite-temperature state are the same. Chen's #7511 predicted the fourth-moment consequence with a remainder left to justify. Here the error after summation is controlled for every fixed even moment. The argument does not derive finite-$\Delta$ screening at fixed anisotropy.

Put $c=3/(16\pi)$ and $I_\nu=c^{-(1+\nu)/2}/(2\Gamma((1-\nu)/2))$. For each integer $k\ge1$,

$$
 \mathbb E Q_t^{2k}=\frac{2(2k)!}{3^k}
 \left[I_{-k-1}t^{k/2}-\frac{7(k-1)}{24}I_{-k}t^{(k-1)/2}\right]+O_k(t^{k/2-1}).
$$

In particular the fourth moment is $t/(2\pi)-7\sqrt3\sqrt t/(18\pi)+O(1)$. Dividing by the squared variance yields
$$
 \gamma_4=\frac{3\pi}2-3-\frac{7\sqrt3\pi}{6\sqrt t}+O(t^{-1}).
$$

### Why the moment summation works

A uniform additive error per bin cannot be summed against powers of the current. Instead replace the determinant factor *before* the spin sum, as in §2 of the earlier note. At fixed word length $n$ the nonnegative spin weights have absolute moment of order $2k$ at most $C_k(1+n)^k$. Indeed the sign $s$ is toggled with probability $1/3$, otherwise the increment is $s/2$. Adding the change of the corrector $s/2$ makes this a martingale increment (conditional mean $s/3-s/3=0$). The increments and endpoint corrections are bounded. Apply the bounded-increment tail inequality and integrate. Restricting to either parity only discards positive weights. The finitely many endpoint choices cost a constant.

Use $h=t^{-1/2}$ and $z=h+iv$. The exponential tails in §1 still dominate these extra fixed powers, including for $n>h^{-1}\log^2 t$. In the central window the replacement
$(p+q_1\nabla)^d f_x\mapsto p^d$ for $d\le2$ has absolute error at most
$C t^{-1}(1+nh+|v|/h)^C$ after extracting the common factors. In detail, §2 gives terms $tz^4,xz^3,x^2z^2/t$ and the once and twice differenced terms multiplied by $O(1/|z|)$ and $O(1/|z|^2)$, respectively. Each has this bound since $x\le n/2$ and $|z|\ge h$. The logarithmic remainders there are smaller by an extra half power of $t$ up to logarithms. With $e^{-nh/2}$ from the word length and a Gaussian in $v/h$, the integrated total error is
$O_k(t^{-1}h\sum_{n\ge0}(1+n)^k e^{-nh/4})=O_k(t^{k/2-1})$.

### Two poles suffice

From §3 the symmetrized coefficient for $j\ne0$ after replacement is $A(z)e^{-\beta(z)|j|}$ with
$$
 A(z)=\sqrt3 z^{-1/2}(1+7z/16+O(z^2)),\qquad
 \beta(z)=-2\log L=\sqrt{3z}(1+7z/48+O(z^2)).
$$
The zero bin vanishes from every positive moment. For $\Re\beta>0$ near zero,
$$
 \sum_{j\ge1}j^{2k}e^{-\beta j}
 =\partial_\beta^{2k}(e^\beta-1)^{-1}
 =(2k)!\beta^{-2k-1}+O_k(\beta).
$$
The constant term drops and the regular part apart from that constant is odd. Multiplying by $2A$ yields the two poles of orders $k+1,k$ above, since $7/16-(2k+1)7/48=-7(k-1)/24$. The remainder is $O_k(|z|^{1-k})$ on the contour. Integration against $e^{ctz^2}dz/(2\pi i)$ on this window and Gaussian extension of the two poles gives the claimed formula. All constants may depend on fixed $k$.

### Transfer to growing but finite anisotropy

The normalized Schatten estimate of §5 gives $\|U_\Delta-U_F\|_4\le C t^{3/2}/\Delta$ on a radius-$O(t)$ box in the Ising interaction picture. Put $E=U_\Delta-U_F$. In the product basis multiply the transition probabilities by $(S_i-S_f)^{2k}$ for left spin $S$. The cross term costs at most $2\|E\|_2(\mathbb E_F Q^{4k})^{1/2}=O_k(t^{k/2+3/2}/\Delta)$. The squared error costs at most $C_k\|S\|_{4k}^{2k}\|E\|_4^2=O_k(t^{k+3}/\Delta^2)$ by $|S_i-S_f|^{2k}\le C_k(|S_i|^{2k}+|S_f|^{2k})$ and the tracial independent-spin moments. Box removal costs an exponentially small error. Indeed pass through successively larger boxes, where the per-bin characteristic-function error is exponentially small in the radius by §5 and the finite-box range of the charge grows only linearly in that radius.

For $k=1,2$ the respective coefficients at relative order $t^{-1/2}$ (zero for $k=1$) therefore persist when $\Delta/t^{9/4}\to\infty$. No claim is made about the optimal joint window. The fourth-moment result uses the original determinant bounds as inputs, not an independent rederivation of the microscopic formula.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
