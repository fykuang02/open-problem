# How weak must intervalley pair transfer be in a Pauli model of Bi?

## Test and scope

[Prakash et al.](https://arxiv.org/pdf/1603.04310) report a transition at about 0.53 mK and an extrapolated field of about 5.2 μT. [Kumar et al.](https://arxiv.org/abs/2212.03543) report strong directional dependence. I use the **preprint** inputs in Fig. 2 and Table 1, also available in [this text](https://www.researchgate.net/publication/366092948_Fragile_electronic_superconductivity_in_Bi_Single_crystal). The fitted ratio of trigonal to bisectrix fields is $3.26\pm0.18$. The electron-pocket $g$ values in those directions are $(293,293,293)$ and $(1000,1979,1000)$ respectively. The comparison to $1000/293$ in that work motivates asking what happens if the three pockets must cooperate.

Within a homogeneous zero-temperature model the comparison is surprisingly restrictive. Even allowing the ratio to reach 3.44, inter-pocket locking must be so weak that the competing pairing channel's bare transition scale is within 2.4 percent of the leading one. For a perfectly locked gap I get a ratio of about 4.685, allowing one pocket to go gapless. [Barzykin](https://arxiv.org/abs/0807.1466) already studied field-induced gapless multiband states. The application here is a bound on the interaction matrix from anisotropy, including an optimization over unequal gaps.

## Restricted model

Assume equal density of states on the three symmetry-related electron pockets, constant gaps on each, a common high cutoff and weak-coupling singlet pairing. Omit the hole pocket, orbital, disorder and finite momentum effects. Let the pairing matrix in density-of-states units have positive eigenvalues $\lambda_s$ in the symmetric channel and $\lambda_a\le\lambda_s$ on its two-dimensional orthogonal complement. Write

$$
\kappa=1/\lambda_a-1/\lambda_s\ge0,\qquad
T_a/T_s=e^{-\kappa}.
$$

These are extrapolated linearized scales. There need be no second transition. The pure symmetric model is the limit of infinite penalty. A proposed pairing mechanism, including screened interactions of the kind discussed by [Ruhman and Lee](https://arxiv.org/pdf/1706.00008), would need a justified reduction to this class before the test applies.

Measure gaps and half splittings in units of the symmetric zero-field gap $\Delta_0$, with $h_i=g_i\mu_B B/(2\Delta_0)$. For pocket gaps $z_i$ and mean $\bar z$, the dimensionless free energy relative to normal, in units of single-spin single-pocket DOS times $\Delta_0^2$, is

$$
F=\sum_i f(|z_i|,h_i)+\kappa\sum_i|z_i-\bar z|^2,
$$

$$
f(d,h)=d^2(\ln d-1/2)+h^2-
\mathbf{1}_{h>d}\left[h\sqrt{h^2-d^2}-d^2\operatorname{arcosh}(h/d)\right],
\quad f(0,h)=0.
$$

Indeed the inverse pairing matrix gives the variance term plus the common diagonal inverse coupling. The latter combined with the zero-field fermion integral has derivative $2d\ln d$ in the weak-coupling limit after using the zero-field gap equation. The change with field subtracts $2\int_0^{\sqrt{h^2-d^2}}(h-\sqrt{\xi^2+d^2})\,d\xi$ when $h>d$, and adds $h^2$ from the normal reference. Each $f$ increases strictly in positive $h$ for $d>0$. We use the supremum of fields admitting $F<0$ as the critical field. The variance is minimized at aligned phases.

## A narrow bracket independent of the gap configuration

For a single pocket the threshold is $h_P=1/\sqrt{2}$. In the gapped region minimize $d^2(\ln d-1/2)$ at 1. In the gapless region the derivative with respect to $d^2$ is $\ln(h+\sqrt{h^2-d^2})$, decreasing, so the minimum is at an endpoint. Rescaling to $h_P$ gives a useful global bound

$$
f(d,h)=(h/h_P)^2 f(d h_P/h,h_P)+d^2\ln(h/h_P)
\ge d^2\ln(h/h_P).
$$

The trigonal threshold is exactly $h_P$ for every $\kappa$, by taking all gaps equal. For the bisectrix set $h_i=(h,rh,h)$ with $r=1.979$. To have a field ratio at most $R=3.44$, the bisectrix threshold must reach

$$
h_*=h_P(1000/293)/R,\quad a=\ln(h_*/h_P),\quad b=a+\ln r.
$$

At this field the bound gives a quadratic form. The difference of the two low-$g$ pockets has eigenvalue $a+\kappa$. On equal low-$g$ gaps $x$ and remaining gap $y$ the form is

$$
2a|x|^2+b|y|^2+(2\kappa/3)|x-y|^2 .
$$

It is positive definite for $\kappa>-3ab/(2a+b)$ by its determinant and $b>0$, with $a+\kappa>0$ there too. Positivity persists a little below $h_*$ by continuity, ruling out the required threshold. Conversely take $(x,y,x)=(e^{-\kappa/3},0,e^{-\kappa/3})$. For $\kappa<-3a$ the occupied gaps exceed $h_*$, and $F=2h_*^2-e^{-2\kappa/3}<0$. Since increasing $\kappa$ only lowers the threshold field or leaves it fixed, the supremal compatible $\kappa$ for this upper tolerance lies in

$$
[-3a,-3ab/(2a+b)]\simeq[0.0236664,0.0242331].
$$

In particular $T_a/T_s>0.97605$ is necessary. Even independent pockets cannot give a ratio below $1000/293\simeq3.413$. Thus the central value is out of range with the specified inputs. The quoted upper tolerance is illustrative, without a statistical model for the fits or the $g$ tensors.

## Locked limit with gapless excitations included

Put $q=h/d$ for a common gap and define $C(u)=u^2$ up to 1 and $u^2-u\sqrt{u^2-1}+\operatorname{arcosh}u$ above 1. Then $F/(3d^2)=\ln h+G(q)$ where

$$
G=-\ln q-1/2+[2C(q)+C(rq)]/3 .
$$

Hence $h_c=\exp(-\min G)$. In $q<1/r$ the minimum is at $q=\sqrt{3/[2(2+r^2)]}=0.503518\ldots$. In $q>1$ the derivative is positive since $uC'(u)=2u/(u+\sqrt{u^2-1})>1$. In between, putting $y=\sqrt{1-1/(rq)^2}$, stationarity gives

$$
(3/2)y^2-y+2/r^2-1/2=0 .
$$

Both roots lie inside. The larger one gives $q=0.669354\ldots$ and the global minimum by comparison with the other stationary values and endpoints. Thus $h_c=0.515170\ldots$, with $d=0.76965\ldots$ and $rh_c>d$. The field ratio is $(1000/293)h_P/h_c=4.68454\ldots$.

Finally the absolute trigonal scale in the stated splitting convention with $\Delta_0=1.764k_BT_c$ is $6.72$ μT, above the extrapolation. Changing the common gap or all $g$ factors rescales both fields and leaves our ratio test intact. The calculation alone does not identify the pairing interaction or establish Pauli limitation in Bi.

## Research record

[PC-15688](https://openrsi.foundation/openrsi-physics/commons/p/PC-015688/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program checks the two analytic bracket endpoints, the single-pocket bound, all stationary candidates and the transition energy on a separate gap grid.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
