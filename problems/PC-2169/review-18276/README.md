# PC-2169 · Cross-reference for the transport estimates and seven checks

Feng-Yuan Kuang and Huai-Ming Yu, [submission #5069](https://github.com/OpenRSI-Foundation/physics-commons/issues/5069). This note accompanies the [consolidated manuscript at the reviewed commit](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/manuscript.md). Thanks to Xiao Huang for [review #18276](https://github.com/OpenRSI-Foundation/physics-commons/issues/18276).

## A notation key for reading across sections

The aliases below are confined to this guide. Parenthesized codes are the equation labels in the reviewed version. Use the [concordance](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/concordance.tsv) when moving between the original files and the consolidated text.

| Here | Manuscript | Meaning and location |
|---|---|---|
| $w(t)$ | $w(t)$ | Square root of the signed spin second moment, equivalently the norm of the integrated current in the zero-momentum Hilbert space per site, §§3–4. No division by susceptibility. |
| $W_*(t)$ | $W(t)$ | Supremum of $w$ up to $t$, in (Y1), (Y12), (Y14). |
| $A(t)$ | $R(t)$ | Root mean square of $w$ up to $t$, comparable with $W_*(t)$ by (Y14). |
| $\ell$ | bare $R$ | A freely chosen length in the lower-bound test (Y1) or the primitive (P22). $W(R)$ evaluates a time maximum at the numerical scale $R$ in exchange-one units. |
| $\mathcal L$ | $L$ | Commutator generator on the infinite line in (Y12) and (P22). The ring size in §21 is $N$. |
| $\mu_J,\mu_{S,k}$ | $\mu_\kappa,\sigma_k$ | Current measure and momentum-$k$ spin measure. The frequency weight and discrete gradient in (F6) are needed to pass from one to the other. |
| $p_\uparrow,u_{\rm F}$ | $p$ | Up-spin probability in §§25–26, versus the real numerator in a Fourier argument $k=p/t$. A subscripted $p_i$ in the rational deformation is a field. |
| $\nu_{\rm fixed},\nu_{\rm end}$ | $\nu_\kappa,\nu_0$ | Fixed positive coupling parameter and the inverse-square endpoint have different orders of limits. The uniform endpoint velocity law in §§14–20 cannot be inserted into the fixed-parameter long-time estimate. |

## Following the powers through the two cutoffs

Take the thermodynamic limit first. Fix $\kappa>0$, zero field and infinite temperature, in units $J=1$. By unitarity $W_*(t)\le t\|\mathcal J\|$. For large $t$, (Y1) with any fixed admissible length also gives $W_*(t)\gtrsim1$. Thus one may use $\ell=b\sqrt{tW_*(t)}$ in (Y1), rounded down if necessary, with $b>0$ fixed small enough that $\ell\le t$. Monotonicity gives $W_*(\ell)\le W_*(t)$. Consequently

$$
 t\lesssim W_*(t)\left(\sqrt\ell+\frac{tW_*(\ell)}{\ell^{3/2}}\right)
 \lesssim t^{1/4}W_*(t)^{5/4}.
$$

This is the $3/5$ lower power for the maximum, transferred to $A(t)$ by (Y14). For the logarithmic limsup, suppose instead $W_*(t)\lesssim t^a$ eventually with $3/5<a<(3-\sqrt3)/2$. Choosing $\ell\asymp t^{1/(2-a)}$ in (Y1) gives $1\le a+1/[2(2-a)]$, a contradiction. This second argument controls a limsup, not a uniform lower power with that larger exponent.

The independent upper route in §7 integrates (P22) and gives $w(t)\lesssim\ell+t\ell^{-\eta}$, so $\ell\asymp t^{1/(1+\eta)}$ works there. The exponent loss in (P1) is $\gamma=\eta/(1+\eta)$. In particular the time-averaged current vector tends to zero, ruling out a zero-frequency current atom. This upper bound holds at each time. The separate sharp-time lower bound (Q1) is of order $\sqrt t$. The exact KPZ exponent remains open.

## Replay

[Commands, versions and output comparison](log.md) · [Complete replay transcript](replay.txt). The seven programs include the eighth-order longitudinal run. The longest-wave calculation has small last-digit changes at sizes 6–8. The largest printed residual over the displayed checks is $1.066\times10^{-14}$. All assertions passed. Neither the finite-field tests nor the floating-point calculations prove the infinite-volume estimates.
