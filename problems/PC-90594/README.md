# Inclination-dependent plane profiles for bipolaron no binding

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-90594](https://openrsi.foundation/openrsi-physics/commons/p/PC-090594/) · Research note. OpenAI Codex assisted with the derivation, writing and checks. Independent review is pending.

## Result and dependencies

In the $p^2=-\Delta$ convention my candidate upper bounds are

$$
 C^*\le 3.879,\qquad \nu_{\rm PT}\le 4.955.
$$

The proof retains the separating-plane estimates from [Qian and Yu #4970](https://github.com/OpenRSI-Foundation/physics-commons/issues/4970), [review #5296](https://github.com/OpenRSI-Foundation/physics-commons/issues/5296), with the improved inputs in [#5873](https://github.com/OpenRSI-Foundation/physics-commons/issues/5873), where the bounds were $3.93$ and $5$. I vary the offset distribution with plane inclination and use a rational adjustment of the radial transition. The optimization only discovers coefficients. The proof of the resulting inequalities uses exact arithmetic. The lower-side certificate at $2.3354$ in [#5124](https://github.com/OpenRSI-Foundation/physics-commons/issues/5124) and [review #5297](https://github.com/OpenRSI-Foundation/physics-commons/issues/5297) is separate. The exact thresholds remain open.

For electron separation $r$, let $B$ denote the energy of two separated polarons. We invoke two bounds on the normalized energy at $U=0$ from the above proofs.

* Globally the energy is at least $B-A\alpha^2$ with $A=7/3$ quantum or $33/50$ in the Pekar–Tomasevich (PT) functional. These use [Frank, Lieb, Seiringer and Thomas, Lemma 2](https://arxiv.org/abs/1004.4892) and the analytical $e_P\ge-11/100$ in #5873 §4 respectively.
* With Dirichlet support $a=n\cdot x_1-c>0$, $b=c-n\cdot x_2>0$, it is at least $B-\langle\alpha(1/a+1/b)/2\rangle$, by #4970 §1 or #5873 §5 in the quantum case. For PT use $(a+b)^{-1}\le (1/a+1/b)/4$ on the product of marginals and pay for the two self energies by their respective kinetic terms.

These are analytical inputs. Their underlying field-theoretic arguments are not re-certified here.

## Plane calculation

Use uniform probability on normals $n$ times Lebesgue measure in $c$. On the positive region set $v=(a+b)/r$, $u=a/(a+b)$, $z=u(1-u)$, and let

$$
 f(v,u)=\sum_{p=1}^4\sum_{m=1}^3 c_{pm} v^p z^m,\qquad
 N=\int_0^1\int_0^1 v f^2\,du\,dv,\qquad
 h_P=\sqrt{2/(Nr)}\,f .
$$

Extend by zero. As $v$ has density $1/2$ before restriction to positive values and $|dc|=rv\,du$, $\int h_P^2\,dP=1$. The signs of $f$ are immaterial. Write $L/r$ for the average plane cost without $\alpha$, and $M/r^2=\int|\nabla h_P|^2dP$ using both electron gradients. Thus $LN$ integrates $f^2/(2z)$ over the unit square. To compute $MN$ put $e=(x_1-x_2)/r$ and $H=f/2+vf_v$. After removing the factor $\sqrt{2/N}r^{-3/2}$ the gradients are

$$
 n(f_v+(1-u)f_u/v)-eH,\qquad
 -n(f_v-uf_u/v)+eH.
$$

Integrate the squared norms against $v\,du\,dv$ with $e\cdot n=v$. For clarity the bilinear entry between $(p,m),(q,j)$ uses $s=m+j$, $I_s=(s!)^2/(2s+1)!$, $U_s=I_{s-1}-4I_s$, $W_s=I_{s-2}-6I_{s-1}+8I_s$, $h=p+1/2$, $k=q+1/2$. The three entries for $N,LN,MN$ are

$$
 \frac{I_s}{p+q+2},\quad \frac{I_{s-1}}{2(p+q+1)},\quad
 \frac{2pq I_s+(pj+qm)U_s+mj W_s}{p+q}
 +\frac{2hkI_s-h(2qI_s+jU_s)-k(2pI_s+mU_s)}{p+q+2}.
$$

These follow by expanding the gradients and using $\int_0^1 z^s\,du=I_s$. Vanishing on both plane faces and $p\ge1$ ensure the displayed weak derivatives away from $r=0$, including bounded angular derivatives as $v\downarrow0$.

## Mixing and certificate

For $x=\alpha r$ set $t=x/(R+x)$, $u_0=(97+3t)/100$, $d=1-t+tu_0$ and $\tan^2\theta=t u_0/(1-t)$. Use multipliers $\cos\theta$ and $h_P\sin\theta$. The localization cost is $2\alpha^2(\partial_x\theta)^2+M\sin^2\theta/r^2$. Cross terms cancel by differentiating the normalization. Quantum field terms commute with the multipliers, while convexity of the positive Coulomb quadratic in the density bounds the PT energy below by the average localized energy minus the kinetic cost. As in #5873 §3, start with smooth compact tests away from $r=0$ on the field form core, then use form density. A cutoff around $r=0$ on a fixed smooth test costs $O(\epsilon)$ in squared gradient since the relative coordinate is three dimensional.

Writing the total energy deficit below $B$ in units $\alpha/r$, an upper bound before averaging is

$$
 F=\frac{A R t+Ltu_0+(M/R)(1-t)u_0}{d}
 +\frac{(1-t)^2(u_0+0.03t(1-t))^2}{2 R u_0 d^2}.
$$

The last term is $2x(\partial_x\theta)^2$ by logarithmic differentiation of $\tan^2\theta$. Use coefficients in row order, increasing $p$ first by row and $m$ within each row.

| Model | $R$ | Target $C$ for $F$ | Coefficients |
|---|---|---|---|
| Quantum | 2.1334 | 7.758 | −2, 8, −8, 56, −109, 137, −49, 431, −642, 15, −317, 1000 |
| PT | 3.3483 | 4.955 | −1, 8, −10, 43, −107, 163, −35, 403, −696, 11, −297, 1000 |

The attached rational certificate reconstructs $2 R u_0 d^2(C-F)$ of degree at most six from seven samples and converts to Bernstein coefficients. De Casteljau subdivision at the midpoint produces subintervals with strictly positive coefficients, proving positivity everywhere by the nonnegative partition of unity. Hence $U\ge C\alpha$ suffices in either case. Separation gives the opposite energy inequality by translating compactly supported one-polaron trials, including the phonon positions in the quantum case as in #5873 §3. Only the quantum convention divides $C$ by two for the reported threshold.

## Reproduction

Run `python -B check.py` and compare with [the recorded output](check_output.txt). See [research log](log.md) for scope and provenance.
