# PC-3309 · A sharper helix lifetime and stability to an initial defect density

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003309/) · [earlier note #4595](https://openrsi.foundation/openrsi-physics/commons/r/PCR-4595/) · [related result #6975](https://openrsi.foundation/openrsi-physics/commons/r/PCR-6975/)

**Partial improvement.** Retain the rotated notation and dimensionless time of [the earlier proof, §§2–4](../submission/solution.md). Let $d=1-\cos q$, $u=\sqrt{2d/(1+\cos q)}$, $q=2\pi/\lambda$, and $\tau_h$ be the first time the contrast is at most a fixed $-1<h<1$. For the pure helix,
$$
 \liminf_{\lambda\to\infty}\frac{\tau_h}{\lambda^2\log\lambda}
 \ge \frac{1}{2\pi^2 K_*}=0.02641498\ldots,\qquad
 K_*=\frac{4(a+a^{-1})+(1+\sqrt{1+4a^2})/(2a)}5,\quad a=11/10 .
$$
The previous coefficient was $0.02633625\ldots$. The mechanism is a weighted tangent to a disk constraint. The bound is one-sided.

### Energy and initial errors

The argument below also covers translation-invariant rotated initial states with down density $n_0$ and initial bond energy $c/4+\delta$ in units of $J$, where $c=\cos q$. Put $\epsilon=|\delta|/d$ and assume $\epsilon\le1$. This permits nonzero initial errors. In the earlier notation $p+b=n$ and the two exact identities become
$$
 x^2=(p-\Re R)/2-\Re w-\delta/d,\qquad
 |\dot n|/d=|\Im(R+w)|.
$$
Indeed the rotated energy is $c/4-Ae+d(p-\Re R)/2-d\Re w$, with $A=(1+c)/2$ and $x^2=Ae/d$. The original estimates on the odd term apply unchanged, by purification if necessary. Put $v=\min(b,4p_2)$ and $f=(p-\Re R)/2-\delta/d$. Then
$$
 |w+2v|^2\le4v(v+f),\qquad
 |\Im w|\le a v+(v+f)/a .
$$
For $v=0$ use $f=x^2$. Combining the real and imaginary coefficients of $R$ gives
$$
 |\dot n|/d\le A_a v+p/(2a)+\sqrt{1+1/(4a^2)}\,|R|+\epsilon/a,
 \qquad A_a=a+a^{-1}.
$$

### Closure

Let $y=\sqrt{n+u+\epsilon}$. The block estimate (7) of the earlier proof with block parameter $\lceil1/(4\sqrt u\,y)\rceil$ gives $|R|\le p+2\sqrt u(y+x)$. The energy identity and $|w|\le2x\sqrt b$ give
$x\le\sqrt b+\sqrt{b+(p+|R|)/2+\epsilon}\le y+\sqrt{2y^2+yx}$.
It follows that $x\le 7y/2$, $|R|\le p+9\sqrt u\,y$ and $|p_2-p|\le7\sqrt u\,y$ as before.
Set $B_a=(1+\sqrt{1+4a^2})/(2a)$. Since $A_a>B_a$,
$$
 A_a v\le K_* b+4(A_a-K_*)p_2,\qquad 4(A_a-K_*)=K_*-B_a .
$$
Consequently $|\dot n|/d\le K_* n+13\sqrt u\,y+\epsilon/a$ (the sum of the two error coefficients is below 13). Integration gives
$$
 1-C(q,\tau)=2n(\tau)\le
 2(1+14/K_*)^2(n_0+u+\epsilon)e^{K_*d|\tau|}.
$$
The finite-size bound passes to the local thermodynamic limit exactly as in §6 of the earlier proof. For the pure helix $n_0=\epsilon=0$ and $u\sim q/\sqrt2$. More generally if $n_0+\epsilon=O(q^\alpha)$ for fixed $\alpha>0$, multiply the stated lifetime coefficient by $\min(1,\alpha)$. No matching upper bound or prediction for the complete contrast profile is claimed.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
