# PC-91041 · A single crossing and a nonexistence bound at activity 5/2

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091041/) · [Zhang and Cui, proposal #9310](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310) · [Their small-activity count and cutoff, Sections 4–10](https://github.com/DelicateNorman/nematic-bands/blob/d8a084bc0d19776c0db8fd305c4d4862682008ff/proof.md) · [Soga, #10138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10138) · [Soga's proof, Sections 2 and 6](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91041/solution.md) · [Physical background](https://arxiv.org/abs/2612.13780)

**Partial result.** Every admissible profile has exactly one zero $T$ of $x$ and satisfies $x'(t)<0$ for $0<t\le T$. Moreover
$$
 N(a)=0\quad\text{for all }a\ge5/2 .
$$
Zhang and Cui proved a cutoff of 84. Soga improved it to 7/2 and gave structural results on counts. Sections 1–3 below give an independent cutoff at four. Section 4 combines the first-crossing estimates with Soga’s shifted torque test, adding a lower bound on crossing time and a transverse-velocity correction to push the cutoff down to 5/2. It remains well above the reported numerical fold and does not exclude extra profiles below 5/2. The proof does not prescribe monotonicity of the radius or behavior of $x'$ after the first crossing.

## 1. The positive side

Use $R=1/\sqrt8$, $c=3/20$ and the question's $d=1+2|s|^2$. The torque $W=xy'-yx'$ satisfies
$$
 W'=-ay(r^2+cx)/d .
$$
It decreases strictly on positive intervals of $x$. A positive interval of $x$ with both endpoints zero is impossible because $W\le0$ at the left end and $W\ge0$ at the right. At a zero with $x'=0$ we have $x''=ay^2/d>0$. Since $x(0)>0$ and $x(\infty)=-R$, these observations give exactly one crossing, with $x'(T)<0$. Also $W>0$ on $[0,T]$, so $z=y/x$ increases strictly before $T$.

Write $b=x(0)$. We have $b<R$. Otherwise
$$
 x''=(8x^2-1)x+8xy^2+a y^2(1+4cx)/d
$$
precludes descent from $b$ to zero. For the equality case $b=R$ this follows also by differentiating twice at zero, giving $x''(0)=x'''(0)=0$ and $x^{(4)}(0)>0$ since $y'(0)>0$ by uniqueness.

Now $x''(0)<0$. If $x'$ first returns to zero at $t_0<T$, then $x''(t_0)\ge0$. On $x>0$ write
$$
 x''/x=-1+8r^2+a\, z^2 x(1+4cx)/d,\qquad
 d=1.045+0.6x+2x^2+1.64 y^2+0.72r^2 y^2 .
$$
For $r\le R$, the right side increases strictly in $x$ at fixed $z>0$ and in $z$ at fixed $x>0$. Indeed $d-x\partial_x d$ at fixed $z$ equals $1.045-2x^2-1.64 y^2-2.16r^2y^2>0$. Also $2d-z\partial_z d=2(1.045+0.6x+2x^2-0.72y^4)>0$. If $x''(t_0)=0$, then $r(t_0)<R$ and the strict positive $z$ derivative gives $x'''(t_0)>0$, contrary to $x'<0$ immediately before. If $x''(t_0)>0$, then $x$ starts increasing and the acceleration stays positive, first by this monotonicity while $r\le R$ and then directly for $r>R$ as $r=x\sqrt{1+z^2}$ increases. This also contradicts the crossing. Hence $x'<0$ up to and including $T$.

## 2. Speed matching across the zero

Assume $a\ge4$. Set $b_0=61/200$. On the negative side put $w=-x$. The equation becomes
$$
 w''=(8w^2-1)w+y^2\left(8w-a\frac{1-0.6w}{d}\right).
$$
At fixed $w$, $d$ increases with $y^2$, so the size restriction gives $d\le1.5-0.6w+0.18w^2$. The function
$$
 8w(1.5-0.6w+0.18w^2)/(1-0.6w)
$$
is increasing on $[0,b_0]$ and is less than four at $b_0$. Thus $w''\le (8w^2-1)w<0$ until $w$ reaches $b_0$. It must reach that level by the far limit, so the first transit is increasing. Multiplying by $2w'$ and integrating gives
$$
 x'(T)^2\ge b_0^2-4b_0^4.
$$

Before $T$, $x''\ge (8x^2-1)x$. Since $x'<0$,
$$
 x'^2\le (b^2-x^2)(1-4b^2-4x^2).
$$
Comparison at $T$ gives $b\ge b_0$ because $b^2-4b^4$ increases through $R$ from the left.

## 3. A test adapted to the positive half of the profile

For a function $\psi$ vanishing at $0,T$, positivity of $y$ in the interior gives
$$
 \int_0^T \left[\psi'^2-\left(1-8r^2+a(x+c-4cy^2)/d\right)\psi^2\right]dt\ge0 .
$$
This is the positive-solution identity used in the proposal, obtained by expanding $\int y^2((\psi/y)')^2$. Use $\psi=x\varphi$, with $\varphi=\sqrt{1-(x/b)^2}$. It vanishes at zero linearly since $x''(0)<0$, so the endpoint terms vanish. Integrating the $x''$ term by parts and using the other equation gives
$$
 \int_0^T x^2\varphi'^2\,dt
 \ge a\int_0^T x^2\frac{x+c+y^2/x}{d}\,\varphi^2\,dt .
$$
The right-hand quotient is at least $Q(x)=(x+c)/(1+2(x+c)^2)$. Indeed $d=1+2(x+c)^2+(1.64+0.72r^2)y^2$ and $x(x+c)(1.64+0.72r^2)<1$ on the allowed positive branch. Also $Q$ increases there.

Set $u=x/b$. The speed estimate gives $|u'|\le\sqrt{1-u^2}D(u)$, where $D(u)=\sqrt{1-4b_0^2(1+u^2)}$. Changing variables on the strictly decreasing branch bounds the numerator from above and denominator from below, yielding
$$
 a\le
 \frac{\int_0^1 u^4 D(u)\,du/\sqrt{1-u^2}}
      {\int_0^1 u^2\sqrt{1-u^2}\,Q(b_0u)\,du/D(u)}.
$$

For explicit bounds substitute $u=2v/(1+v^2)$, so $du/\sqrt{1-u^2}=2\,dv/(1+v^2)$ on $[0,1]$. Divide the interval into 512 equal pieces. On a piece $[l,h]$ write $u_-=u(l),u_+=u(h)$ and let $D_+$ be the square root at $u_-$ rounded up to a multiple of $10^{-9}$. Use the integrand bounds
$$
 \frac{2u_+^4D_+}{1+l^2},\qquad
 \frac{2u_-^2(1-u_+^2)Q(b_0u_-)}{(1+h^2)D_+}
$$
for the numerator from above and denominator from below respectively. The exact rational sums in the accompanying check give an upper bound below $0.332$ and a lower bound above $0.084$. Their ratio is less than four, the desired contradiction.

## 4. Intermediate activities and the transverse correction

Take $5/2\le a\le4$, and use the shifted torque of Soga, Sections 2 and 6. Set
$$
 h=6/25,\qquad p=14/25,\qquad T_*=\pi/(2p),\qquad
 D=369/200,\qquad Z=13/80 .
$$
We have $d\le D$ because $s=(-y,x)+c((0,1)-4yq)$ and the norm of the vector multiplying $c$ is at most one. Also $r^2\le Z$. Indeed at a global maximum above $R$ the second derivative of $r^2$ gives
$$
 8r^2-1\le ac y^2(1-4r^2)/(r^2d)\le 3a/40,
$$
using $q\cdot s=cy(1-4r^2)$. Such a maximum exists by the limit, with reflection valid at the center.

### 4.1. Delay of the crossing

With $b_1=11/50$, repeat Section 2 up to level $w=b_1$, using instead $d\le 1+2c^2-4cw+2w^2+(1.64+0.72Z)(Z-w^2)$. This gives $8wd<(5/2)(1-4cw)$ for $0\le w\le b_1$, since $w$ times this upper bound increases and the endpoint satisfies the strict inequality. Hence $b\ge b_1$. The positive-side speed estimate and Jensen's inequality now give
$$
 T\ge\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-4b^2(1+\sin^2\theta)}}
 \ge\frac{\pi}{2\sqrt{1-6b_1^2}}>1.86 .
$$
Throughout $-h\le x<0$ we have $x''>0$. For $r\le R$ this is immediate, and otherwise
$$
 x''\ge a\left[(1/8-h^2)(1-4ch)/D-3h/40\right]>0.
$$
The first passage from zero to $-h$ therefore has $-x'\le1/4$ by Section 2's positive-side speed estimate at zero. The hit must occur by the far limit, so its time exceeds $1.86+4h>T_*$. On that passage $t\ge1.86-4x$.

### 4.2. A test and two bounds on the velocity term

Define
$$
 W_h=(x+h)y'-yx',\qquad H_h=h(1-8r^2)+a\frac{(x+h)(x+c)+(1-4ch)y^2}{d}.
$$
Then $W_h'=-yH_h$. As in Soga's test put
$$
 F=W_h\sin(pt)-p(x+h)y\cos(pt),\qquad
 \frac{F'}{y\sin(pt)}=p^2(x+h)-H_h-2p x'\cot(pt)
$$
for $0<t<T_*$. We now bound the last term above by a function $P(x,z)$ with $z=y^2$.

For $x<0$ put $v=\max(0,11/7-p(1.86-4x))$. Take $P=pv/(2-v^2)$ because $0\le\pi/2-pt\le v<1$ and $\tan v\le v/(1-v^2/2)$.

For $x\ge0$ all preceding points have nonnegative $x$. We have $y''\le0.3y$ there since $x+c-4cy^2\ge0$. Thus for $0\le s\le t$,
$$
 y(s)\ge y(t)\frac{\sinh(\sqrt{0.3}\,s)}{\sinh(\sqrt{0.3}\,t)}
$$
by the one-dimensional maximum principle with these endpoint values. The ratio at $s=ut$ decreases with $t$ for $0<u<1$ because $v\coth v$ increases. Now $\sqrt{0.3}\,t\le31/20=:j$, $\sinh j<2.3$ and
$$
 \int_0^t y(s)^2\,ds\ge t z\,\frac{j^2/3+j^4/15}{(2.3)^2}> t z/5
$$
by the first two terms of the positive series of $\sinh^2$. With $M=0.1361>1/(3\sqrt6)$ we have $x''\ge-M+(5/2)y^2/D$. Hence
$$
 -x'(t)/t\le M-z/(2D),\qquad t^2\ge 2(b_1-x)_+/M.
$$
Use $v\cot v\le1-v^2/3$ on $[0,\pi/2]$, obtained by differentiating $(1-v^2/3)\sin v-v\cos v$. It follows that we can take
$$
 P=2\max(0,M-z/(2D))\left(1-\frac{2p^2(b_1-x)_+}{3M}\right).
$$

### 4.3. Rational certificate

The accompanying check proves
$$
 H_h>p^2(x+h)+P(x,z)
$$
on both rectangles $-h\le x\le0$ and $0\le x\le0.354$, $0\le z\le Z$, clipped to $x^2+z\le Z$, using the corresponding branch on each. This suffices because $x\le b<R$ for $x\ge0$. On each box use separate extrema for $x,x^2,z$, cap the upper bound of $r^2$ by $Z$, and use
$$
 d=1+2c^2+4cx+2x^2+(1.64+0.72r^2)z.
$$
Bound the numerator of the rational term from below after expanding the quadratic in $x$. For a nonnegative bound use $a=5/2$ and the upper denominator, otherwise $a=4$ and the lower denominator. Each $P$ is bounded above at the upper $x$ and lower $z$ endpoints. The script clips the upper $z$ endpoint, discards boxes outside the disk and bisects unresolved boxes along a longer side. It certifies 382 boxes with maximum depth 12.

In particular $H_h>0$ up to the first hit of $-h$. Since $W_h\ge0$ at the hit, $W_h(T_*)>0$. Yet $F(0)=0$ and $F'<0$ on $(0,T_*)$, contradicting $F(T_*)=W_h(T_*)$. This proves the improved cutoff.

Run `python -I -B -X utf8 check.py`. The rational bounds are part of the proof. No continuation or shooting data are used.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
