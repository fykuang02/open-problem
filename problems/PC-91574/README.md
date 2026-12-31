# Residue and Bessel bounds for Josephson critical-current ambiguity

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91574](https://openrsi.foundation/openrsi-physics/commons/p/PC-091574/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This is a research note for expert review.

For the sharp asymptotic constant I obtain
$$
 \boxed{\quad 0.5055< C=\lim_{n\to\infty} n^2D_n\le0.6000 .\quad}
$$
[Zhang and Cui, #15731](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731) gave [the original bounds](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md). [Soga, #15834](https://github.com/OpenRSI-Foundation/physics-commons/issues/15834) proved existence, computability and $0.3905<C\le1.125$. I use [Soga's theorem, Eq. (1)](https://github.com/gawakkyu0603-bit/physics/blob/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91574/proof.md). For $g_u(s)=\sqrt{u/(u+s^2)}$, let $V(u)$ be the minimum $v\ge u$ for which
$$ g_u\le F\le g_v \ \text{on the real line},\qquad |F(z)|\le e^{2|\Im z|} $$
for a real even entire $F$. Then $2C=\sup_{u>0}(V(u)-u)$. My lower bound uses a residue test with four displaced zeros. The upper bound modifies Soga's integral construction with a Bessel kernel.

## An obstruction at one parameter

Set $u=.184$, $v=1.195$, $a_j=(2j+1)\pi/4$ for $j\ge0$ and take
$$ (b_1,b_2,b_3,b_4)=(2.217,3.849,5.444,7.028),\qquad b_j=a_j\quad(j>4). $$
Form the odd entire function
$$
 W(z)=\frac{z\cos(2z)}{1-z^2/a_0^2}\prod_{j=1}^4\frac{1-z^2/b_j^2}{1-z^2/a_j^2}
 =z-h z^3+O(z^5),\qquad
 h=2-a_0^{-2}+\sum_{j=1}^4(b_j^{-2}-a_j^{-2}).
$$
Fill removable singularities. Its other zeros are precisely the simple $\pm b_j$, and $W'(b_j)$ has sign $(-1)^j$.

Suppose the sandwich exists. Then $F(0)=1$ and $-F''(0)/2\ge1/(2v)$ by the upper constraint. Also $|zF(z)|\le\sqrt v e^{2|\Im z|}$ by the real bound and the growth observation of Soga §2 (apply the maximum principle with a decaying rational factor in each half-plane). Integrate $F(z)/(z^2 W(z))$ on squares with sides at real and imaginary coordinates $\pm m\pi$, $m$ a large integer. There $|W(z)|\gtrsim e^{2|\Im z|}/|z|$, so the integral tends to zero. The residue at zero is $F''(0)/2+h$. Absolute convergence at the other poles follows from $F(b_j)=O(1/b_j)$ and $1/W'(b_j)=O(b_j)$. Hence
$$
 \frac1{2v}\le -\frac{F''(0)}2
 =h+2\sum_{j\ge1}\frac{F(b_j)}{b_j^2 W'(b_j)}
 \le h+2\sum_{j\ge1}\frac{g_{w_j}(b_j)}{b_j^2 W'(b_j)},
 \qquad w_j=\begin{cases}u&j\ \text{odd},\\v&j\ \text{even}.\end{cases}
$$
The last expression is **less** than $1/(2v)-10^{-5}$, a contradiction. The supplied rational check uses $10^4$ nodes. For $j>4$ each factor in the product at $a_j$ exceeds 1, so $|W'(a_j)|\ge2a_0^2/a_j$ and a positive summand including factor 2 is at most $\sqrt v/(a_0^2 a_j^2)<1/j^2$. The tail is bounded by $10^{-4}$. For $j\le4$ differentiation replaces the vanishing numerator and prefactor $z\cos(2z)$ together by $-2\cos(2b_j)$. The code encloses $\pi$ by Machin's formula, the four cosines by Taylor bounds, and square roots by integer square roots. Consequently $V(.184)>1.195$ by attainment, giving the strict lower bound.

## A uniform upper sandwich

Take $J_0(z)=\sum_{j\ge0}(-z^2/4)^j/(j!)^2$ and $K(z)=J_0(z)^2$. Expansion of the angular mean of $\cos(z\cos\theta)$ gives $J_0(z)$, so $|K(z)|\le e^{2|\Im z|}$. We need
$$ K(ia)\ge(1+a^2/4)^2,\qquad K(s)\le (1+s^2)^{-1/2}\quad (a,s\in\mathbb R). $$
The first follows by positivity. For $0\le s\le2$ the alternating series gives $0\le J_0(s)\le (1-s^2/8)^2\le e^{-s^2/4}$. For $s\ge2$ let $y=\sqrt s J_0(s)$. Its series gives $y''+(1+1/(4s^2))y=0$, so $y'^2+(1+1/(4s^2))y^2$ decreases. At 2 the series through $j=4,5$ bracket $.22<J_0(2)<.23$ and $.57<-J_0'(2)<.58$. Thus the energy is at most $2[(.58-.22/4)^2+(17/16)(.23)^2]<.67$, which gives the desired estimate by $.67/s\le(1+s^2)^{-1/2}$.

As in Soga §3 average over uniform $0<\theta<\pi/2$ with $a=\sqrt u/\sin\theta$ and put
$$ F(z)=\mathbb E\frac{a^2+z^2 K(z)/K(ia)}{a^2+z^2}. $$
The singularities at $\pm ia$ cancel. Outside disks of radius $\min(1,\sqrt u/2)$ about them the integrands are bounded by $C_u(1+|z|)^2 e^{2|\Im z|}$ by writing $a^2/(a^2+z^2)=1-z^2/(a^2+z^2)$. The maximum principle extends this estimate inside the disks up to a fixed factor. Thus the average is entire, and the real bound by 1 removes the polynomial growth factor as above.

Write $t=s^2$, $g=g_u(s)$, $h=g_u(2)$. Tangent substitution gives $\mathbb E[a^2/(a^2+t)]=g$. Therefore
$$
 g\le F(s)\le g+\frac{R_2}{\sqrt{1+t}},\qquad
 R_j=\mathbb E\frac{t}{(a^2+t)(1+a^2/4)^j}.
$$
By partial fractions, with continuity at $t=4$,
$$ R_1=\frac{1-g-(t/4)(1-h)}{1-t/4},\qquad
 R_2=\frac{R_1-(t/4)(1-h-h(1-h^2)/2)}{1-t/4}. $$
Indeed differentiating $\mathbb E[T/(a^2+T)]=1-g_u(\sqrt T)$ at $T=4$ yields the second moment of $4/(a^2+4)$ used here.

For $v=u+6/5$ put
$$ A=(1+t)\left(\frac v{v+t}-g^2\right)-R_2^2,\qquad E=A^2-4g^2 R_2^2(1+t). $$
Both are nonnegative. For the explicit coefficient certificate substitute $p=1/h-1$, $q=1/g-1$, so $u=4/(p(p+2))$, $t=u q(q+2)$. Reduce the rational functions and multiply the numerator of $E$ by $(1+p)^{10}$. All numerator and denominator coefficients are nonnegative, as checked by exact expansion in the script. At $t=0$ use continuity. Thus $A\ge2g R_2\sqrt{1+t}$ and the upper sandwich $F\le g_v$ follows by squaring. This proves the claimed ceiling for every $u$.

The interval does not identify an extremizer. The code requires Python 3 and SymPy. Its two arithmetic checks are parts of the proof.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3 and SymPy. Compare standard output with [check_output.txt](check_output.txt).
