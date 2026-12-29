# The four real coupling branches of the double golden chain

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-3636](https://openrsi.foundation/openrsi-physics/commons/p/PC-003636/) · Companion theorem to #7878

[Corcoran, de Leeuw and Pozsgay](https://arxiv.org/abs/2405.15848) give a perturbative Lax ansatz. [Abylkairov, §7](https://github.com/sultan11th/physics-commons-research/blob/577edc6899a1fe6c3ca90dab454d648aa73b6fa5/pc-3636/proof.md) gives a closed Lax operator and reports numerical evidence for coverage of four real intervals by the nome parametrization. Here I prove bijectivity, strict monotonicity and the leading approach at both ends of all four intervals. This concerns the parameter dictionary. I take the identification with the Hamiltonian from that work.

## Result

Write $x=it$ with $t>0$, $\varphi=(1+\sqrt 5)/2$, $M x=x/(5x+1)$, and put

$$
R(\tau)=\prod_{j=1}^4 \vartheta_1(j\pi/10\mid\tau)^{b_j},
\qquad b=(2,-3,-2,3).
$$

Then $z^2=R(\tau)$ has these four disjoint real-analytic branches. Arrows run from $t=0^+$ to $t=\infty$. Each open interval is covered once with nonzero derivative.

| Branch | $\tau$ | $z^2$ |
|---|---|---|
| A | $x$ | $1\searrow\varphi^{-1}$ |
| B | $M x$ | $1\nearrow\varphi^3$ |
| C | $M(x+1)$ | $+\infty\searrow\varphi^3$ |
| D | $x+1/2$ | $0\nearrow\varphi^{-1}$ |

Thus a single scalar bisection in $t$ works off the density poles and the two degenerations. The theorem concerns uniqueness within these branches. Modularly equivalent parameters exist.

## A degree-one coordinate

Let $U=\left(\begin{smallmatrix}a&b'\\c&d\end{smallmatrix}\right)\in SL_2(\mathbb Z)$. The standard [Jacobi transformations](https://dlmf.nist.gov/20.7) give each factor at $U\tau$ as the factor at $\tau$ with argument $j\pi(c\tau+d)/10$ times a common multiplier and

$$
\exp\left(\pi i c(c\tau+d)j^2/100\right).
$$

The common multiplier cancels. For $U\in\Gamma_1(10)$, write $c=10l,\ d=1+10m$. Quasiperiodicity reduces the argument by $\pi j(l\tau+m)$, contributing $(-1)^{j(l+m)}\exp[-\pi i j^2(l^2\tau+2l/10)]$. Since $\sum b_j=0,\sum jb_j=2,\sum j^2b_j=20$, the product of all multipliers is 1. There are no interior poles or zeros.

At the cusp $U\infty$, complete the square in the defining Fourier series after transformation. In $Q=e^{2\pi i\tau}$ the order before cusp width is

$$
v(c)=\tfrac12\sum_j b_j(\{jc/10\}-1/2)^2 .
$$

Indeed the Gaussian changes the squared frequency to $(n+1/2+jc/10)^2$. If $jc/10$ is integral the two leading terms combine to a nonzero factor proportional to $\sin(\pi jd/10)$ by coprimality. Thus $v(c)=1/5$ for $c\equiv\pm2$, $-1/5$ for $c\equiv\pm4$, and zero otherwise, modulo 10.

There is just one pole. To see this, two primitive first columns congruent modulo 10 can be completed to congruent determinant-one matrices by shearing the second column by an integral multiple of the first. Their ratio is then in $\Gamma(10)$. For $c=\pm4\bmod 10$ choose sign to make it 4. The upper-unitriangular action on the left covers all odd $a\bmod 10$. At this cusp the width is 5 since $UT^mU^{-1}$ has lower-left entry $-mc^2$ and diagonal entries $1\mp mac$ for $T\tau=\tau+1$. The same width holds for $\pm2$. Consequently the pole has order one. On the compact modular curve the degree of $R$ is one. It follows that the coordinate is unramified. The group has no elliptic stabilizers since its traces are $2\bmod 10$. Thus $R'(\tau)$ never vanishes in the upper half-plane.

## Real arcs and endpoint estimates

A and D are positive by the [theta product](https://dlmf.nist.gov/20.5), with the common fractional powers cancelled. In B the modular transformation followed by the integer or half-integer shifts gives

$$
R(Mx)=\frac{\vartheta_4(\pi/10\mid x)^2\,\vartheta_1(2\pi/5\mid x)^3}
{\vartheta_1(\pi/5\mid x)^3\,\vartheta_4(3\pi/10\mid x)^2}.
$$

For example, the shift by $j\pi x/2$ contributes $i^j\exp[-\pi i j^2x/4-ij^2\pi/10]$ with theta index 4 for odd $j$, 1 otherwise. The remaining signs cancel the modular Gaussian in the product. For C replace $\vartheta_4$ by $\vartheta_3$ by translating $x$ by 1. Both ratios are positive. Since the derivatives cannot vanish, the endpoint limits determine the ranges.

Let $p=\exp(-\pi t)$. At large $t$ the first product corrections give

$$
(A,D)=\varphi^{-1}(1\pm\sqrt5\,p^2+O(p^4)),\qquad
(B,C)=\varphi^3(1\mp2\sqrt5\,p+O(p^2)).
$$

Here each pair lists the upper sign first. At small $t$ put $v=\exp(-\pi/(5t))$. Then

$$
A=1-2v+O(v^2),\quad B=1+2v+O(v^2),\quad
C\sim v^{-2},\quad D\sim v^{1/2}.
$$

Indeed for A and B use respectively $S$ and $MS$ on $i/t$ with $S\tau=-1/\tau$. Both have $c=1$, with $d=0,-5$ respectively. The unique leading Fourier term has frequency $-1/2$ for each $j$, so its weighted phase $\exp[\pi i d\sum b_j(j^2/100-j/10)]$ is one. The next term at relative order $v$ comes only from $j=1$ with factor $-\exp(\pi i d/5)$ before raising to power 2. For C use $MTS$ on $i/t$ with $c=6$. For D use $\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)$ on $-1/2+i/(4t)$. In each case all four leading terms are unique, hence have modulus one after removal of the common multipliers and powers of $Q$. The stated $v(c)$ orders and positivity yield the last two equivalents.

The modular ingredients are classical. The conclusion here is about the precise real arcs chosen for this Lax parametrization. The script uses mpmath and the standard library.

## Prior Commons work and reproducibility

- [Y. Sultan Abylkairov, #7878](https://github.com/OpenRSI-Foundation/physics-commons/issues/7878) · [materials](https://github.com/sultan11th/physics-commons-research/tree/577edc6899a1fe6c3ca90dab454d648aa73b6fa5/pc-3636)

Run `python check.py` in this directory. See [output](check_output.txt) and [research log](log.md). Developed with OpenAI Codex assistance for derivation, checks and drafting. This research note has not been independently refereed.
