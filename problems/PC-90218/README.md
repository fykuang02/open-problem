# An improved exponential rate for the Bose–Hubbard twist cost

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90218](https://openrsi.foundation/openrsi-physics/commons/p/PC-090218/). Related threads include [#2180](https://github.com/OpenRSI-Foundation/physics-commons/issues/2180) · [#3652](https://github.com/OpenRSI-Foundation/physics-commons/issues/3652) · [#13122](https://github.com/OpenRSI-Foundation/physics-commons/issues/13122).

In the unit-filled $L\times L$ square torus of the question, $J=1$, $U=4$, let $\Delta=E_L(\phi)-E_L(0)$ and $c_L=\inf_{0<|\phi|\le\pi}\Delta/\phi^2$. With $h(z)=\operatorname{arcosh}(1+z/2)$ I get

$$
c_L\ \ge\ 10^{-4}(3.73)^{-L}\quad (L\ge4),
\qquad
c_L\ \ge\ \frac1{20}\exp[-Lh(1.94)-2.62 L^{1/3}]\quad (L\ge135).
$$

In particular $\liminf c_L^{1/L}\ge e^{-h(1.94)}$. Occupations have no additional cutoff. Neither estimate proves a positive thermodynamic stiffness.

**Dependence on earlier work.** Huai-Ming Yu and Qingyun Qian in [#3652, proof](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-090218-bose-hubbard-superfluid-stiffness/proof.md) give $10^{-4}(3.9)^{-L}$, a separate short bound and the root bound $e^{-h(2.1)}$. I use their path, density convolution and projected trial estimates. The change is a new local operator inequality whose summed coefficients match the energy constraint, followed by a choice of offset width depending on size. Yue Ma's [#13122, winding cuts](https://github.com/yuema137/physics-commons-tasks/blob/c548fe208c349bcd6735c9200d64bb8fa23f8906/results/pc-090218-winding-cut/sheet.tex) gives a different characterization of failure. I do not obtain a size-independent cut estimate.

## Inputs and notation

Write $N=L^2$, $v$ for the modulus of a normalized twisted ground state, $K=\sum_{\langle x,y\rangle}(b_x-b_y)^\dagger(b_x-b_y)$ on unordered bonds, $d=\langle K\rangle_v/N$ and $C=\sum_x\langle n_x(n_x-1)\rangle_v/N$. Let the integer offset $S$ have mass $b_s=4^{-M}\binom{2M}{M+s}$ with zero extension, $M\ge9$. Here $b_s$ with integer subscript denotes probabilities. Put $m_j=\mathbb E|S|^j$, $\bar b_s$ their periodization modulo $L$, and let $B$ be convolution by $\bar b_s/L$ at displacement $(j,s)$ for each horizontal $j$. Use the unnormalized site inner product. Define

$$
I_b=2-2\sum_s\sqrt{b_sb_{s+1}},\qquad P_b=\max(1+2m_1/L,2m_1/L+4m_2/L^2).
$$

By (5), (9), (11), (12) of the linked proof, for $\Delta\le1/(100L)$ we have

$$
d+2C\le1.5+\Delta/N,\quad
\Delta\ge\frac{4\sin^2(\phi/2)}{P_b}
\exp[-4.2 m_1-Lh(z)],\qquad
z=\Delta-d+4(\langle(n,Bn)\rangle_v/N-\bar b_0/L-C)+I_b.
$$

Specifically, (9) bounds the expected nonnegative horizontal row variation by $z$. Monotonicity of $h$ then permits this substitution in (11). The energy input (5) uses their projected trial state and diamagnetism. These are cited inputs to the proof, outside the scope of our computation.

Write $W$ for convolution with weights $.6$ at the center and $.1$ on each neighbor. As in Section 4 there, for $U_y$ the vertical shift, put

$$
\delta=(\bar b_0-\bar b_1)/L,\quad R=B+\delta(U_y+U_y^*),\quad q=4\delta+4\delta^2.
$$

Then $2WR-R^2\ge B-qI$ and $0\le L\delta\le\max_{0\le t\le1}2(1-t)t^M<.08$. Indeed the symbol of $B$ vanishes off zero horizontal momentum and otherwise equals $t^M$ with $t=(1+\cos k_y)/2$. On that line $2\widehat W-1=.2+.8t\ge t^M$, and changing $\widehat B$ to $\widehat R$ costs at most $q$ in the quadratic expression. The bound for $L\delta$ follows by averaging $2(1-t)t^M$ on vertical frequencies and taking $M=9$ for the upper bound.

## The new star estimate

At a center $c$ and its four neighbors use occupation numbers $i,j_1,\ldots,j_4$, with $\ell=\sum j_a/4$, $\mu=.6i+.4\ell$ and $K_*=\tfrac12\sum_a (b_c-b_a)^\dagger(b_c-b_a)$. All decimals denote exact rationals. For every real scalar $r$ the following holds on every particle sector.

$$
1.36 K_* + 2.8i^2 + .48\sum_a j_a^2 -1.60 i -1.72\ell +4r^2-8r\mu\ \ge\ 0. \tag{1}
$$

Here is a computer-assisted proof using integer inequalities. Fix $m=i+4\ell$. The vacuum is immediate. For $m\ge24$, discard the kinetic term, use $\sum j_a^2\ge4\ell^2$ and complete the square in $r$. After multiplying by 100 the lower bound is

$$
192i^2-(64m+117)i+8m^2-43m
\ \ge\ (2048m^2-48000m-13689)/768 >0
$$

by minimizing over real $i$, then evaluating the increasing numerator at 24.

For $1\le m\le23$ multiply (1) by 100. Write $H=10\mu=5i+m$. The diagonal including the kinetic term is

$$
D+4(10r-H)^2,\quad
D=87i+25m+280i^2+48\sum j_a^2-4H^2.
$$

For $12\le m\le23$ discard the square. For $1\le m\le11$ test diagonals $D+4(k-H)^2-1$ at every integer $k=m,\ldots,6m$. Linear interpolation of the square between adjacent nodes overshoots by at most 1, so interpolation of the tested matrices lower bounds the desired matrix. Outside this interval all squared distances increase from the nearer endpoint since $m\le H\le6m$.

For each test with diagonal $d_x$ the script finds positive integers $g_x$ indexed by occupation configurations $x$ up to leaf permutation. It verifies for every row

$$
d_xg_x>\sum_{a\to b}68\,n_a(x)\,g_{x-e_a+e_b},
$$

with both orientations of every center bond, skipping empty sources. Repeated destinations after sorting leaves retain their multiplicity. This proves positivity on the full sector. Indeed put $w_x=g_x/\sqrt{\prod_a n_a(x)!}$ on each labeled configuration. The hopping factor $\sqrt{n_a(n_b+1)}$ times the factorial weight ratio becomes $n_a$. Hence the symmetric matrix applied to $w$ is strictly positive, with nonpositive off-diagonals. Congruence by $\operatorname{diag}(w)$ gives positive row sums and strict diagonal dominance. No convergence assumption on the integer search is needed. The script checks 26,551 strict row inequalities.

## Matching the energy constraint

The coefficients of $R$ on the five sites of a star coincide. Thus $r=(Rn)_c$ is a scalar at fixed exterior and fixed $m$, so (1) applies. Sum over centers, take expectation in $v$ and divide by $N$. Each bond contributes twice with weight $1/2$, the center and leaf averages agree after summation, and $\mu=(Wn)_c$. The convolution bound gives

$$
4\langle(n,Bn)\rangle_v/N\le1.36d+4.72(1+C)-3.32+4q(1+C).
$$

In $z$ this leaves the combination $.36d+.72C=.36(d+2C)$. Consequently

$$
z\le 1.94+I_b+\Delta(1+.36/N)+4q(1+C)-4\bar b_0/L. \tag{2}
$$

Here $1+C<1.76$ and $q<.327/L$. Thus the last three terms together cost at most $2.32/L$.

For $M=9$, exact binomial sums and downward square-root rounding give $m_1<1.67$, $m_2=4.5$, $I_b<.055$, $\bar b_0\ge b_0>.18$, hence $P_b<2$ and $z\le1.995+1.61/L$. Since $3.73+1/3.73-2>1.995$ and $h'(u)=1/\sqrt{u(u+4)}<.30$ for $u\ge1.94$, the exponent cost is at most $L\log(3.73)+4.2(1.67)+.30(1.61)<L\log(3.73)+7.5$. Now use $e^{7.5}<1900$ and $4\sin^2(\phi/2)\ge4\phi^2/\pi^2$.

For the second bound, the binomial ratio and symmetry give

$$
I_b\le\sum_s\frac{(b_s-b_{s+1})^2}{b_s+b_{s+1}}
=\sum_s(b_s+b_{s+1})\frac{(2s+1)^2}{(2M+1)^2}
=\frac{2}{2M+1}<\frac1M,
$$

omitting zero denominators and using $m_2=M/2$. Set $x=(L/5)^{1/3}\ge3$, $M=\lceil x^2\rceil$. Then $M\le L$, $m_1\le\sqrt{M/2}$, $P_b\le2$ and $\sqrt M\le x+1/6$. By (2) the cost beyond $Lh(1.94)$ is at most

$$
2.97(x+1/6)+.30(5x+2.32)\le 2.62L^{1/3}+1.2.
$$

Use $e^{1.2}<4$ to conclude. In the remaining case $\Delta>1/(100L)$ both claimed bounds follow from $\phi^2<10$, $3.73^L\ge L$ and, for $L\ge135$, $e^{Lh(1.94)}\ge3^L\ge50L$.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with the Python 3 standard library. See the [program](check.py), [actual output](check_output.txt) and [redacted research summary](log.md). The check covers specified steps only.
