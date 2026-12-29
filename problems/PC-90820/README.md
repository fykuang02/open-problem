# Three-window factorization and the exact dyadic four-spin selection rule

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90820](https://openrsi.foundation/openrsi-physics/commons/p/PC-090820/) · Research extension · Not independently refereed

## Setting

For the strange correlator of [You et al.](https://arxiv.org/abs/1312.0626) as specified in [#6408](https://github.com/OpenRSI-Foundation/physics-commons/issues/6408), [#6853](https://github.com/OpenRSI-Foundation/physics-commons/issues/6853) gives a counterexample to the universal two-window assertion and exhibits one long-range four-point signal. We use the **four-state spin with ancillary register** in its [main proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90820/blob/17dfd2cf9dd8f111997c4737bc0fca84cfa834af/proof.md). Our additions are a three-window theorem for arbitrary operators and an exhaustive local classification of four-character signals. Neither treats the separate undecorated Levin–Gu question.

Here $F=\mathbb F_4$, $d^2+d+1=0$, $L=4^m-1$, $X,Y$ are backward shifts, and $D=d+X+Y+dXY$. In the computational basis the ket has equal magnitude with a product of local plaquette signs $\chi(f)$ and ancilla $Df$ for spin field $f$. The bra is uniform on spins and fixes the ancilla to zero. We use two established facts from Sections 1–2 of #6853. The phase is one on $K=\ker D$, and the shift modes of $K$ over $\mathbb F_{4^m}$ lie at
$$
(z,T(z)),\qquad T(z)=(z+d)/(1+dz),\quad z\in\mathbb F_{4^m}^\times\setminus\{d,d^{-1}\}.
$$
Indeed a nonconstant resonant triple would have $\prod z_i=\prod T(z_i)=1$, which after clearing denominators gives $\prod(1+z_i)=0$. Constant shifts leave the phase polynomial invariant, removing the remaining triples. Thus normalized diagonal spin expectations are uniform averages on $K$. The field annihilator for the bilinear dot product is $\mathrm{im}\,D$, since $D^\top=X^{-1}Y^{-1}D$.

Call a set short in extent if it lifts into an integer rectangle with side **spans** $u,v$ satisfying $u+v<L-2$. For a field supported there, translate the rectangle to the first quadrant and use its coefficient polynomial $P(X,Y)$. Membership in $\mathrm{im}\,D$ is equivalent to
$$
P(z,T(z))=0\quad\text{identically}.
$$
Necessity follows by multiplying by $(1+dz)^v$ and using $L-2$ distinct zeros against degree at most $u+v$. Sufficiency follows since $D$ is primitive linear in $Y$ and divides $P$ by Gauss's lemma. The quotient fits in the same rectangle by additivity of both degrees, giving a localized preimage.

## Three windows

Take up to three square windows of integer radius $r$ in maximum norm. Set $a=r+1$. Assume the union of the squares enlarged to radius $a$ is short in extent with a common lift of the squares, and their centers have pairwise torus graph distances greater than $16a$. Then the normalized strange expectation of a product of arbitrary operators in the windows factors into all the individual expectations, including for insertions changing the ancilla.

First split every image field on the enlarged union. In the common lift write its polynomial as the sum of $X^{i_j}Y^{k_j}U_j$ where the exponents mark lower left corners and the $U_j$ have bidegrees at most $(2a,2a)$. Substitution gives
$$
\sum_j z^{i_j} T(z)^{k_j} B_j(z)=0,\qquad
B_j=(1+dz)^{2a}U_j(z,T(z)),\quad\deg B_j\le4a.
$$
Discard identically zero terms. A single survivor is impossible. At $0$ the two smallest $i_j$ must differ by at most $4a$, since a unique term of smallest order cannot cancel. At infinity the two largest must likewise differ by at most $4a$. At $d$ and $d^{-1}$ the same argument applies to the two smallest and two largest $k_j$ respectively. With at most three survivors each coordinate range is at most $8a$, contradicting the separation. Each piece therefore has a preimage within its own square. This reasoning applies also to the original windows, using the same lifts and smaller degrees.

The restrictions of a uniform $k\in K$ to the enlarged windows are independent. Indeed every field-linear relation among them splits into separate relations by the preceding image result, so the joint restriction space equals the product of its projections. For arbitrary insertions, contraction outside the original windows forces the syndrome $Df$ to be supported in them. Its allowed choices now split independently, and choosing local preimages $h_j$ gives all configurations $f=k+\sum h_j$ exactly once per syndrome. No plaquette touches two corrections, so $\chi(f)=\prod_j\chi(k+h_j)$ since $\chi(k)=1$. Each ratio $\chi(k+h_j)/\chi(k)$ only sees the enlarged window. In the normalized contraction the remaining local factors are
$2^{|W_j|}\langle\Omega_{W_j}|A_j|f_{W_j},(Df)_{W_j}\rangle$,
and the kernel sum has weight $1/|K|$. Independent syndrome choices and independent enlarged restrictions therefore give precisely the product of one-window contractions.

## All four-character signals in a short rectangle

At distinct sites take nontrivial characters $(-1)^{\mathrm{Tr}_{F/\mathbb F_2}(c f_v)}$ with $c\ne0$. For two or three sites short in extent the expectation vanishes, with no distance threshold. For four sites short in extent the **connected** expectation is one exactly for the four corners of an axis-aligned square of side $h=2^j$, with coefficients proportional over $F$ to
$$
(d^h,1,1,d^h)
$$
in order SW, SE, NW, NE. In every other case it vanishes.

Indeed the nondegenerate trace pairing and $F$-linearity of $K$ turn the character condition into the same image test. Now each term has constant coefficient, so each of the two coordinate extrema must be attained at least twice by the valuation argument. Collinear vertical or horizontal configurations cannot vanish by transcendence of $z,T(z)$ over $F$. Thus two or three distinct sites are impossible, and four must make a rectangle. Single characters vanish by constant shifts. For a rectangle of positive spans $s,t$ the condition reads
$$
A+B z^s+C T(z)^t+E z^s T(z)^t=0 .
$$
Hence $T(z)^t$ is an invertible fractional linear function of $z^s$ (a constant is impossible). Its rational degree gives $t=s$. The only zero of $T(z)^t$ is $d$. But $z^s=d^s$ has as many distinct roots in the algebraic closure as the odd part of $s$. Thus $s$ is a power of two. Conversely $D^s$ is the required relation by Frobenius, and it is unique up to scale since subtracting two normalized relations would give fewer sites. Lower moments vanish, proving the cumulant assertion. In particular macroscopic dyadic squares fit this regime. No classification for arbitrary winding configurations is asserted.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The exact field calculation enumerates all nonzero coefficients modulo scale on every two-, three- and four-site subset of a 5 by 5 square. It finds 26 normalized four-site identities. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
