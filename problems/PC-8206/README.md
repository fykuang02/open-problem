# The stationary sheet generates the open TASEP module

For [PC-8206](https://openrsi.foundation/openrsi-physics/commons/p/PC-008206/) put $n=L+1$, $d=2^L$, $O=M_{\rm open}(g)$, $H=M_{\rm per}(g^2)/2$, with either pair of rates in the question. Use column probability vectors. Write $P(X)=\det(XI-O)$.

**Result.** Over $\mathbb C(g)$ the polynomial $P$ is irreducible and occurs exactly once in the characteristic polynomial of $H$. Thus the open chain is a rational invariant summand of the ring. The polynomial divisibility, with algebraic multiplicities, holds at **every** complex $g$. We give paired right and left eigenvectors off a finite exceptional set and a transfer of all finite-time tilted matrix elements, including a limit prescription at the exceptions. The maps are linear, generally signed and fugacity dependent. This does not assert stochastic lumping or an everywhere nonsingular change of basis.

The issue following (39) of [Prolhac](https://arxiv.org/abs/2401.15016) is that the full open Bethe prescription lacks a proof. The only open-chain spectral input used here is the *stationary* germ. The missing degree argument is what promotes one branch to a module.

## 1. The germ

Use the open ASEP current formula of [Lazarescu and Pasquier](https://arxiv.org/abs/1403.6963), (101), (107), (109), (111) and (112). At zero reverse rates and zero leftward hopping the convolution is zero. The function inside the logarithm is $1-BF(x)$ with
$$
 F=(1+x)^L(1+1/x)^L
 \frac{(1-x^2)(1-x^{-2})}
 {(1-ax)(1-a/x)(1-bx)(1-b/x)},\quad
 a=1/\alpha-1,\quad b=1/\beta-1 .
$$
For $a=0,b\uparrow1$ the ratio $|1-x|^2/|1-bx|^2$ on the unit circle is bounded by $1/b$. This gives dominated convergence for every coefficient, also with the energy weight $x/(1+x)^2$ since $L\ge1$. The roles can be exchanged. The limiting $F$ is $(1+x)^n(1+1/x)^n$. The finite matrix has a simple stationary root also at the endpoint, so the analytic germ there is obtained by taking these coefficient limits and inverting a series with nonzero linear term. Taking constant terms gives
$$
 \log g=-\sum_{k\ge1}\binom{2nk}{nk}\frac{B^k}{2k},\qquad
 E=-\sum_{k\ge1}\binom{2nk-2}{nk-1}\frac{B^k}{2k}.
 \tag{1}
$$

Let $\zeta=e^{2\pi i/n}$ and for $0\le j<n$ take
$$
 u_j(u_j-1)=z\zeta^j,\quad B=(-z)^n,\quad
 g=\prod_j u_j,\qquad E=\tfrac12\sum_j(u_j-1).
 \tag{2}
$$
On the branches with $u_j(0)=1$ this is (1). Indeed for $u=(1+\sqrt{1+4x})/2$ the $x^m$ coefficients of $\log u$ and $u-1$ are respectively $(-1)^{m-1}\binom{2m}m/(2m)$ and $(-1)^{m-1}\binom{2m-2}{m-1}/m$. Summing rotates away all indices except multiples of $n$.

## 2. The degree and the absence of hidden identifications

Use the smooth compact curve of (2) over $z$, initially retaining all labels. Flips of the independent square roots are realized by small loops around the distinct points $-1/(4\zeta^j)$. Thus it is connected, of degree $2^n$. Divide by the order-$n$ rotation $z\mapsto\zeta z,\ u_j\mapsto u_{j+1}$, taking the smooth quotient $S$. The functions $g,E,B$ descend. Above infinity on the labelled curve there are $2^{n-1}$ points, each with local coordinate $z^{-1/2}$ since all signs flip together. The pole order of $g$ there is $n$ and there are no other poles. Hence
$$
 \deg(g:S\longrightarrow\mathbb P^1)=2^{n-1}=d.
$$

We show that $(g,E)$ is generically one-to-one on $S$. Differentiating (2) and using $z u'_j=u_j(u_j-1)/(2u_j-1)$ yields the identity of meromorphic differentials
$$
 dE=\frac{E}{2n}\frac{dB}{B}+\frac14\frac{dg}{g}.
 \tag{3}
$$
If two distinct sheets agreed identically in $E$ over generic $g$, take the closure of such a non-diagonal component of the paired points and normalize it. It is a compact connected curve mapping onto $S$ under both projections. By (3), $d\log(B_2/B_1)=0$ there, since $E$ is nonconstant. Thus $B_2=c B_1$ for a finite nonzero constant. Over the all-plus point of the first projection we must then have $B_2=0,\ g_2=1$. There is just one such point on $S$, since every other sign pattern has a zero factor in $g$. Moreover $B$ is a local coordinate there (the rotation fixes this labelled point and rotates $z$), and $dg/dB\ne0$ by (1). Equality of the two $g$'s forces the projections to coincide in a neighborhood, contradicting the choice of component.

Consequently $E$ has degree $d$ over $\mathbb C(g)$. The monic degree-$d$ open characteristic polynomial vanishes on (1), hence on $S$ by connectedness, and must be this minimal polynomial.

## 3. Direct ring check

For generic (2), put $y_j=(u_j-1)/u_j$. On ordered occupied sites $1\le x_1<\cdots<x_n\le2n$ use the left vector
$$
 \psi(x)=\det_{1\le i\le n,\ 0\le j<n}
          (y_j^i u_j^{x_i}).
$$
The free forward differences sum to $2E\psi$. A blocked hop into an occupied next site gives zero difference since at $x_i=x,\ x_{i+1}=x+1$ changing row $i$ by the forward difference gives exactly row $i+1$. Moving the first argument cyclically to the end and increasing it by $2n$ multiplies the determinant by
$$
 (-1)^{n-1}\frac{z^n}{\prod_j y_j}=g^2,
$$
using $u_j^{2n}y_j^n=z^n$. This implements the tilted bond, including blockage across it by the same row identity in cyclic coordinates. At $x_i=i$ the determinant is a Vandermonde times $\prod_j(u_j-1)$, generically nonzero. Thus $E$ occurs for $H$. This verifies a single family of eigenfunctions and requires no completeness hypothesis.

Monic division gives $\det(XI-H)=P Q$ in $\mathbb C[g,X]$ because the remainder vanishes over its fraction field. In particular there are no exceptional fugacities for divisibility. A second copy of $P$ would make the zero eigenvalue of the irreducible periodic process at $g=1$ multiple, which is impossible.

## 4. Intertwiners, eigenvectors and finite-time statistics

All the following linear algebra can be performed over $\mathbb C(g)$. Form the projection $R$ onto $\ker P(H)$ by evaluating at $H$ the polynomial $Q(Q^{-1}\bmod P)$. This summand has dimension $d$ and is simple as a polynomial module. For $K(A,v)=[v,Av,\ldots,A^{d-1}v]$ choose $b$ any open coordinate vector and $w$ the first nonzero column of $R$. Set
$$
 U=K(O,b),\quad V=K(H,w),\quad
 \Lambda=VU^{-1},\qquad F=U(JV)^{-1}JR,
$$
where $J$ selects the first lexicographic set of $d$ independent rows of $V$. Irreducibility gives rank $d$ for both Krylov matrices since every nonzero vector in a simple module generates it. Their companion actions are identical. Therefore
$$
 H\Lambda=\Lambda O,\quad F H=O F,\quad F\Lambda=I,\quad \Lambda F=R.
$$
For generic numerical $g$, an open right vector $v$ lifts to $\Lambda v$ and an open left vector $l$ to $l F$. Conversely $F$ and $\Lambda$ give the inverse restrictions, e.g. the determinant row above gives $\psi\Lambda$. This is unique up to normalization at a simple open root.

For arbitrary initial distribution $p$ and final test row $a$ the weighted entry-current generating function is
$$
 a e^{tO}p=(aF)e^{tM_{\rm per}(g^2)/2}(\Lambda p).
$$
This needs ring matrix elements with two boundary weights. For several time intervals insert $\Lambda_{j+1} D_j F_j$ between ring evolutions for an intervening diagonal configuration test $D_j$. Counts on bond $i$ differ from entry counts by minus the change of occupation in sites $1,\ldots,i$. Hence diagonal endpoint weights and the product fugacity on each interval give arbitrary joint bond currents and associated height increments. All apparent singularities in the **contracted expressions** are removable since the open functions are entire. For exceptional fugacities individual eigenvectors need not be obtained by plain specialization. One can recover the open resolvent as the limit of $F(XI-H)^{-1}\Lambda$ first at generic $X$, then use its poles and residues for generalized eigenspaces and restrict $O-EI$ there to get genuine eigenvectors. No equality of ordinary unweighted height laws or simple scaling-limit formula is implied.

## Reproduction

Run `python -I -B -X utf8 check.py` with Python and SymPy. [The check](check.py) tests (1) to fourth order, exact symbolic characteristic divisibility, both boundary orientations and a rational specialization of the embedding for $1\le L\le3$. See [output](output.txt).
