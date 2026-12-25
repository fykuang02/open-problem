# A variance test for the entire cumulant hierarchy in multiband free quenches

For [PC-14279](https://openrsi.foundation/openrsi-physics/commons/p/PC-014279/) I give a necessary and sufficient criterion for a class of translation-invariant lattice gases. There is also a quantitative version and a pair of counterexamples to criteria using only opposite momenta. The interacting gases motivating the question are outside the proof.

The starting points are the endpoint relation of [Horváth and Rylands](https://arxiv.org/pdf/2312.02929) and the [hydrodynamic analysis of counting statistics](https://arxiv.org/pdf/2507.05954). The calculation below allows mixed Gaussian preparations, several bands and measurable covariance symbols. It concerns local stationary limits followed by an increasing counting interval.

## Model and result

Consider number-conserving free fermions with $d$ orbitals per cell in one dimension. Count **all** particles in $L$ cells. Start in an even quasi-free state with translation-invariant Nambu covariance
$$
 G(k)=\begin{pmatrix}n(k)&F(k)\\ F(k)^\dagger&I-n(-k)^T\end{pmatrix},
 \qquad 0\le G\le I,\qquad F(-k)=-F(k)^T .
$$
Use the convention $G_{ij}=\langle u_i^\dagger u_j\rangle$ with $u=(c,c^\dagger)$ in real space and take the Fourier symbol of this block Toeplitz matrix. Write $\int$ for integration over the Brillouin zone with measure $dk/(2\pi)$.

Assume local dephasing to $G_s$ with blocks $n_s,F_s$, where $n_s$ is the orthogonal block pinching of $n$ onto equal-energy bands. This means deleting cross-energy entries in an energy basis, keeping entire degenerate blocks. Sufficient conditions are finitely many piecewise analytic bands with every nonzero energy difference at $k$ and every nonzero pair sum at $k,-k$ piecewise nonconstant, apart from null sets. Here zero identities can hold on entire pieces and are retained. Indeed, all other covariance terms have oscillatory phases. On monotone subpieces a change of variable and the Riemann–Lebesgue lemma give local decay for any bounded symbol. Wick's rule then gives the local limiting state. These hypotheses include many hopping chains with no flat bands. In the absence of persistent zero pair sums, $F_s=0$.

Define $D=2\kappa_2^s-\kappa_2^0$. Then
$$
 D=\tfrac12\int\operatorname{tr}G(I-G)
 +2\int\|n-n_s\|_F^2+2\int\|F_s\|_F^2 . \tag{1}
$$
The norm is Frobenius. The following are equivalent.

1. $\kappa_m^s=2^{1-m}\kappa_m^0$ for every $m\ge1$.
2. $D=0$.
3. Almost everywhere $G^2=G$, $n_s=n$ and $F_s=0$.

In fact for every fixed $m\ge2$,
$$
 \left|2^{m-1}\kappa_m^s-\kappa_m^0\right|\le C_m D \tag{2}
$$
with a constant independent of the symbol and number of bands. Extensive fluctuations correspond to positive limiting variance. For states satisfying the identity this means $\int\operatorname{tr}n(I-n)>0$.

## Counting in an actual interval

Let $K_G(\chi)$ denote the log moment generating function per cell in the infinite-length limit and $z=e^\chi$. With $D_z=\operatorname{diag}(zI,z^{-1}I)$ one has near zero
$$
 K_G(\chi)=\tfrac12\int\left[d\chi+
 \operatorname{tr}\log(I+(D_z-I)G)\right]. \tag{3}
$$
In particular $\kappa_m^{0,s}$ are the derivatives of (3) with the corresponding symbols.

Here is a derivation avoiding any independent-mode assumption for a spatial interval. Restrict to its $h=dL$ orbitals, denote the blocks of the restricted covariance by $B,A,A^\dagger,I-B^T$ and let
$$
 J=\begin{pmatrix}0&I\\-I&0\end{pmatrix},\quad
 M=\begin{pmatrix}A&B\\-B^T&A^\dagger\end{pmatrix}.
$$
Expanding $\prod_j[1+(z-1)c_j^\dagger c_j]$ and using Wick gives the expectation $\operatorname{Pf}(J+(z-1)M)/\operatorname{Pf}J$. In interleaved creation-annihilation order each selected $J$ pair just deletes an adjacent pair of indices, leaving the Wick Pfaffian on the other sites. Squaring yields $\det(I-(z-1)JM)$. Swapping the block order turns $-JM$ into $\left(\begin{smallmatrix}B&A\\-A^\dagger&B^T\end{smallmatrix}\right)$. Factoring $z$ from the last $h$ rows in the determinant gives $z^h\det(I+(D_z-I)G_L)$, where $G_L$ is the interval restriction. This selects the log branch continuous from zero.

For small complex $\chi$ the log series converges uniformly in operator norm. Each normalized trace of a fixed power has the symbol integral as limit. For trigonometric polynomials this follows by omitting a bounded boundary layer. For measurable symbols use Fejér means, bounded by the same operator norm and converging in matrix $L^2$. The restricted Hilbert–Schmidt error divided by $\sqrt L$ is bounded by that $L^2$ error by Parseval. Telescoping and Cauchy–Schwarz give the claimed trace limits. Uniform convergence on a small disk justifies differentiation.

Expanding (3), or using Wick directly, gives
$$
 \kappa_1=\int\operatorname{tr} n,\qquad
 \kappa_2=\int\operatorname{tr}[n(I-n)+FF^\dagger].
$$
Since pinching is orthogonal and trace preserving, (1) follows. Its first term equals $\int\operatorname{tr}[n(I-n)-FF^\dagger]$.

## Control at every order

Write $H_\chi(n)=\int\operatorname{tr}\log(I+(e^\chi-1)n)$. I show on a fixed small complex disk that
$$
 |2K_G(\chi)-H_{2\chi}(n)|
 \le C|\chi|^2\int\operatorname{tr}G(I-G). \tag{4}
$$
For a projection, compressing $D_z$ to its range immediately produces the doubled counting field. For the quantitative statement set $a=z^{-1}-1$ and let $P$ project to the particle block. Factor $I+aG$ in (3), using $D_z-I=aI+(z-z^{-1})P$. The log determinant splits into
$$
 \operatorname{tr}\log(I+aG)
 +\operatorname{tr}_P\log\big[I+(z-z^{-1})PG(I+aG)^{-1}P\big].
$$
For $0\le x\le1$,
$$
 |\log(1+ax)+\chi x|\le C|\chi|^2 x(1-x),\quad
 |x/(1+ax)-zx|\le C|\chi|x(1-x).
$$
The first estimate is the linear interpolation error using the second derivative, the second follows by subtraction. Since $\int\operatorname{tr}G=d$, the first term cancels $d\chi$ within the error of (4). In the second, replacing the compressed factor by $zn$ costs at most $C|\chi|\operatorname{tr}G(I-G)$ in trace norm. The outside multiplier is $O(|\chi|)$ and the log trace is uniformly Lipschitz in trace norm near identity by its power series. This proves (4).

For the stationary state,
$$
 |K_{G_s}(2\chi)-H_{2\chi}(n)|
 \le C|\chi|^2\int(\|F_s\|_F^2+\|n_s-n\|_F^2). \tag{5}
$$
First expand (3) from the block-diagonal stationary covariance toward $G_s$. Its linear variation vanishes because the perturbation is off diagonal. At zero anomalous block (3) is exactly $H$ by changing $k$ to $-k$ in the hole term. Next expand $H$ from $n_s$ to $n$. The linear variation again vanishes because the resolvent preserves the pinching blocks while the perturbation is cross-block. In both expansions the second derivative of the log determinant is $-\operatorname{tr}(M^{-1}M'M^{-1}M')$ along the affine path. Uniform inverse bounds and $\|M'\|_F\le C|\chi|$ times the corresponding perturbation norm prove (5). Equations (4) and (5) give (2) by Cauchy's estimates. Together with (1) this proves the equivalence.

## What information pairing gives

For one band with erased anomalous covariance, projection implies that wherever $F\ne0$, $n(k)=n(-k)$ and $|F(k)|^2=n(k)(1-n(k))$. Thus the fluctuating sector is pure empty/double pairing. Deterministic single occupancies can coexist on other momenta.

**Opposite momenta can be insufficient.** Use bands $3+\cos k$ and $5+2\cos k$. Pair only the orbital $(1,1)/\sqrt2$ with itself at opposite momenta, with $p(k)=(1+\cos k)/2$ and anomalous amplitude $i\sin k/2$, understood as $i(\sin k)/2$. Equivalently $n=pP$ and $F=i(\sin k)P/2$ with $P$ the rank-one projection onto that orbital. This pure Gaussian state is built from opposite-momentum pairs. Expanding in the energy basis keeps opposite momenta for each created pair. Yet $n_s=pI/2$ and $F_s=0$ give $D=\int p^2=3/8$. Erasing internal coherences changes the count.

**Opposite momenta are unnecessary beyond the Gaussian class.** Start with the same one-band pure pair symbol $n=p,F=i(\sin k)/2$. Apply a spatial phase gradient $c_j\mapsto e^{iQj/2}c_j$ with $0<Q<\pi$ and average the state over a uniform global gauge angle. Translation changes only the global angle, so this number-symmetric mixture is homogeneous. Pair momenta now sum to a fixed nonzero crystal momentum up to the Fourier sign convention. One can implement the construction on commensurate rings, for example $Q=\pi/2$ with lengths divisible by eight. The spatial phase and gauge average leave all initial interval counts unchanged. For hopping dispersion $3+\cos k$ the pair-energy sum is $6+2\cos(Q/2)\cos k$ in the original relative momentum. The anomalous block therefore dephases in each gauge component. The common local limit is Gaussian with the shifted normal symbol, whose integrated counting function is unchanged by the shift. Bounded local observables allow averaging the limits over the phase. Hence every endpoint identity holds although the pair support has moved. This example allows long-range order in charged pair correlations. It imposes no clustering condition on those correlations.

[check.py](check.py) compares the finite determinant with direct Fock traces and checks the variance defect of rotated pure pairs symbolically. See [output](output.txt).

Run **python -I -B -X utf8 check.py** with NumPy and SymPy to reproduce the [local checks](output.txt).
