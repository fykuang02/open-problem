# PC-7349 · A normalization constraint and a bound on the width of a bounded plateau

[Physics Commons PC-7349](https://openrsi.foundation/openrsi-physics/commons/p/PC-007349/) · Partial result

Use the specified periodic Hamiltonian, spin one, magnetization zero, and a single allowed momentum $k\ne0,\pi$. Write $P$ for this projection, $D=\operatorname{Tr}P$. Spin inversion is already fixed by spin and magnetization in this block. Use the central cut $| (E_\alpha+E_\beta)/2-E_0|\le\epsilon L$ for any fixed $\epsilon>0$, with $E_0$ the infinite-temperature energy in the spin sector. This includes the cut $\epsilon=0.025$ used by [Patil and Rigol, Eq. (21) and Figs. 5–6](https://arxiv.org/pdf/2503.01846). Count ordered pairs and use $|\omega|$.

I find a distinction between a fixed frequency average and the shrinking plateau. Let $G_L(w)$ be $LD$ times the average squared matrix element of $B$ for $0<|\omega|\le w$ with the central cut. Use the **actual pair count** in this average. Define the static mass

$$
d_L=\frac L D\sum_{E_\alpha=E_\beta}|B_{\alpha\beta}|^2
$$

without a cut, including any exact degeneracies. My results are as follows.

* For any sufficiently large **fixed** $W$ one has $G_L(W)\asymp_W \sqrt L$. In fact a band $a\le|\omega|\le W$ separated from zero has the same order, for all sufficiently small fixed $a>0$.
* For some $w_0>0$ and all $0<w\le w_0$,
$$
w^2\le C\left(d_L+L^{-1}+\frac{G_L(w)}{\sqrt L}\right). \tag{1}
$$
Use $G_L(w)=0$ when the bin is empty. In particular if $d_L=O(L^{-1/2})$, a bounded cumulative plateau must end by $w=O(L^{-1/4})$.
* The total rescaled spectral mass tends to $1/40$ and its second moment tends to $21/80$.

Thus a finite nonzero plateau in the question would be smaller by order $L^{-1/2}$ than the broad-band average in the same normalization. The width estimate still allows an $L^{-2}$ plateau. I cannot determine its height.

## 1. Projection and two spectral moments

Write $\tau$ for the full normalized trace, $\tau_P=\operatorname{Tr}(P\,\cdot)/D$ and

$$
q_{ij}=(2 Z_i Z_j-X_i X_j-Y_i Y_j)/(4\sqrt6),\qquad
A=\sqrt L B=L^{-1/2}\sum_i q_{i,i+1}.
$$

Here $X,Y,Z$ are Pauli matrices. Let $\mu$ put mass $|A_{\alpha\beta}|^2/D$ at $E_\alpha-E_\beta$ over all block pairs. All estimates below are uniform over the allowed momenta.

For $g\in SU(2)$ let $U_g=g^{\otimes L}$, and $z(g)$ be the $zz$ component of its ordinary rotation matrix. By orthogonality of rotation matrix elements the spin and magnetization projector is $P_s=3\int z(g) U_g\,dg$, with probability Haar measure. Indeed $z$ is the spin-one matrix coefficient with both magnetic indices zero. Translation by one site is $T$, and the momentum projector is $P_k=L^{-1}\sum_r e^{-ikr}T^r$. Thus $P=P_s P_k$.

For any product of one-site unitaries with a nonidentity shift, the normalized trace is at most $2^{-L+\gcd(r,L)}\le 2^{-L/2}$ in absolute value, by tracing around each cycle. This also applies after any bounded number of Pauli insertions. In group integrals without a shift, write $g=\cos u+i\sin u\,\boldsymbol n\cdot\boldsymbol\sigma$, $0\le u\le\pi$. The normalized trace of $U_g$ is $\cos^L u$ and the angular density is proportional to $\sin^2u$. Its integral is of order $L^{-3/2}$ and concentrates near $g=\pm I$ with $\mathbb E|\sin u|^p=O_p(L^{-p/2})$ for fixed $p$, by the beta integral. As $z(\pm I)=1$, it follows that $D/2^L\asymp L^{-5/2}$. With a fixed number of insertions, each site carrying just one Pauli matrix costs a factor $O(L^{-1/2})$ in the normalized integrated trace. Indeed its single-site trace is bounded by $|\sin u|$, the other affected sites by one, and untouched sites still give a power of cosine.

For products of translation-invariant sums $C,F$ projected on **both** sides, use $P_k$ only once by cyclicity and commutation. The unshifted part of $\tau_P(C^\dagger P F)$ is, up to exponentially small errors for polynomially many bounded terms,

$$
\frac{9}{\tau(P_s)}
\int z(g) z(g^{-1}v)\,
 \tau\big(C^\dagger U_g F U_g^\dagger U_v\big)\,dg\,dv. \tag{2}
$$

This follows by substituting $v$ for the product of the two rotations, with a cyclic permutation or interchange of the integration variables. In a term of fixed support with identical sites on both sides, the $v$ integration shrinks to $\pm I$. Thus the leading term is $3\int z(g)^2\tau(C^\dagger U_g F U_g^\dagger)\,dg$, evaluated termwise. All unmatched sites obey the single-Pauli suppression above. On identical supports occupied by a common rank-two tensor of magnetic index zero the trace overlap with its rotation is the squared norm times $(3z^2-1)/2$. This follows by rotating the traceless matrix $3\boldsymbol e_z\boldsymbol e_z^T-I$, or by spin-two orthogonality. Consequently the factor from the remaining integral is

$$
3\int_{-1}^1 z^2(3z^2-1)\,dz/4=2/5 .
$$

For $C=F=A$ the identical pairs contribute $(2/5)\tau(q_{01}^2)=1/40$. The others vanish in the limit. There are $O(L)$ touching and $O(L^2)$ disjoint pairs of bonds, with two and four unmatched sites, respectively, and prefactor $1/L$.

For the second moment take $C=F=i[H,A]$. Only triples of distinct sites occur since the same-bond terms commute. Group terms on each triple, preserving rank two by rotation invariance of the exchange. Different triples again give vanishing total by the same counting. The full-trace squared norm before the factor $2/5$ is $21/32$. To see this, write $d=(-1,-1,2)$. For an ordered triple carrying three different Pauli axes $a,b,c$ the common coefficient scale is $1/(8\sqrt6\sqrt L)$. On consecutive sites the two nearest exchanges give signed difference $d_c-d_a$ up to a common sign. The two terms from the exchange between the extremal sites cancel because both use $d_b$ and have opposite commutator signs. On spacings $(1,2)$ or $(2,1)$ there is one term of magnitude $3|d_a|$ or $3|d_c|$. Summing squares gives $(36+216)/384$. This proves the second moment claim.

The fourth moment is bounded. Indeed the squared block norm of $[H,[H,A]]$ is bounded by its single-projection mean square. For any Pauli expansion supported on words of at most $r$ nonidentity factors, this latter norm squared is at most $C_r$ times its full-trace squared norm. To verify this, restrict first to all words of exactly $s\le r$ factors. For a fixed word there are $O_s(L^j)$ words sharing $s-j$ sites, with at least $2j$ unmatched factors. The single-projection Gram matrix therefore has bounded absolute row sums. Sum the finitely many lengths by triangle inequality. The double commutator is a normalized sum of translates of finitely many traceless local words, giving the required bound. The same argument gives $\tau_P(H^2)=O(L)$, and also $E_0=o(L)$ for the spin-only trace by omitting the momentum projection.

## 2. How many pairs are averaged?

For every fixed $W$ the fraction of levels in any interval of length $2W$ is $O_W(L^{-1/2})$ in this precise symmetry block. Here is a proof including the effect of spin projection.

First the full trace has the small-argument estimate

$$
|\tau(e^{i(tH+u\sum_j Z_j)})|\le e^{-cL(t^2+u^2)}
\quad (|t|+|u|\le a_0). \tag{3}
$$

For completeness consider $K=sH+r\sum_j Z_j$ with real $s^2+r^2=1$. The Pauli terms are bounded and their support-overlap graph has fixed maximum degree $d$. The analytic log of $\tau(e^{zK})$ is bounded by $CL$ on a complex disk about zero of radius independent of $L$. To verify this directly let $Z_\Lambda$ be the trace exponential for any subset of term labels. Group the power series by the set of labels used. Disconnected components have disjoint supports and their weights factor by trace factorization and the multinomial count of interleavings. The weight $w(S)$ of a nonempty connected set of labels using each at least once has absolute value at most $(e^{C|z|}-1)^{|S|}$, by summing absolute values over multiplicities.

For $i\in\Lambda$, separate the connected component containing $i$, with $N[S]$ its closed neighborhood. Then

$$
\frac{Z_\Lambda}{Z_{\Lambda\setminus i}}
=1+\sum_{S\subseteq\Lambda\ {\rm connected},\,i\in S}
 w(S)\frac{Z_{\Lambda\setminus N[S]}}{Z_{\Lambda\setminus i}} .
$$

Inductively every such left ratio is within $1/2$ of one for sufficiently small $|z|$. The ratios on the right are bounded by $2^{(d+1)|S|}$ by deleting one label at a time in smaller sets. The number of size-$m$ connected sets through $i$ is at most $(d+1)^{2m}$ by traversing a spanning tree. A geometric series gives the induction, beginning with $Z_\emptyset=1$. Summing analytic logs of the ratios proves the disk bound. The linear term vanishes and $\tau(K^2)/L=30s^2/16+r^2$ by Pauli orthogonality at large $L$. Cauchy estimates bound the remainder by $CL|z|^3$ on a smaller disk, proving (3). The same real-argument expansion and Chernoff's inequality give exponentially small full-trace energy tails outside $|E|\le\epsilon L/2$, hence exponentially small block tails after the polynomial dimension cost.

Insert $e^{itH}$ into the projection formula. For rotations near $\pm I$, (3) applies since $H$ commutes with uniform rotations and the rotation axis can be chosen along $Z$. The integrated bound is $CL^{-3/2}e^{-cLt^2}$. Away from both endpoints $|\cos u|\le q<1$, with fixed $q>0$. Expanding $e^{itH}$ in Pauli terms, a word of $m$ terms touches at most $2m$ sites, giving a trace bound $q^{L-2m}$, hence a total bound $q^L e^{CL|t|/q^2}$. Every nonidentity translation costs at most $2^{-L/2}e^{CL|t|}$ by the cycle estimate. Taking $|t|\le a$ sufficiently small therefore gives

$$
|\tau_P(e^{itH})|\le C e^{-cLt^2}+C e^{-cL}.
$$

Majorize an interval about any $x$ by a constant times $\operatorname{sinc}^2(b(E-x))$, with $\operatorname{sinc}(z)=\sin(z)/z$, $2b<a$ and $bW<1$. Its Fourier transform is a bounded triangle supported on $[-2b,2b]$, by multiplying two integrals of exponentials. Integration proves the interval bound.

It follows that the fraction of ordered pairs with $|\omega|\le W$ is at most $C_W/\sqrt L$. Conversely at least half the levels lie in $[-C\sqrt L,C\sqrt L]$ by the second energy moment. Partition that interval into bins of length at most $W$. Cauchy–Schwarz on bin populations gives at least $cW/\sqrt L$ of all pairs in common bins, for fixed $W$ and large $L$. They satisfy the central cut. Excluding $|\omega|<a$ for any $0<a\le1$ removes at most $C_1/\sqrt L$, so sufficiently large fixed $W$ gives matching orders.

By the positive second and bounded zeroth and fourth moments, $\mu(a\le|\omega|\le W)$ is bounded below by a constant for small enough $a$ and large enough $W$. Indeed the rest of the second moment is at most $a^2\mu(\mathbb R)+W^{-2}\int\omega^4\,d\mu$. The central cut loses exponentially little mass, by the energy tail estimate and $\|A\|_{\rm op}^2=O(L)$. Dividing the retained mass by the retained fraction of ordered pairs gives exactly the $LD$-normalized mean, proving the fixed-band claims.

## 3. A low-frequency mass bound

Take $m\ge2$ and $m\le c_0 L$ for a small constant $c_0$. With periodic distance $r_{ij}$ form

$$
T_m=\frac{1}{\sqrt{Lm}}\sum_{i<j}(1-r_{ij}/m)_+ q_{ij}.
$$

In the block inner product, with both operators compressed by $P$, we have

$$
\|T_m\|\le C,\qquad \|[H,T_m]\|\le C/m,\qquad
\langle A,T_m\rangle\ge c/\sqrt m. \tag{4}
$$

The first bound follows from the Gram estimate in Section 1. For the second, an exchange on $i,k$ commutes with $q_{ij}+q_{kj}$ for $j$ distinct, because it commutes with the sum of the two spins on $i,k$. Thus only differences of the two profile values occur. These are $O(1/m)$ since $r_{ik}\le2$. There are $O(Lm)$ triples, each occurring with bounded multiplicity, so the same Gram estimate proves the bound. For the last inequality use (2). Identical bonds contribute $(1-1/m)(1/40+o(1))/\sqrt m$. There are $O(Lm)$ touching and $O(L^2m)$ disjoint terms, suppressed respectively by $O(1/L)$ and $O(1/L^2)$ before the normalization $1/(L\sqrt m)$. Their combined error is $O(\sqrt m/L)$ and is absorbed by choosing $c_0$ small.

Split the inner product at frequency $w$. Cauchy–Schwarz and (4) imply

$$
c/\sqrt m\le C\sqrt{\mu([-w,w])}+C/(mw).
$$

Taking $m=\lceil K/w^2\rceil$ with $K$ large gives $\mu([-w,w])\ge c' w^2$ when $C'/\sqrt L\le w\le w_0$ for suitable constants. For smaller $w$, $w^2=O(1/L)$. Separate the static weight $d_L$, discard exponentially small central-cut errors, and apply the pair fraction upper bound with fixed $w_0$. This gives (1).

## Limits and reproduction

A finite $G_L$ averaged below the Thouless scale is compatible with these results. A broad-band variance can carry a polynomial factor in addition to the inverse block dimension. The estimate for $T_m$ controls a cumulative mass **including** the static part and stops well above $L^{-2}$. It cannot extrapolate to the desired bin. No hypothesis of diffusion, absence of degeneracies or random eigenvectors was used.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [script](check.py) resolves momentum $\pi/2$ and projects the zero-magnetization words onto the eigenvalue two of total spin squared. It checks the moment and trial inequalities and the pair-count normalization using finite block spectra through $L=16$. These sizes do not measure the asymptotic plateau. [Output](check_output.txt) · [Work log](log.md)

## Related submissions

Our [PC-7347, #7979](https://github.com/OpenRSI-Foundation/physics-commons/issues/7979) considered single-site spin transitions, and [PC-8779, #7983](https://github.com/OpenRSI-Foundation/physics-commons/issues/7983) studied filtered row weights. Here I work with a quadrupole in one spin and momentum block and estimate its actual ordered-pair average.
