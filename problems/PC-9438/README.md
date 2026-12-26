# PC-9438 · A two-insertion obstruction to uniform reduced-resolvent estimates

## Result and quantifiers

Under the assumptions in the [Commons question](https://openrsi.foundation/openrsi-physics/) there is a negative answer for general random single-qubit laws. Even in the zero-momentum diagonal sector, bounds with **one common positive time exponent for every positive power of G** fail for a residual set of smooth, everywhere positive single-site laws in the example below. Only the case of two insertions of V is needed. The separate single-insertion estimate holds in this example.

Here residual means containing an intersection of countably many open dense sets in the smooth topology. It assigns no probability to laws. This existence argument leaves open a prescribed law such as Haar or a particular Gaussian construction, estimates with exponents depending on the order, and the spectral statistics of the deformed circuit. In particular this does not imply a departure from random-matrix behavior.

The target is motivated by [Riddell et al., Assumption 2, Eq. (65)](https://arxiv.org/pdf/2402.19096). The essential distinction is between studying individual finite strips and controlling their entire family with one time exponent.

## A physical brickwork family

Let $0<\delta\le 1/200$ and use

$$
U_\delta=\exp[i(\pi/4-\delta)(X\otimes X+Y\otimes Y)].
$$

Even bonds have gate $U_\delta(u\otimes v)$, odd bonds $U_0(u\otimes v)$. Every occurrence of a spatial gate has its own independent $u,v\in SU(2)$, reused throughout time. Their common probability density $\rho$ relative to Haar is strictly positive and smooth. These are independent generic rotations on both sublattices and layers, with the same null sets at every finite volume as independent Haar rotations. They break the clean magnetization law and impose no time-reversed layer pairing or common physical time reversal. The symmetric **clean** circuit used below is only an extrapolation point. $U_0$ is interacting iSWAP, and the deformation breaks dual unitarity already on one layer, as its reshuffling has a column of squared norm $1+\sin^2(2\delta)$.

The symmetry statement concerns physical symmetries imposed on the random circuit. For example, varying the first rotations independently gives the family $F R$ for fixed remaining layers $F$ and arbitrary product rotations $R$. A common conserved operator must commute with all $R$, hence is scalar. A common antiunitary reversing the period would have to send $R$ to $F R^{-1} F^\dagger$, impossible since conjugation preserves multiplication order and inversion reverses it on a nonabelian group. For any preassigned nontrivial symmetry of either kind the exceptional set has measure zero by real analyticity. As usual this excludes artificial antiunitaries built separately from each full spectral decomposition.

Write $D(g)_{(b,b'),(a,a')}=g_{a'b',ab}$ for the spatial reading of a gate. On $2t$ temporal wires the single-copy spatial cell $A_\delta$ applies the even reshuffling on pairs $(0,1),(2,3),\ldots$, followed by the odd reshuffling on pairs $(1,2),(3,4),\ldots,(2t-1,0)$. The same matrix is used on all pairs of each sublayer. On Hilbert-Schmidt operators the doubled transfer is

$$
T_\delta(X)=\mathbb E A_\delta X A_\delta^\dagger.
$$

Let $S$ translate by one pair and $P=t^{-1}\sum_{j=0}^{t-1}S^j$. Every $A$ commutes with $P$. Work on $PXP$ with $e=P/\sqrt{\mathrm{Tr}P}$. At zero deformation both $T_0$ and its adjoint fix $e$ and $T_0$ is contractive.

For clarity, the peripheral hypothesis follows here from [Bertini, Kos and Prosen, Lemmas 1–2 and Theorem 1](https://arxiv.org/pdf/2012.12254). Indeed $D(g(u\otimes v))=(v^T\otimes I)D(g)(u\otimes I)$. Equality in the Hilbert-space norm of the average at a peripheral eigenoperator forces the same eigenrelation for every choice of rotations by full support. At the external cut it must commute with arbitrary collective rotations separately on each parity, by varying the entering and exiting legs. Between the two clean reshufflings the intervening operator must also commute with both parities by varying the two internal legs. These are precisely the clean eigenrelation and magnetization commutators of their Lemma 1, up to interchanging the sublattices. Both clean reshufflings are iSWAP, hence in their interacting class. The only peripheral operators lie in the span of pair translations and are fixed. On $PXP$ this gives one dimension. Contractivity excludes Jordan growth.

## What a uniform power estimate would imply

Use $Q=I-|e\rangle\langle e|$ on this sector, $G=Q(I-T_0)^{-1}Q$ with inverse on the complement, $V=(T_\delta-T_0)/\delta$, and set

$$
a=\langle e,T_\delta e\rangle,\qquad
H_l=\langle e,T_\delta T_0^l T_\delta e\rangle,\quad l\ge0.
$$

For a word of independent cells with ordered product $A$, each such scalar is $\mathbb E\,\mathrm{Tr}(P A^\dagger A)/\mathrm{Tr}P\ge0$. For $a$ the odd layer cancels and $A^\dagger A=B^{\otimes t}$ with $B=D^\dagger D$ for an even gate, $\mathrm{Tr}B=4$ and $\|B\|<2$. Indeed $\|D_\delta-D_0\|_F\le4\delta$ even with the same local rotations. For $j\ne0$ modulo $t$ put $d=\gcd(t,j)\le t/2$. Then

$$
\mathrm{Tr}(S^j B^{\otimes t})=(\mathrm{Tr} B^{t/d})^d
\le 4^d 2^{t-d},\qquad \mathrm{Tr}(S^j)=4^d .
$$

Since $t\,\mathrm{Tr}P\ge4^t$, we have $|a-1|\le 2t\,2^{-t/2}$. This proves the single-insertion estimate at fixed nonzero $\delta$.

Suppose now $|\langle e,V G^k V e\rangle|\le C e^{-\beta t+\alpha k}$ for all $k\ge1$ with $\beta>0$. Absorb the fixed two-insertion cost into $C$. For $|z|<1$,

$$
F_t(z)=\sum_{l\ge0}(H_l-a^2)z^l
=\delta^2\langle e,V Q(I-z T_0)^{-1} Q V e\rangle .
$$

At each finite $t$, the projected resolvent near $1$ has expansion
$z^{-1}\sum_{h\ge0}[-(1-z)/z]^h G^{h+1}$. The assumed *scalar* bounds extend its sandwich to a disk about $1$ of radius independent of $t$, with $|F_t|\le C' e^{-\beta t}$ on a smaller such disk, by the identity theorem on the overlap. No uniform matrix resolvent estimate is used.

Choose a real $r<1$ in that smaller disk near $1$. Positivity gives

$$
\sup_{|z|\le r}|F_t(z)|\le \sum_l H_l r^l + a^2/(1-r)
\le |F_t(r)|+2a^2/(1-r)=O(1).
$$

Inside $|z|<r$ remove a small closed disk contained in the overlap near $1$ and disjoint from zero. On the remaining region the subharmonic function $\log|F_t|$ is bounded by the harmonic interpolation of its two boundary bounds. The harmonic measure of the removed circle is strictly positive by the strong maximum principle and has positive minimum on a small circle $|z|=s$ around zero. Thus $|F_t|\le C''e^{-bt}$ there for some $b>0$. Cauchy's inequality and the bound for $a$ imply, after reducing $b$,

$$
|H_l-1|\le C_*s^{-l}e^{-bt}\qquad(l\ge0,\ t\ge1). \tag{1}
$$

This is the step that uses uniformity in the resolvent power.

## Transferring an open set of estimates to a clean strip

Let $\mathcal D$ be the strictly positive smooth normalized densities on $SU(2)$, an open subset of an affine Fréchet space and hence Baire. For each integer $J\ge2$, let $E_J$ be the set satisfying $|H_l-1|\le J^{l+1}e^{-t/J}$ for all $l,t$. These are relatively closed by continuity of the finite integrals. Every law satisfying the requested bound lies in their union by (1).

Suppose $E_J$ contains a neighborhood of $\rho_0$ in $\mathcal D$. Fix $n=l+2$. There are $4n$ independent single-site draws in the word. Each draw occurs in a polynomial of total degree at most $2t$ in the real coordinates on the unit three-sphere $SU(2)$, counting the conjugate sheet too. We can therefore reproduce evaluation at the identity by a signed, smooth, normalized density $K_t$ with polynomial growth of every fixed derivative norm.

Here is a direct construction. Take the real space of restrictions of polynomials of degree $\le2t$ with its Haar inner product. For an orthonormal basis $p_i$ use $K_t(x)=\sum_i p_i(I)p_i(x)$. Reproduction and normalization follow immediately. The diagonal of this kernel is constant by rotation invariance and equals the dimension, at most $\binom{2t+4}{4}$. Cauchy-Schwarz gives this same supremum bound. Along coordinate-plane rotations each such polynomial is trigonometric of degree at most $2t$. Differentiating its Fourier series costs at most $O((1+t)^2)$ times the supremum per derivative. These vector fields span the tangent bundle and preserve the polynomial space, giving polynomial control in each fixed smooth seminorm.

Consequently $\rho(u)=(1-u)\rho_0+uK_t$ remains positive and in the neighborhood for $0\le u\le h_t=c(1+t)^{-D}$ with $0<c\le1$ and fixed $D$, since finitely many seminorms suffice. $H_l(\rho(u))-1$ is polynomial of degree at most $4n$ in $u$. Interpolating at $4n+1$ equally spaced nodes on $[0,h_t]$ to evaluate at $1$ costs at most $C_n h_t^{-4n}$ by the Lagrange formula. At $1$ reproduction in all draws gives exactly the word with identity rotations, denoted by a superscript c. Thus

$$
\limsup_{t\to\infty}|H_l^{\rm c}-1|^{1/t}\le e^{-1/J}
\quad\text{for every fixed } l. \tag{2}
$$

There is no interchange of the large-width and large-time limits. The polynomial cost can grow with each fixed width.

## Clean strips have arbitrarily slow rates

First remove the temporal momentum projector. Write $A$ for this clean word and $h_t^{\rm c}=4^{-t}\mathrm{Tr} A^\dagger A$. Both clean undeformed spatial gates are Clifford since iSWAP is SWAP times a diagonal product of phase gates and controlled Z. In the Pauli-string basis with unscaled strings, the coefficient $\ell^1$ norm is submultiplicative and invariant under Clifford conjugation. Factoring a deformed gate as a clean gate times $I+E$ costs at most $1+8\delta$ in this norm, because $\|E\|_F\le4\delta$ and the two-site Pauli coefficient $\ell^2$ norm is $\|E\|_F/2$. Moving the clean factors through all insertions, they cancel from $A^\dagger A$, leaving only $4t$ perturbation factors. Any Pauli string $R$ satisfies $|\mathrm{Tr}(S^jR)|\le4^d$ by taking the trace along each cycle of pairs. Including the normalization correction gives

$$
|H_l^{\rm c}-h_t^{\rm c}|\le 2t\left[(1+8\delta)^4/2\right]^t. \tag{3}
$$

The base is below one independently of $n$.

Now read the untwisted contraction in physical time. It equals
$h_t^{\rm c}=\mathrm{Tr}_{\rm super}\mathcal B_n^t$. The channel $\mathcal B_n$ acts on sites $1,\ldots,2n-1$. Attach fresh maximally mixed qubits at $0,2n$, apply the even layer on $(0,1),(2,3),\ldots,(2n-2,2n-1)$ with only the first and last even bonds deformed, then the undeformed odd layer on $(1,2),\ldots,(2n-1,2n)$ and discard the ends. Indeed in $\mathrm{Tr}A^\dagger A$ the two external pairs of indices per period are identified across the two sheets, one incoming and one outgoing index at each end. Summing them implements preparation of unnormalized identities and ordinary output traces. The factor $4^{-t}$ normalizes both inputs. All internal sites close periodically in time, which is the superoperator trace.

Let $M=2n-2$ and $r_0=\sin^2(2\delta)>0$. On the span of single-site $Z_j$ for $1\le j\le M$, the channel is a weighted cycle

$$
1\to 2\to 4\to\cdots\to M\to M-1\to M-3\to\cdots\to 1
$$

with weight $r_0$ on edges leaving $1$ and $M$ and unit weights elsewhere. For $M=2$ both edges carry $r_0$. Full iSWAP exchanges longitudinal Paulis. A partial iSWAP retains a fraction $\cos^2(2(\pi/4-\delta))=r_0$ of a longitudinal Pauli on its original site after tracing the other qubit against the maximally mixed input. At the left boundary this trace is immediate. At the last even bond the next odd iSWAP with the fresh right qubit completely depolarizes site $2n-1$ when the outer qubit is discarded, killing all terms traceless there. These facts give the stated invariant cycle exactly.

The eigenvalue $r_0^{2/M}=r_0^{1/(n-1)}$ tends to one. The identity gives a separate fixed eigenvalue by unitality. Hence

$$
\limsup_{t\to\infty}|h_t^{\rm c}-1|^{1/t}\ge r_0^{1/(n-1)} .
$$

Indeed the trace power sum after subtracting one fixed eigenvalue has generating function with a pole at the reciprocal of each remaining nonzero eigenvalue. Algebraic multiplicities are positive, so none cancel. Taking a sufficiently large **fixed** $n$ contradicts (2) and (3). Thus every $E_J$ has empty interior, proving the residual obstruction. Intersecting also over a countable sequence of nonzero deformations tending to zero gives a common residual family failing at arbitrarily small perturbations.

## Checks and limits

Run **python -B -I -X utf8 check.py** in this directory. The checks use direct matrix contractions and a separately built open channel. Larger deformation in the channel tests improves conditioning and only tests exact algebraic identities. The obstruction relies on positivity, fixed numbers of quenched draws per strip, and a uniform exponent over powers. The interpolation argument does not construct a named bad law or exclude additional assumptions on the disorder.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
