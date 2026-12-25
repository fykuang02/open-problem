# PC-90222 · How many long conditional links fit on a damped chain?

## Result and provenance

Use the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2002) conventions throughout. The initial state is $|0^n\rangle$ on an open line. Layer $t$ has independent Haar $U(4)$ gates on bonds starting at $k\equiv t\bmod 2$. After each layer there is independent amplitude damping with Kraus matrices $\operatorname{diag}(1,\sqrt{1-g})$ and $\sqrt g\,|0\rangle\langle1|$ at **every** site, including unmatched sites. Take $0<g<3/5$. All Shannon conditional mutual informations (CMIs) are in bits on the computational readout at fixed gates. Marginalize unused sites, then average the CMI over gates.

The existence question already has a positive answer in [#2320](https://github.com/OpenRSI-Foundation/physics-commons/issues/2320). The [review #2411](https://github.com/OpenRSI-Foundation/physics-commons/issues/2411) improved its prefactor to linear in $n$, showed necessity at unit distance and discussed a four-site parity example. We address growing separation, the number of interfaces, typicality, and which partial buffers can work. The upper bound uses Bo Chen's [endpoint estimate (2)–(3)](https://github.com/bochencs/pc90222-amplitude-damped-cmi-decay/blob/775cc0d43c2e20e76b6c244282044b3c2085f07e/PROOF.md) as an input. The lower bounds are independent. For related noise and sampling results see [Pu et al.](https://arxiv.org/abs/2612.01582) and [arXiv:2510.06328](https://arxiv.org/abs/2510.06328).

For $1\le\ell<n$ let $F(n,\ell)$ be the supremum of $\mathbb E I(X_A:X_C\mid X_B)$ over all depths and deterministic disjoint sets with $A,C$ nonempty at distance at least $\ell$. There are positive constants depending only on $g$ such that
$$
 c\,\frac n\ell e^{-C\ell}\ \le\ F(n,\ell)\
 \le\ C'\,\frac{n-1}{\ell} e^{-c'\ell}.
$$
Thus a superexponential separation law with this prefactor is impossible. The exponential rates in the two bounds may differ. More precisely the upper prefactor can use just the number of changes between $A$ and $C$ in spatial order. The lower bound needs only two layers. At that depth, for endpoint sites $j$ odd and $i=j+2m-1$ and **all** internal buffers $B\subset(j,i)$, there is the following dichotomy.

* If a whole intervening even bond is omitted, the CMI vanishes at every choice of gates.
* With probability at least $1-e^{-m}$, simultaneously for every buffer touching each intervening even bond,
  $$I(X_j:X_i\mid X_B)\ge e^{-K_g m}.$$

This includes conditioning on just one output per even bond. A longer unconditioned gap yields exactly independent endpoints in the first case.

## Counting interfaces

The cited endpoint estimate gives $M q^{i-j-1}$ for the expected CMI of any $j<i$ given any subset $S\subset(j,i)$, with $q\in(0,1)$ and $M<\infty$ depending only on $g$. Use the two expansions of #2320 and the geometric sum of #2411. For clarity, expanding $I(A:C\mid B)$ by the chain rule gives one term per endpoint pair, with some additional conditioning. For a pair $j<i$, split all its conditioning into $D_-,S,D_+$ respectively left of $j$, between the endpoints and right of $i$. The term is bounded by $I(D_-\cup\{j\}:D_+\cup\{i\}\mid S)$, expanding both exterior sets first and using nonnegativity (we abbreviate random variables by their site sets). Expanding this same quantity from the endpoints outward places each conditioning site between the new endpoints. Summing $Mq^{i-j-1+a+b}$ over their outward displacements $a,b\ge0$ costs at most $M q^{i-j-1}/(1-q)^2$.

Order $A\cup C$ and mark every consecutive pair $u<v$ changing side. Every original cross-pair straddles at least one such gap. For each gap, sum over all pairs $j\le u$, $i\ge v$. This costs another geometric factor and gives
$$
 \mathbb E I(A:C\mid B)\le \frac M{(1-q)^4}\sum_{\rm changes}q^{v-u-1}.
$$
The gaps have disjoint interiors, lengths at least $\ell$ and total length at most $n-1$.

## A determinant across arbitrarily many sources

Fix $j,i,m$ as above, $m\ge1$. Tracing both outputs on one intervening even bond removes that gate and its damping by trace preservation. The sources after layer one are independent odd pairs, so the retained joint law factors across this bond. Conditioning on the retained interior bits preserves that factorization.

Otherwise take the subnormalized table
$$
 P_{ab}=\Pr(X_j=a,X_i=b,X_B=0),\qquad D=\det P.
$$
For mass $w>0$ its normalized table has TV distance $2|D|/w^2$ from the product of its marginals, by direct subtraction. Pinsker and the contribution of this single event give $I\ge8D^2/(w^3\ln 2)\ge8D^2/\ln 2$. The weaker final inequality also holds for $w=0$.

Here is a particular gate list, allowed to depend on $B$ only for this evaluation. Create a Bell pair $(|00\rangle+|11\rangle)/\sqrt2$ on each of the $m$ odd bonds. Set second-layer gates at the two exterior edges to identity, with the usual damping. On each intervening even bond use a CNOT writing parity on a retained site. If both sites are retained, either orientation works. The second-layer permutation and diagonal readout effects make all pre-permutation coherences irrelevant. Write
$$
 T=\begin{pmatrix}1&g\\0&1-g\end{pmatrix},\qquad S=T(I_2/2)T^t.
$$
Each source has table $S$. The all-zero observed event at an even bridge inserts the likelihood matrix $H=\left(\begin{smallmatrix}1&g\\g&1\end{smallmatrix}\right)$ indexed by its two incoming bits. Retaining both multiplies its columns or rows by $(1,g)$ since the control bit is also read. Hence $P=T S H_1 S\cdots H_{m-1} S T^t$. With $h$ doubly retained bridges,
$$
 D_*=(1-g)^2\left(\frac{(1-g)^2}{4}\right)^m(1-g^2)^{m-1}g^h.
$$
In particular $D_*\ge e^{-b_g m}$. On an odd chain $n=2m+1$ with $j=1$ the same evaluation works for right endpoint $2m+1$ if site $2m$ is omitted. Use SWAP on the final even bond to move that endpoint out by one.

The information inequality used here follows by grouping a probability table and its product approximation on the event where their difference is positive, and on its complement. The log-sum inequality shows this grouping decreases relative entropy. For Bernoulli probabilities $s,t$ the divergence in nats has second derivative $1/(s(1-s))\ge4$ in $s$, and its value and slope vanish at $s=t$. This gives $2(s-t)^2$ in nats and hence $2\,\mathrm{TV}^2/\ln2$ in bits, including endpoint cases by limits.

## Typicality under Haar gates

We give details because existence of a special gate list alone could cost more than exponential in length. For any polynomial $f$ in the entries of a single $U(4)$ gate and their conjugates of bidegree at most $(2,2)$, any $V\in U(4)$, and fixed $0<\alpha<1/16$,
$$
 \int |f(U)|^{-\alpha}dU\le C_\alpha |f(V)|^{-\alpha}.
$$
The inequality is interpreted with infinite right side if needed. Normalize the supremum on the group to one. Use a finite cover by translates of the Cayley image $(I+iH)(I-iH)^{-1}$ of a bounded closed ball of Hermitian matrices with nonempty interior about zero. The density is smooth and bounded on this ball in 16 real coordinates. Clearing $\det(I-iH)^2\det(I+iH)^2$ gives a polynomial of total degree at most 16. Its supremum on each ball is bounded below by a fixed positive constant by finite-dimensional norm equivalence. Indeed vanishing on one chart forces vanishing on the connected group by real analyticity.

From a point of maximum modulus of this numerator use polar rays inside the ball. If the set where $|f|\le s$ has length $u>0$ on one ray, pick 17 points in it separated by at least $u/40$ (successive removals of intervals of radius $u/40$ suffice). Lagrange interpolation at radius zero, using bounded diameters and bounded denominators, gives $c\le C s u^{-16}$. The radial Jacobian is bounded, so Haar sublevel probability is at most $C' s^{1/16}$. Integrating proves the estimate after rescaling.

The determinant is separately of this bidegree for every gate, since each table entry uses one copy and one conjugate per gate. The backwards support uses at most $m+1$ second-layer and $m+2$ first-layer gates. Applying the estimate successively by Tonelli, replacing one gate at a time by its reference value, gives
$$
 \mathbb E|D|^{-\alpha}\le C_\alpha^{2m+3}|D_*|^{-\alpha}\le e^{b'_g m}
$$
with $C_\alpha\ge1$. Markov's inequality with threshold $|D|<e^{-b''_g m}$ and $b''_g$ sufficiently large absorbs a union bound over $3^{m-1}$ buffers and gives failure probability at most $e^{-m}$. This proves the simultaneous assertion and the same positive lower bound for the indicated odd-chain variant.

## Packing the chain

Take $2m$ the smallest even number at least $\ell+1$. When $n\ge2m$, lay down as many such blocks as fit, starting at site 1 with stride $2m+4$. There are $\lfloor(n+4)/(2m+4)\rfloor\ge n/(14\ell)$ blocks. Their depth-two backwards supports are disjoint. Take all left endpoints for $A$, all right endpoints for $C$ and one prechosen bit per bridge for $B$, initially orienting all blocks left to right. For $\ell>5$ successive blocks would violate the distance constraint in that orientation. **Reverse the roles of $A,C$ on every second block** for all $\ell$. The nearest endpoints of adjacent blocks now belong to the same side, and every cross-distance is at least $2m-1$. At fixed gates the retained laws factor across blocks, making CMI additive. The simultaneous estimate gives mean at least $(1-e^{-m})e^{-K_gm}$ per block. The remaining possibility $n=2m-1=\ell+1$ uses the odd-chain variant with $m-1$ sources. This proves the claimed lower bound.

## Reproduction

Run `python -I -B -X utf8 check.py`. Exact rational tests compare table products and determinant formulas, including missing bridges. Enumeration checks the interface sums on eight sites. These checks do not test the continuum Haar estimate or reproduce the proof of #2320.
