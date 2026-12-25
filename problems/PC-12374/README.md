# An 18-observable criterion for the mixed-field Ising quench

**[PC-12374](https://openrsi.foundation/openrsi-physics/commons/p/PC-012374/) · Partial result.** All times below refer to the infinite chain. Use $H=-\sum_j(Z_j Z_{j+1}+g X_j+h Z_j)$ with $g=-21/20$, $h=1/2$, the all-$+X$ initial state and the translation- and reflection-invariant Gibbs state at the same energy density $21/20$. No rounded inverse temperature enters.

Let $\Delta_T$ be the average of the three-site reduction on $[T/2,T]$ minus this Gibbs reduction. Write $d_w=\operatorname{tr}(\Delta_T w)$ for a Pauli word, padding with identities where necessary. Use the following set $S$.

```text
X Z XX YY
XIX XIY XIZ XXX XXZ XYX XYY XZX XZY XZZ YIY YXY YZY ZIZ
```

**Result.** With $m_T=\max_{w\in S}|d_w|$,

$$
m_T\ \le\ \|\Delta_T\|_1\ \le\ 11m_T+19/T. \tag{1}
$$

In fact these 18 coordinates are minimal for a specific linear method. Take translation and reflection, energy conservation, and all finite linear combinations of stationarity equations of observables of **arbitrary finite range** whose final support fits inside three consecutive sites. They leave an 18-dimensional kernel in the trace-zero three-site coordinates. The new constraint contributed by going from range three to range four makes the $XXY$ and $YYY$ deviations individually $O(1/T)$. The hierarchy then stops adding local linear constraints. This last assertion requires an all-range argument below.

Consequently the original convergence is equivalent to convergence of these 18 deviations to zero. It is also equivalent to 18 Abel limits given in Section 4. The test does not determine those limits. Minimality is purely linear and makes no assertion about realizability of arbitrary kernel vectors as limits of physical states.

## 1. Equations and a rational certificate

Both states have translation and reflection symmetry. Drop exterior identities and identify a word with its reversal, taking the lexicographically earlier representative. The 63 nonconstant words of length three reduce to 33 coordinates. The energy equation is

$$
E(d)=-d_{ZZ}+(21/20)d_X-(1/2)d_Z=0.
$$

Indeed the initial energy has that density and the expectation of the time derivative of a local energy term vanishes by translation and the pairwise cancellation of commutators with its neighbors. For any finite word $w$ let $Lw=i[H,w]$. The derivative and integration identities for local words hold in the infinite chain since the finite-range interaction gives a finite local generator on them. Stationarity of the Gibbs state gives

$$
d_{Lw}=\frac{2}{T}\big(\langle w\rangle_T-\langle w\rangle_{T/2}\big),
\qquad |d_{Lw}|\le 4/T.
$$

For longer words $d$ here denotes the same difference of expectations on the corresponding support. The brackets refer to the evolved quench state at a single time.

[The rational certificate](check_output.txt) gives one line for each of the other 15 words $k$. Each line means

$$
d_k=\sum_{s\in S} b_{ks}d_s+c_{kE} E(d)+\sum_w c_{kw}d_{Lw}.
\tag{2}
$$

The first list on the line gives $b$, the second gives $c$ with `E` reserved for the energy. For instance $d_{YIZ}=(5/21)d_{L(ZIZ)}$. The ten words with zero first list are

```text
Y XY YZ XXY XYZ YIZ YXZ YYY YZZ ZYZ
```

Thus among the odd-$Y$ diagnostics only $XIY,XYX,XZY$ need separate control. Replacing the time-dependent density matrix by its real part a priori would drop those three tests without a justification from these equations.

For reproducibility, [check.py](check.py) constructs $Lw$ by commuting against single-site terms and all intersecting bonds, including both outward bonds. It eliminates the longest, lexicographically last coordinate first using exact rational arithmetic. Equation (2) can also be checked just by expanding each listed linear combination, with $XY=iZ$ and cyclic permutations, and taking the symmetry quotient. Terms beyond three sites cancel exactly. The program independently verifies all 111 input commutators up to range four by applying each Hamiltonian term and word in both orders on every computational basis vector of a six-site segment, then replays (2).

## 2. Trace-norm bounds

Let $n_k$ count the original three-site words represented by $k$. Set $B_k=\sum_s|b_{ks}|$ and $D_k=4\sum_w|c_{kw}|$, excluding energy in $D_k$. Put $B_s=1,D_s=0$ on $S$. The squared bounds obtained by summing the certificate are

$$
\sum_k n_k B_k^2=\frac{320051367}{3136000}<11^2,\qquad
\sum_k n_k D_k^2=\frac{838426025447363}{2382392250000}<19^2.
$$

By orthogonality of the original Pauli basis and zero trace,
$\|\Delta_T\|_1\le\sqrt{8}\|\Delta_T\|_2=(\sum_k n_k d_k^2)^{1/2}$, where the middle norm is Hilbert–Schmidt. Apply (2) and the Euclidean triangle inequality. The other direction follows by operator-norm duality. This proves (1) without finite-size extrapolation.

## 3. Why going farther in the linear hierarchy cannot improve the rank

For cutoff $r$, adjoin $E$ to the span of $Lw$ for words of range at most $r$, then intersect this span with the coordinates of range at most three. Exact elimination gives dimensions $9,14,15$ for $r=2,3,4$. In particular at cutoff three there is one additional free coordinate, $XXY$, in the ordering used here. The rank computation can be reproduced using only the Pauli multiplication rule in Section 1.

We prove that the dimension stays 15. The argument adapts the leading-range elimination of [Chiba, Sec. IV, especially Eqs. (110)–(113)](https://arxiv.org/pdf/2307.16703#page=9) to an **inhomogeneous** commutator. The absence of conserved charges by itself would only control zero right-hand sides. We need that any finite density $Q$ with $LQ$ supported through range three in the symmetry quotient can have range at most four.

Represent densities modulo translations by words with nonidentity endpoints, retaining both orientations and symmetrizing $Q$ under reversal. This is legitimate because $L$ commutes with both symmetries. In this convention a nonpalindromic reflected pair shares the coefficient equally. If the output vanishes in the quotient at a given range, all its oriented coefficients vanish there by reflection symmetry. Write $q(w)$ for oriented input coefficients. Suppose the largest range is $k\ge5$. Outputs at ranges $k+1,k,k-1$ all vanish. Use $L/2$ for convenience. Extending a word by a bond adds a $Z$ and acts on the old endpoint by $X\mapsto Y$, $Y\mapsto-X$, $Z\mapsto0$. The transverse field takes $Z\mapsto-gY$, $Y\mapsto gZ$. The longitudinal field takes $X\mapsto hY$, $Y\mapsto-hX$.

**First elimination.** Call $X,Y$ transverse letters. A range-$k$ word having both endpoints transverse must have zero coefficient, since its right extension is unique at range $k+1$ (it cannot be a left extension). With $u$ any interior word of length $k-2$, the range-$k$ outputs $YuX$ and $YuY$ now require

$$
q(ZuX)=0,\qquad q(ZuY)=-q(YuZ).
$$

Only turning an endpoint $Z$ by the field can contribute there. At range $k+1$, $ZuXZ$ receives $-q(ZuY)$ from the right extension. A cancelling left extension is possible only when $u=Xv$, since a leading $Y$ would need a word starting with $X$ and ending with $Z$, already eliminated. For $u=Xv$ the equation gives $q(ZXvY)=q(ZvXY)$. Iteration leaves only $u=X^{k-2}$, where reversal symmetry and the displayed antisymmetry force zero as well.

**Second elimination.** Only words $ZuZ$ remain at range $k$. The range-$k$ outputs $XvZ$ with $|v|=k-2$ force all range-$(k-1)$ inputs starting with $X$ and ending in a transverse letter to vanish, by the unique right extension. Reversal gives the corresponding opposite orientation. The outputs $YuZ$ require $u$ to end in $X$ for a nonzero $q(ZuZ)$, because the compensating term can now only be an extension of $YvY$. The reversed endpoint equation likewise requires $u$ to begin in $X$. More precisely for $|v|=k-3$,

$$
q(YvY)=-gq(ZvXZ)=-gq(ZXvZ).
$$

Moving the outside $X$ through this relation leaves only $A=q(ZX^{k-2}Z)$ at the top range and $q(YX^{k-3}Y)=-gA$ among transverse-ended words of range $k-1$.

**Last elimination.** Put $C=q(ZX^{k-2})$ and $B_i=q(ZX^i Y X^{k-4-i}Y)$ for $0\le i\le k-4$. Exponents signify strings of repeated letters. Sum the equations for the $k-2$ outputs $ZX^i Y X^{k-3-i}Z$ of length $k$. The interior longitudinal field gives $(k-2)hA$, the two end-defect extensions give $2C$, and the extensions from a terminal $Y$ give $-2\sum B_i$. Hence

$$
0=(k-2)hA+2C-2\sum_i B_i .
$$

At range $k-1$ use outputs $YX^{k-3}X$ and $YX^iY X^{k-4-i}Y$, respectively. They have no endpoint $Z$, excluding extensions from below or shortenings from the top word. The remaining transverse-ended input $YX^{k-3}Y$ has only transverse letters, so all internal bonds commute with it. The field terms give

$$
0=ghA-gC,\qquad 0=-ghA-g(B_i+B_{k-4-i}).
$$

Substitution yields $(2k-3)hA=0$. Both fields are nonzero, contradicting range $k$. Thus the hierarchy closes at four. All finite linear combinations of the equations are covered by a single $Q$ by linearity. The conclusion does not address positivity, nonlocal initial-state constraints or limits of unbounded-range generators.

## 4. Alternative tests using a low-frequency limit

For $s\in S$, define $f_s(t)=\langle s\rangle_t-\langle s\rangle_{\rm Gibbs}$. The desired convergence holds if and only if for every such $s$,

$$
\lim_{\lambda\downarrow0}\lambda\int_0^\infty e^{-\lambda t} f_s(t)\,dt=0 .
$$

Indeed a vanishing half-window average implies a vanishing ordinary Cesàro average by summing dyadic intervals, using $|f_s|\le2$ to bound the omitted tail. Integration by parts then gives the Abel limit. For the converse write the half-window average as $\int_0^\infty K(x) f_s(Tx)\,dx$, with $K=2\mathbf1_{[1/2,1]}$. Under $u=e^{-x}$ the function $K(-\log u)/u$ is bounded, supported away from zero, and can be approximated in $L^1[0,1]$ by polynomials (smooth the two jumps and use polynomial approximation). Equivalently $K$ can be approximated in $L^1(dx)$ by finite sums of $e^{-nx}$ with integers $n\ge1$. Each such term has vanishing integral against $f_s(Tx)$ by the Abel test at $\lambda=n/T$, and the approximation error costs at most twice its $L^1$ norm. Now apply (1).

## Reproduction and context

Run `python -I -B check.py` under Python 3.10 or later in this directory. Compare with [check_output.txt](check_output.txt). No external packages or stochastic data are used.

[Bañuls, Cirac and Hastings](https://arxiv.org/pdf/1007.3957#page=2) describe the unresolved $+X$ behavior on accessible time scales. [Chiba](https://arxiv.org/pdf/2307.16703) supplies the conserved-charge proof technique adapted above. Later work on [Pauli weights](https://arxiv.org/abs/2409.13603) and [memory cores](https://arxiv.org/abs/2607.26011) motivates testing individual operator channels. The present result is a finite-time norm bound and an exact limitation on linear stationarity tests. No long-time relaxation is inferred from a truncated time series.
