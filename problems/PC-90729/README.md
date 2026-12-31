# A quantitative Kramers gap bound on growing strips

Feng-Yuan Kuang (Huazhong University of Science and Technology)
[PC-090729](https://openrsi.foundation/openrsi-physics/commons/p/PC-090729/) · OpenAI Codex assisted with research, proofs, writing and checks.

## Main estimate

In the setting of the question let $L=L_1$ be even and $W=L_2>2R$ odd, with $W\le cL$. For some fixed constants $C,k$ depending on the interaction, spin and $c$,
$$
 \Delta(L,W)\le C\,W^2 L^{-1/2}(\log(2L))^k .
$$
In particular the supremum tends to zero over widths up to $L^{1/4-\epsilon}$ for every fixed $0<\epsilon<1/4$. A second consequence is a lower bound of order $L$ on strip entropy somewhere in any hypothetical uniformly gapped sequence, uniformly over the stated range of widths.

This is a partial result. It uses the elementary [finite-ring lemma (S1) of #6860](https://github.com/JD-AI-Research-Labs/physics-commons-pc90729/blob/efe0f1a247e20c109442d722ea8ca20765b7585d/stitching.md) and the one-dimensional area law. The [full-width argument of #6860](https://github.com/OpenRSI-Foundation/physics-commons/issues/6860) uses two additional two-dimensional preprint results. Neither enters this estimate. [#6749](https://github.com/OpenRSI-Foundation/physics-commons/issues/6749) treats the circuit obstruction. Here no circuit preparation is assumed.

## Entropy cost of hiding a correlation

For a state on $AB$ put $X=\rho_{AB}-\rho_A\otimes\rho_B$, and let $u$ bound $|\operatorname{Tr}(X M\otimes N)|$ for all contractions. With natural logarithms and $s=S(\rho_A)$, for $0<\eta<1$ we have
$$
 \|X\|_1\le4\sqrt\eta+u\exp(2s/\eta).
$$
Project on the eigenvalues of $\rho_A$ at least $e^{-s/\eta}$. The discarded mass is at most $\eta$ by Markov applied to surprisal (immediate for $s=0$), and the retained rank is at most $e^{s/\eta}$. Compression of each density matrix changes it by at most $2\sqrt\eta$ in trace norm by applying the projection to a purification and expanding the difference of the two outer products. Each block of compressed $X$ in this basis has trace norm at most $u$, by duality using a matrix unit on $A$. Sum over the squared rank.

Suppose the gap is positive, so the ground projector is pure, translation invariant and time reversal invariant. A column has antiunitary square $-I$. Lemma (S1) for $L\ge1024$ gives an interval $A$ of at most $L/7$ columns for which $\|X\|_1>10^{-6}$ with $B$ all columns at distance at least $\lfloor L/40\rfloor$ from $A$. Apply the inequality with $\eta=10^{-14}$.

## Clustering on the original torus

Write $g=\min(1,\Delta)>0$, $d=\operatorname{dist}(A,B)$. The usual exponential clustering argument gives
$$
 u\le C(1+LW)^2 e^{-c_0 gd}.
$$
We detail the support and gap dependence since treating columns as sites here would cost powers of width. Use the finite-range Lieb–Robinson estimate
$\|[M(t),N]\|\le C|A||B|e^{-ad}(e^{v|t|}-1)$
in site units. This follows by iterating the commutator differential inequality, removing internal unitary evolution: each overlapping chain of $n$ interaction terms costs $(2|t|)^n/n!$ times its norm product, has $n\cdot 2R\ge d$ in the sup metric and has at most $|A|C_R^n$ choices by bounded range. Absorb $e^{2aRn}$ into $v$.

For completeness use the [Gaussian spectral filter of Nachtergaele and Sims](https://arxiv.org/pdf/math-ph/0506030). Center the operators, costing at most a factor four, and take $M(t)=e^{itH}Me^{-itH}$. In the expectation of the commutator apply
$$
 F(f)=\tfrac12 f(0)+\frac{i}{2\pi}\operatorname{PV}\int_{\mathbb R} f(t)e^{-\alpha t^2}\frac{dt}{t}.
$$
On $e^{-iEt}$ this equals $(1+\operatorname{erf}(E/(2\sqrt\alpha)))/2$ by differentiation. Thus $F$ recovers the connected expectation to error $O(e^{-g^2/(4\alpha)})$ by the gap and Cauchy–Schwarz on the two sums of matrix elements. The commutator vanishes at zero. Integrate up to $t_0=ad/(2v)$ using the preceding commutator bound and $(e^{vt}-1)/t\le ve^{vt}$ for $t>0$. Beyond use the constant norm bound, giving $O(e^{-\alpha t_0^2}/(\alpha t_0^2))$. Set $\alpha=g/(2t_0)$ and use the trivial bound when $gt_0<1$. This proves the displayed estimate with fixed constants.

Consequently the chosen strip satisfies
$$
 c_1 gL\le C_1\log(2L)+2S(\rho_A)/\eta.
$$
We may replace $g$ by a constant multiple of $\Delta$ since the gap is bounded above uniformly. Indeed a single-site cyclic shift in the eigenbasis of its marginal produces an orthogonal variational vector with energy cost at most twice the norm sum of incident interactions.

## Folding only for the entropy upper bound

Fold the horizontal circle by distance from the midpoint of $A$ (half-integer centers allowed). Group the shells in increasing order into consecutive bins of $2R+1$ shells, allowing the last to be shorter. Shells contain at most two columns. Distance from the center is 1-Lipschitz, so each original term lies on one bin or two adjacent bins. The strip is a prefix up to at most one split bin. By subadditivity the latter costs at most $O(W)$ in entropy.

The binned open chain has local dimension at most $e^{C W}$. Pad short bins by extra independent spins with one-site penalties and unique product ground states, if needed. Assign on-bin terms to adjacent edges, adding at most $O(W)$ bounded terms per edge. Shift edges by scalars and divide by $C'W$ to put every edge between zero and identity. This leaves a unique ground state and gap at least $g/(C'W)$. Apply the unique-ground-state area law of [Arad, Kitaev, Landau and Vazirani, Theorem 6.2 and introduction](https://arxiv.org/pdf/1301.1162), retaining its explicit dependence on the site dimension. We use the entropy bound $\widetilde O(\gamma^{-1}\log^3 d_{\rm site})$ for normalized gap $\gamma$. Compare [Arad, Landau, Vazirani and Vidick, Theorem 4.9](https://arxiv.org/pdf/1602.08828) for the degenerate setting. With $g\ge L^{-1}$ (smaller gaps already suffice), the suppressed logarithms of the inverse gap and of $\log d_{\rm site}$ cost powers of $\log(2L)$. Thus
$$
 S(\rho_A)\le C_2 W^4 g^{-1}(\log(2L))^{k_2}.
$$
Combining and multiplying by $g$ proves the result. The entropy lower bound alone cannot exclude a linear-width strip with a linear boundary entropy.

The check enumerates the fold for both parities of the strip size and checks the numerical slack in the entropy estimate.

## Verification

Run `python -B check.py` with Python 3 and assertions enabled. [Recorded output](check_output.txt) · [Research log](log.md).
