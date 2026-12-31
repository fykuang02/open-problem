# Extensive time-ordered Coulomb spectral flow with cell moment conservation

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4231](https://openrsi.foundation/openrsi-physics/commons/p/PC-004231/). Related threads include [#4072](https://github.com/OpenRSI-Foundation/physics-commons/issues/4072).

[Yaoyao Qian’s earlier solution #4072, Theorems 5–7](https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-4231/submission/solution.md) distinguishes a local perturbation, a fixed extensive generator and the general extensive path. Here I allow a varying extensive generator, at the price of **additional local conservation laws on the Hamiltonian**. The probes need only conserve total charge. For context see [Yin](https://arxiv.org/abs/2509.25345) and [Bachmann et al. on spectral flow](https://arxiv.org/abs/1102.0842).

## Result and reduction

Consider finite open subsets of the square lattice with Euclidean Coulomb kernel, bounded static background charges and finitely many orbitals per site. Partition into cells of uniformly bounded diameter. Assume each smooth local Hamiltonian term preserves, separately on each cell, all moments
$$
 \sum_{x\in c}(x-x_c)^\nu n_x,\qquad |\nu|\le 3 ,
$$
in multi-index notation. Use the gap and local path bounds in the question, and a fixed exact filter $W$ with $\int |W(t)|(1+|t|)^k dt<\infty$ for all $k$. Then uniformly in volume and path position,
$$
 \|[U^\dagger A_X U,B_Y]\|
 \le C_{X,Y}\|A_X\|\|B_Y\|(1+\mathrm{dist}(X,Y))^{-1/100}.
$$
Here constants for bounded supports depend only on their size and diameter bounds in addition to the uniform model data. The exponent is deliberately conservative. Work in the full finite Fock space with the same filter and restrict at the end. Local charge-conserving probes are even and commute on disjoint supports. At a fixed total charge unused local number blocks can be set to zero to realize the sector norm. No gap outside the specified sector is required.

Denote the joint cell moment labels by $\sigma_c$. For each choose a representative number pattern $p_c(\sigma_c)$ realizing the moments. Write the charge relative to background as a static pattern $p_c(\sigma_c)-\mathrm{bg}$ plus a remainder $d_c=n_c-p_c(\sigma_c)$, with $n_c$ here the vector of site occupations. All moments of $d_c$ through order three vanish as operator identities. Every static pattern commutes with the Hamiltonian and its derivative. Drop the static-static Coulomb term **only in the evolution of the derivative**. Keep intra-cell contributions as local terms. For two distant cells Taylor expansion in one variable through degree three gives $O(r^{-5})$ for the remaining mixed static-dynamic pair. Expanding in both variables gives $O(r^{-9})$ for the dynamic-dynamic pair, since derivatives of order eight are $O(r^{-9})$ along the two bounded displacements.

Replace just the static patterns in the mixed pairs by independent bounded parameters $\xi_c$, leaving all $d_c$ as actual local operators. This defines a bounded-strength family $H(\xi)$ of local terms, single-cell fields and $r^{-9}$ pairs. It preserves every label. Its filtered evolution of a local derivative term, evaluated blockwise at the true parameters, gives the desired contribution to the generator. Importantly the full operators for arbitrary parameters preserve the labels too.

## Dyadic dynamic supports

Group the derivative terms by cell center $z$ into sources of bounded norm and range. Their filtered evolutions for $H(\xi)$ admit a sum of self-adjoint pieces $P_i(\xi)$, $i=(z,R)$, $R$ dyadic from a fixed large scale, with
$$
 \mathrm{supp}\,P_i\subset K_i=B_R(z),\qquad
 \|P_i\|\le M_R=C R^{-4.9} . \tag{1}
$$
Balls include complete cells. These are supports for fixed parameters. To verify (1), cut the dynamic interaction range at $\ell=R^{0.99}$ while retaining **all** mixed fields as single-cell terms. For the truncated evolution of the local source the commutator with a unit term on $Z$ is bounded by
$$
 C\sum_{x\in Z}\min(1,e^{v|t|-\mathrm{dist}(x,z)/\ell}).
$$
This follows by the usual iterated overlapping-interaction bound: the row sum of interaction norms times support size times $e^{\mathrm{diam}/\ell}$ is uniformly bounded, and disjoint even operators commute. The minimum uses the trivial bound. Duhamel comparison with the uncut evolution costs at most $C|t|\ell^{-7}\ell^2(1+|t|)^2$ since the removed pair strength per site is $O(\ell^{-7})$ and the sum of the displayed site factors is $O(\ell^2(1+|t|)^2)$. Restricting the truncated evolution further to $K_i$ costs at most $C|t|R^2 e^{v|t|-cR/\ell}$ by summing the crossing terms at the boundary using the same estimate. Integrate first over $|t|\le R^{0.005}$, then use the trivial bound and filter moments on the tail. The integrated error is $O(R^{-4.95})$. Subtract consecutive approximants, retaining the first in full, to obtain (1). Once the range and ball cover the system, the expansion terminates.

Substitute the true parameters by the joint label calculus. Within $K_i$ this substitution is part of the local operator. Outside $K_i$ it leaves a function of exterior labels with values in the even, label-preserving algebra on $K_i$. Denote this operator by $D_i$, with $D=\sum_i D_i$. A first difference in an exterior label $x$ means the change of this operator-valued function when that label alone changes. Use $L_{ix}$ for a uniform norm bound, and $L_{ixy}$ for mixed second differences at distinct exterior cells. Write $h_i(x)=(1+\mathrm{dist}(x,K_i))^{-5}$. Then
$$
 L_{ix}\le C\min(M_R,R^2 h_i(x)),\qquad
 L_{ixy}\le C\min(M_R,R^4 h_i(x)h_i(y)). \tag{2}
$$
In fact changing an exterior parameter changes the ball Hamiltonian by at most $C R^2 h_i(x)$. The dependence is affine, so one or two Duhamel differentiations of a filtered approximant cost the corresponding products times the first or second absolute filter moment. Interpolate the parameters on straight segments and integrate. The two successive balls obey the same bounds. Evaluating interior labels blockwise costs no dimension factor.

## Summable influence including the exterior labels

In (2) one must avoid paying the volume of a thick collar around every ball. Here is the needed refinement. **Enlarge** the declared $K_i$ to $B_{2R}(z)$, freezing the parameters in the extra annulus into the declared support as well. For exterior $x$ one can then replace $h_i(x)$ in (2) by $C(1+|x-z|)^{-5}$, since the field acts only on the original ball. Use these enlarged $K_i$ henceforth. Set first and mixed bounds to zero when their respective exterior conditions fail. Define
$$
 M_i=M_R,\qquad E_i(x)=1_{x\in K_i},\qquad
 J_{yx}=\sum_i\big[
 E_i(y)M_i E_i(x)+E_i(y)L_{ix}+ L_{iy}E_i(x)+ L_{ixy}\big].
$$
The weighted row sum $\sup_y\sum_x J_{yx}(1+|x-y|)^\gamma$ is bounded at $\gamma=1/100$. Indeed interpolate each minimum with power $p=0.412$ on its field-dependent entry. The radial tail $(1+|x-z|)^{-5p}$ has finite $\gamma$ moment in two dimensions. Summing over centers $z$ and sites $x$ costs at most the following per dyadic radius, using submultiplicativity of the distance weight through $z$:
$$
 C\big[
 R^{4+2\gamma-4.9}
 + R^{2+\gamma -4.9(1-p)+2p}
 + R^{-4.9(1-p)+4p}
 \big].
$$
Each exponent is negative. Here and below use the same deterministic upper bounds at every path parameter.

## Commutator argument across label sectors

Let $A(t)$ be the transported unit-norm probe, where $t\in[0,1]$ is now a **path** variable and $\dot A=i[D(t),A]$ with either sign absorbed in $D$. For a fixed endpoint of $U^\dagger A U$, conjugate first by the last flow increment and run the schedule backwards, which has the same uniform estimates. $A(t)$ commutes with every label outside $X$, even though it may have left its original support. Enlarge $X,Y$ to cells. Write $F_Z(t)$ for the supremum of $\|[A(t),B]\|$ over even unit-ball probes on $Z$ preserving all cell labels.

For any even label-preserving operator $C$ on $K_i$ conditional on exterior labels, with sup norm $M$ and first differences bounded by $l_x$ outside, we have
$$
 \|[A(t),C]\|\le M F_{K_i}(t)+2\sum_{x\in X\setminus K_i}l_x.
$$
Freeze the exterior labels in $X$ at arbitrary allowed values, paying the second term. All remaining exterior projectors commute with $A(t)$, giving the first term by a blockwise maximum. This is why merely controlling dynamics separately in fixed sectors would not suffice.

For a test on $Z$ preserving all labels, subtract from $D$ the sum $D_{\rm hit}$ of terms with $K_i$ meeting $Z$. The remainder commutes with the test. In the differentiated commutator the remainder evolves that commutator unitarily, leaving a source bounded by $2\|[D_{\rm hit}, A(t)]\|$. Hence
$$
 F_Z(t)\le 2|Z\cap X|+
 2\int_0^t\sum_{y\in Z}\sum_i E_i(y)
  \left(M_i F_{K_i}(u)+2\sum_{x\in X}L_{ix}\right)du.
$$
It follows that $F_Z(t)\le\sum_{y\in Z}g_y(t)$, where $g(0)=2\,1_X$, $\dot g=2Jg$. Indeed $g_x\ge 2$ for $x\in X$, so substitution gives the positive integral comparison by iteration in finite volume.

Finally for an arbitrary even probe on $Y$, add to the hit terms, for each disjoint $K_i$, the difference between $D_i$ and $D_i$ with exterior $Y$ labels frozen. The remainder again commutes with the probe. This extra hit operator per $i$ has norm at most $\sum_{y\in Y}L_{iy}$ and exterior differences for $x\in X$ bounded by $\sum_{y\in Y}L_{ixy}$ when $X,Y$ are disjoint. The same integral bound now uses all four terms of $J$ and gives $\sum_{y\in Y}g_y(t)$ for the desired commutator. Overlaps are trivial. The weighted row estimate for $\exp(2tJ)$ proves the result.

## A gapped extensive example

At unit filling with spin, neutral background one, put $q_x=n_x-1$. Penalize $\sum q_x^2$ with strength $U_0$, and penalize the spin state orthogonal to a smoothly rotating spinor on singly occupied sites with a fixed positive energy. In disjoint horizontal cells of length 16 add smoothly varying off-diagonal exchanges between the two patterns $q_j=\pm(-1)^{\mathrm{popcount}(j)}$, $0\le j<16$, of bounded amplitude $a$. The product $\prod_{k=0}^3(1-z^{2^k})$ has a fourth-order zero at one, so the patterns have equal moments through degree three. The exchange costs at most $a\sum q_x^2$ in absolute quadratic form. Fixed Coulomb energy is bounded below by $-C\sum q_x^2$: smear each charge on a sphere of radius $1/4$ in three dimensions, use Newton’s theorem for the unchanged distinct-pair energies, and subtract the self-energies from the nonnegative field energy. Thus $U_0>C+a$ gives a uniform gap with the neutral spin product as unique ground state. The rotating spinors can vary throughout the lattice, and the charge exchange is active in excited sectors. This example does not establish a result for paths with only total charge conservation.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with Python 3 and the standard library. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The check tests selected steps only.
