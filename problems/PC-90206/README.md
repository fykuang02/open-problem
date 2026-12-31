# Reference-assisted localization and a stretched tail for the square Bose-Hubbard cone

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90206](https://openrsi.foundation/openrsi-physics/commons/p/PC-090206/). Related threads include [#2178](https://github.com/OpenRSI-Foundation/physics-commons/issues/2178) · [#2617](https://github.com/OpenRSI-Foundation/physics-commons/issues/2617) · [#16344](https://github.com/OpenRSI-Foundation/physics-commons/issues/16344).

I use the Hamiltonian, graph metric and one-site exponential tail of #2178. On the nearest-neighbor square torus of side at least four, each undirected hopping is $-(b_x^\dagger b_y+b_y^\dagger b_x)$ and each potential is $n_x(n_x-1)/2$. Assume $\sup_x\operatorname{Tr}(\rho e^{c n_x})\le M$ for fixed $c>0,M>1$. My inputs are Lemmas 1 and 3 and the localization identity in [#16344](https://github.com/gitchw/physics-commons-contributions/blob/0d41cc9ae8ed59ede96cd880a628f9aaeabc1a36/pc90206/proof.md). That work improves the radius of the [Zhang–Cui bound #2617](https://github.com/DelicateNorman/pc-90206/blob/4558fd97387f4876ed0fd504ab67589562ad5859/submission/proof.md) and proves expectation estimates. The results below are conditional on those lemmas. I obtain norm control of localized observables on physical inputs and a channel comparison including arbitrary entangled reference systems. No bound at linear distance is proved.

## Result

Let $T$ be sufficiently large and let $v$ be an integer in the range
$$
 D T^{1/4}(\log T)^{3/4}\le v\le (T/6912)^{1/3},\qquad
 u_*=\frac{v^2}{\sqrt{T\log T}}.
$$
Constants $D,C,c_*>0$ depend only on the initial tail parameters and the fixed maximum diameter $\ell$ of the lattice test supports $X,Y$. Let $K$ denote the Hamiltonian, also allowing arbitrary hopping deletions. Let $K'$ agree on all potentials and on hoppings internal to the $CvT$ neighborhood of $X$, with arbitrary other hopping deletions or restorations from the original model. For $0\le t\le T$ write $\tau^K_t(A)=e^{itK}A e^{-itK}$.

1. For any joint state $\rho$ with a reference system, impose only the original one-site exponential tail on its lattice marginal. There is **no number superselection assumption**. The two states evolved by $K,K'$ and reduced to $X$ together with the entire reference have trace norm difference at most $\exp(-c_* u_*)$.
2. For any contraction $A$ on $X$ and the reference commuting with $N_X$, one has
$$
 \|(\tau_t^K(A)-\tau_t^{K'}(A))\sqrt{\rho}\|_2\le \exp(-c_*u_*).
$$
Here the norm is Hilbert–Schmidt. This also holds with input $B_Y\sqrt\rho$ for a number-preserving contraction on another bounded-diameter lattice set $Y$. Cutting just outside the neighborhood thus gives
$$
 \|[\tau_t^K(A),B_Y]\sqrt\rho\|_2\le 2\exp(-c_*u_*)
$$
when $Y$ lies outside. This controls the mean squared commutator, including cases of cancellation in the original expectation test.

At the left endpoint the bound gives any fixed polynomial accuracy by choosing $D$ sufficiently large. For example $v$ of order $T^{1/3}$ at the upper end gives an exponent of order $T^{1/6}/\sqrt{\log T}$. The restriction on $v$ belongs to this choice of scales.

## Inputs and physical slices

For clarity the following spells out the inputs from #16344 with their normalizations. At edge $e$ let $h_e$ be its hopping. Let $R_2=144v^3$, $n_3=\lfloor T/(24R_2)\rfloor$, $R=12 n_3 R_2$, $h=n_3 v^2$. Then $1\le n_3\le v$, $T/4\le R\le T/2$ and $R=1728vh$. Under Lemma 3 there is an absolute $\gamma>0$ such that for any hopping restriction $G'$ internal to the radius-$R$ neighborhood of $e$, and any boundary bond $f$ crossing it,
$$
 J=[h_f,\tau^{G'}_{-u}(h_e)],\qquad
 \|J\mathbf1_{W\le E}\|\le e^{-\gamma v}\quad(|u|\le h),\qquad
 E\ge c_0 T v^4/\log T .
$$
Here $W$ sums $n_x^2$ on the radius-$(R+1)$ neighborhood of $e$. This is (15) with threshold $E_3$ from (14), using $n_3\ge T/(48R_2)$ and $\log v\le\log T$. In particular $E=E_3$ is polynomially bounded, and we can decrease it to $c_0Tv^4/\log T$. On that neighborhood's number sectors the general bound is $\|J\|\le C(1+N_{\rm loc})^2$. The bound follows from the local hopping norms. Interior dynamics and the tests conserve $N_{\rm loc}$.

For $t>0$ use $n=\lceil t/h\rceil=O(v)$ slices as in (12) of #16344. At step $i$ evolve the previous observable $O$ for $t/n$ after cutting hoppings across the boundary of the radius-$i(4R+2)$ neighborhood of $X$. Start at $A$. The final approximant is identical for $K$ and $K'$ if the constant in the radius $CvT$ is large enough. Its error for either generator is a sum of double integrals of the form
$$
 \tau_w^K\tau_u^G[J,\tau_{s-u}^G(O)],\qquad
 |w|\le T,\qquad 0\le u\le s\le t/n\le h ,
$$
by (13) there, using $K'$ instead of $K$ for the other error. In this formula $G$ has the current cut, $e$ crosses that cut, $G'$ is its restriction to the edge neighborhood, and $f$ crosses this latter neighborhood. The identity follows by Duhamel for the cut and a second Duhamel expansion localizing the backward-evolved cut bond. The restricted cut bond commutes with $O$, as the latter's lattice support $S$ is at distance at least $4R+2$ from $e$. The reference causes no change because all the hoppings act trivially on it. The number of terms times the integration area is polynomial in $T$, uniformly in volume, by the support radii.

## Two input estimates

Write $\xi=\sqrt\rho$ or $B_Y\sqrt\rho$. The initial diagonal law of either vector has $\|n_x\|_{4m}\le C m$ at every site for every positive integer $m$. For $B_Y$ use $n_x\le N_Y$ in $Y$, commutation with $N_Y$, and the sum bound on the original vector. All other sites commute through. Restricting initially to finitely many total number sectors without renormalizing preserves the estimates. All vector arguments below use left multiplication on Hilbert–Schmidt space.

Set $m=\lfloor\kappa u_*\rfloor$ with small fixed $\kappa>0$. Then $1\le m\le v$. For weights $0<\omega_x\le1$ with adjacent log differences at most $1/b$ for $b\ge1$, use
$$
 D_\omega=a(m^4+\textstyle\sum_x\omega_x)+\sum_x\omega_x n_x(n_x-1)/2.
$$
By Lemma 1 of #16344 for any hopping restriction and times of length at most $b$, propagation multiplies the norm of $D_\omega^m$ on a vector by at most $C^m$. For $\omega_1(x)=e^{-d(x,z)/T}$ with arbitrary center $z$, the weight sum is $O(T^2)$. Minkowski initially and this lemma twice give
$$
 \|D_1^m \Psi\|_2,\ \|D_1^m\chi\|_2\le(C m^2 T^2)^m,\qquad
 \Psi=e^{-iuG}e^{-iwK}\xi,\quad \chi=e^{-isG}e^{-iwK}\xi .
$$
Here $D_1=D_{\omega_1}$ and $m^4\le m^2 T^2$. Thus $\|W^m\Psi\|_2\le(C m^2T^2)^m$ by taking $z$ at an endpoint of $e$.

For the norm assertion we need this same bound on
$$
 \Phi=\tau_{s-u}^G(O)\Psi=e^{i(s-u)G}O\chi .
$$
The insertion $O$ is supported on $S$ and the reference, has norm at most one, and commutes with $N_S$ by induction since each cut evolution preserves number inside its enlarged support. Choose an endpoint $z$ of $e$ and
$$
 \omega_2(x)=\exp\big(-(d(x,z)-2R)_+/(R/(2v))\big).
$$
This weight is at most $e\omega_1$ and at most $e^{-v}$ on $S$. Its propagation scale $R/(2v)$ exceeds $h$. Split $D_2=D_{\rm out}+D_{\rm in}$, putting only the weighted on-site potentials on $S$ inside. On all sectors
$$
 0\le D_{\rm in}\le e^{-v} N_S^2.
$$
Since the comparison is diagonal and $D_{\rm out},N_S$ commute with $O$,
$$
 \|D_2^m O\chi\|_2
 \le\|(D_{\rm out}+e^{-v} N_S^2)^m\chi\|_2
 \le (C m^2T^2)^m.
$$
For the last step, apply the preceding $D_1$ bound with each site of $S$ as center to get $\|n_x^2\|_{2m,\chi}\le C m^2T^2$ in the diagonal measure of $\chi$. Minkowski yields $\|N_S^2\|_{2m,\chi}\le |S|^2 C m^2T^2$ and $|S|$ is polynomial. This replaces the fixed-sector cutoff in (18) of #16344 by a bound independent of total particle number.

Because $R+2\le2R$, the second weight equals one on the entire test neighborhood. Propagating by Lemma 1 proves $\|W^m\Phi\|_2\le(Cm^2T^2)^m$.

For either vector $B=\Psi,\Phi$ split the input to $J$ at $W=E$. Since $(1+N_{\rm loc})^2\le CT^2(1+W)$ and $W$ commutes with $N_{\rm loc}$,
$$
 \|JB\|_2\le e^{-\gamma v}+CT^2 E\left(\frac{C m^2 T^2}{E}\right)^m .
$$
The fraction is at most $C'\kappa^2$ by the choice of $m$. Choose $\kappa$ small enough to make it below $e^{-2}$. All polynomial factors can be absorbed by then choosing $D$ large, since $u_*\ge D^2\log T$. The two orders in the inner commutator use exactly these two vector bounds. This proves assertion 2.

## Arbitrary output tests

For assertion 1 evaluate the double integral in the state via the vector $\sqrt\rho$. Move the outer propagations to the state on both sides. In either order $J$ can act directly on $\Psi$ or appear as $J^*=-J$ on that same vector. Thus only the first input estimate is needed, even for a joint contraction $A$ with unrestricted number change. For precision, with the initial number restriction, compress any such $A$ at both ends to $N_X$ at most the total cutoff. This does not change any required matrix element between the restricted states after either physical evolution. The compression is local and changes number by at most the cutoff. All Duhamel identities then hold between finite sectors, because all propagations and bond insertions preserve number and each term contains $A$ only once. Norm estimates are independent of the cutoff. Duality against all joint contractions gives the trace norm conclusion. Remove the initial restriction by convergence in Hilbert–Schmidt norm of the restricted vectors. No superselection assumption enters this argument.

The check tests the exponents and inequalities of the slice construction. It neither verifies the predecessor's lemmas nor simulates the many-body evolution.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with the Python 3 standard library. See the [program](check.py), [actual output](check_output.txt) and [redacted research summary](log.md). The check covers specified steps only.
