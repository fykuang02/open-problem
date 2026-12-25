# Using trial states at two other densities to strengthen the H3 bound

Use the same definitions and hypotheses as [the H13 bridge](../BRIDGE.md). The present argument gives the additional strict bound
$$
A<\frac{230781}{10^6}
$$
for the original H3 problem. It uses one new contraction of an integer trial derived from Jiewen Wang's public tensor data and a separate analytical half-filled trial. The argument applies the field-dependent energy comparison directly to the state in the H3 proof. It needs no assumption that this state is a homogeneous phase without density fluctuations.

## 1. Trial states at other densities

Throughout this note the [official H3 Lean file][h3] is at commit a1992a2d6795ab26172d34e8d69c8484cf523824. By its analysis step, a violation of the proposed pair-density ceiling gives a real word functional $\omega$ with the properties in HB.St, a field $\mu$ and
$$
e=-8\omega(\mathrm{hopWord})+8\omega(\mathrm{docWord})
\le-721344/10^6 .
$$
This is the energy per lattice site, by the spatial and spin symmetries. The same symmetries and the density hypothesis give $7/8$ particles per site. The four constants $-8,8,7/8,-721344/10^6$ refer to the interacting model at $U=8$ with hopping one.

Here is a justification that arbitrary real trial states of **other** densities can be used with this very $\mu$. The relations in [lines 43–70][gs] include the CAR inside arbitrary words, positivity of all real polynomial squares, linearity by extension from words, and
$$
\omega(X^\dagger[H-\mu N,X])\ge0
\quad\text{for every real local polynomial } X.
$$
The signs follow by computing the commutator on each generator and applying the product rule in dgen and comm. This holds for real linear combinations of monomials with arbitrary charges. The finite-mode CAR quotient is exactly the full real matrix algebra on the occupation basis. Indeed, normal ordering spans it by at most $4^m$ monomials for $m$ modes, and the product of annihilators and creators with the vacuum projection $\prod(1-n_i)$ between them realizes all the $4^m$ matrix units. The adjoint is transpose. Thus on each finite set $\omega$ takes the identity to one, is positive on real positive semidefinite matrices by taking real square roots, and bounds each real symmetric matrix by its operator norm in absolute value.

For a square $\Lambda$ let $H'_\Lambda$ be its open Hamiltonian including both spin species and the term $-\mu N_\Lambda$. Let $v$ be a real unit trial vector in the square and $|j\rangle$ range over the complete real occupation basis there. Take $X_j=|v\rangle\langle j|$. Then $\sum_j X_j^\dagger X_j=1$. Summing the inequalities, the terms inside the square give $\langle v,H'_\Lambda v\rangle-\omega(H'_\Lambda)$. Terms outside the square commute with every $X_j$ because the Hamiltonian terms are even. If $D$ is the sum of hopping bonds crossing the boundary, the remaining term is
$$
\omega\Big(\sum_j X_j^\dagger D X_j-D\Big)\le 2\|D\|.
$$
For this use of the local ground-state condition one can choose the occupation order on the union of the square and its neighbors with the square first. The matrix units are then square matrix units tensored with the identity. All terms of $H-\mu N$ with disjoint support are even and commute with them, including when $X_j$ is not homogeneous in particle number. The sum over internal terms uses the finite identity
$$
\sum_jX_j^\dagger[H'_\Lambda,X_j]=
\langle v,H'_\Lambda v\rangle\,1-H'_\Lambda.
$$
The quantity $D$ is self-adjoint and the boundary estimate follows by conjugating $-\|D\|I\le D\le\|D\|I$ with the $X_j$ and summing. More explicitly, a square of side $L$ has $4L$ crossing bonds of norm at most two each, and $2L(L-1)$ internal bonds. Put $h=\omega(\mathrm{hopWord})$. Translation, the twisted lattice symmetries, adjoint and spin symmetry give
$$
\omega(H'_\Lambda)/L^2=e-7\mu/8+8h/L,\qquad
2\|D\|/L^2\le16/L .
$$
Consequently no sign choice for the boundary expectation is needed. Dividing by area, using translation invariance and passing to any subsequence on which the trial energy per site is at most $e'$ in the limit and trial density tends to $n'$, yields
$$
e\le e'+\mu(7/8-n').
\tag{1}
$$
This comparison uses neither a uniqueness assumption nor a separate choice of thermodynamic subgradient.

## 2. A half-filled trial

On even periodic squares let $K$ denote the positive-sign nearest-neighbour adjacency matrix and let $S$ be diagonal with checkerboard entries $(-1)^{x_1+x_2}$. Set $M=7/2$ and take the product of the two real Slater determinants filling all negative modes of
$$
h_\uparrow=-K-MS,\qquad h_\downarrow=-K+MS .
$$
Each one-body matrix has square $K^2+M^2$ since $SKS=-K$. Since $h_\downarrow=-S h_\uparrow S$ the two occupied projections have diagonal entries summing to one at each site and the total density is one. Together the filled modes contribute $-\operatorname{Tr}\sqrt{K^2+M^2}$ to the energy of the two one-body Hamiltonians. To recover Hubbard energy add $M z_i+2(1-z_i^2)$ at each site, where $z_i=\langle n_{i\uparrow}-n_{i\downarrow}\rangle S_{ii}$. This uses factorization of the two spin densities. The added term is at most $2+M^2/8$ by completing the square.

Changing periodic to open boundaries costs a perimeter error. In the thermodynamic limit, with $h=2\cos k_1+2\cos k_2$ and normalized torus integration denoted by brackets, an upper bound on energy per site is therefore
$$
2+M^2/8-\langle\sqrt{h^2+M^2}\rangle < -465/1000 .
$$
To check the last strict inequality use $z=z_0-h^2/36$, $z_0=1-M^2/36$, so $0\le z\le z_0<1$. Expand $\sqrt{h^2+M^2}=6(1-\sum_{j\ge1}b_j z^j)$ with $b_1=1/2$ and $b_{j+1}/b_j=(2j-1)/(2j+2)$. After term twenty the sum of omitted positive terms is at most $b_{21}z_0^{21}/(1-z_0)$. The exact moments $\langle h^{2k}\rangle=\binom{2k}{k}^2$ follow by substituting $(k_1,k_2)=(u+v,u-v)$, a surjective torus homomorphism preserving normalized Haar measure, so $h=4\cos u\cos v$. The comparison is in [verify_fields.py](verify_fields.py).

## 3. A trial at density 3/4

The trial uses the [open $16\times4$ strip][strip] from Jiewen Wang's [H13 library][h13]. [prepare34.py](prepare34.py) checks the SHA-256 of that public input and derives the integer state in the convention of Wang's [integer conversion][conv] and [open-strip contraction][orig]. We use no seam gates. The new result for the integer state is
$$
\frac{\langle\psi,H_{\rm strip}\psi\rangle}{64\langle\psi,\psi\rangle}
<-\frac{858591473}{10^9}.
\tag{2}
$$
The strip has 24 electrons of each spin. Tile a square of side divisible by 16 with copies of this normalized real vector. Group the occupation modes tile by tile. Even internal Hamiltonians act on their own tile, and a change back to the lattice ordering is a real signed permutation of basis states. The state has fixed particle number on each tile. Hopping between tiles has zero expectation because it changes the two tile counts. Thus (2) applies in (1) at $n'=3/4$ exactly. No checker of an approximate energy was used to infer (2).

### Definition of the integer state

Order the sites by $i=4x+y$ and order up then down on each site. Use local states $s=0,1,2,3$ meaning vacuum, up, down, both in creation order. The amplitude of a configuration is the one-by-one product of the 64 matrices $A_i[s_i]$. Bond labels $(n,j)$ in the file give $j+1$ copies indexed by $m=-j,-j+2,\ldots,j$ with spin counts $((n+m)/2,(n-m)/2)$. Each copy has a degeneracy dimension specified by the row or column size. For equal spin counts group the copies into a single block by sorting the labels. Endpoints are one-dimensional with labels $(0,0)$ and $(48,0)$. Every matrix transfers precisely the two counts carried by its local state.

A reduced block with record $(i,n,j,b,h,n',j',r,c)$ contains $r c$ sequential coefficients in row-major order and $c$ consecutive column exponents. Use the body array after replacing its sentinels $-128$ by the successive entries of big. For coefficient $v$ and exponent $p$ form the nearest integer to $2^{13+p}v/\sqrt{d}$ where $d=j+1$ if $b=1$ and one otherwise. Break ties towards even. The conversion checks the chosen magnitude by squaring the two half-integer endpoint comparisons exactly. The column exponents, coefficient ranges and degree bounds of these operations are checked so all squared expressions fit signed 64-bit integers. The two resulting arrays are individually pinned by SHA-256. Only the resulting integer tensors matter for the trial argument.

Place this reduced block in $A_i[s]$ when the source and destination spin counts differ by the occupation of $s$, the labels are $(n,j)$ and $(n',j')$, and $b$ is the site occupation. The multiplicative factor is one except when $b=1$ and $j'\ne j+1$. There the factor is $-(j-m)/2$ for up or $(j+m)/2$ for down, using source $m$. All missing blocks are zero. These rules specify the state irrespective of the physical origin of the input data.

### Verification of (2)

[verify34.py](verify34.py) contracts the trial using exact modular arithmetic following the unrotated convention in [Wang's checker][orig]. Denote the norm squared by $\nu$ and the unnormalized energy by $h_0$. The two integers in [trial34.json](trial34.json) are recomputed by the verifier.

For a local matrix entry $|s\rangle\langle t|$, an incoming partial contraction $X$ is updated to $A_i[s]^T X A_i[t]$. The code tracks each environment by its ket spin counts. The bra counts are the same for identity and energy, or larger by one specified spin for a creation operator waiting for its partner. Identity propagation sums the four diagonal updates. Propagate the previous partial Hamiltonian with identity, add the double-occupancy projector update times eight from the identity environment, and add hopping terms ending here. For $j<i$, $c_{j\sigma}^\dagger c_{i\sigma}$ uses local $c_\sigma^\dagger(-1)^n$ at $j$, the parity diagonal $(1,-1,-1,1)$ strictly in between and $c_\sigma$ at $i$. On one site $c_\uparrow$ has entries $(0,1),(2,3)$ both positive, and $c_\downarrow$ has entries $(0,2),(1,3)$ with signs plus and minus. These give exactly the opening and closing rules in runprime. The two possible bond lengths are one within a column or four along a row. Hopping enters with negative sign, and its transpose supplies the other orientation.

For a norm bound use $G_i=\sum_s A_i[s]^T A_i[s]$ on the full right index, block diagonal in spin counts. Let $g_i$ be the largest absolute row sum among all its blocks. The identity update sends $0\le X\le C I$ to a positive matrix bounded by $C G_i\le C g_i I$. Hence $\nu\le B=\prod_i g_i$. The hopping norm is at most two per bond, so $|h_0|\le (8\cdot64+2\cdot108)B$. The product of distinct trial-division-tested primes used for contraction strictly exceeds twice this last bound. This makes the reconstruction unique, including its sign. The individual residues are recomputed from scratch. Positive $\nu$, equality with both stored integers, and the strict comparison $10^9 h_0<-858591473\cdot64\nu$ are checked.

The published verifier uses signed 64-bit integer matrix products and integer remainders. For the coefficient search $|v|<2^{16}$ and the shift is at most ten, so the squared left endpoint test is below $2^{54}$. Integer bisection searches the 15 allowed magnitude bits, then verifies the two half-integer inequalities including ties. All expanded tensor entries have magnitude below $2^{20}$. Each count block has dimension at most 256. The bound $2^{48}$ on the absolute sum of products for a single local state gives at most $2^{58}$ for an absolute row sum of $G_i$ after all four states. With centered residues of magnitude at most $2^{21}$, every partial dot product has absolute value bounded by $256(2^{21})^2=2^{50}$. Reduction adds at most $2^{21}$ before taking an integer remainder. Each environment addition has fewer than 64 terms of magnitude at most $8\cdot 2^{21}$ before reduction (four identity terms, one interaction and at most two incoming bonds with two spins, two local entries and a transpose). All these operations fit signed 64-bit integers. Reconstruction and the final comparisons use unbounded Python integers.

An additional [independent check](audit_reverse.py) uses integer square roots for all 2,854,359 reduced entries, sweeps the contractions from the other end at an extra prime, and computes the half-filled moments from closed walks. It returns norm and energy residues $(35109271,17273062)$ modulo $67108859$. Only the main reconstruction uses enough primes for a uniqueness proof.

## 4. Interpolating the official scalar inequalities

Combining (1), (2), the half-filled trial and the H13 bridge gives
$$
e\le-u(\mu),\qquad
u(\mu)=\max\{858591473/10^9-\mu/8,\quad721344/10^6,\quad465/1000+\mu/8\}.
\tag{3}
$$
Keep the official three field cells. For any cell use its two rows of [endpoints.json](../endpoints.json), verified against the pinned Lean source by [verify.py](../verify.py). Call the fields at the ends $l/16,h/16$, the width in these integer units $L=h-l$, and the residual $R$. For centered coefficients $(a_i,b_i,c_i,d_i,-d_i)$ of digit $i=0,1$ define
$$
K_i(t,u)=a_i+7b_i/16+c_i t+d_i u/8 .
$$
The exact inequality used here is [hfin within iv_boundF][hfin]. It is obtained from the same positive Gram forms, stationary identities and residual checks as the original certificate. Its displayed proof does not use the scalar estimates g1 and g2 derived from finW. In hfin the actual two endpoint quantities are $K_i(\omega(\mathrm{pairWord}),-e)$, since $\kappa$ is false and $\omega(\mathrm{hopWord})-\omega(\mathrm{docWord})=-e/8$. Each appears multiplied by $L$. After canceling this positive factor the inequality is
$$
(16\mu-l)K_0(\omega(\mathrm{pairWord}),-e)
 +(h-16\mu)K_1(\omega(\mathrm{pairWord}),-e)\le R.
\tag{4}
$$
The weight of digit **zero** is $16\mu-l$. In particular this digit is active at the high endpoint.

Set $T=1631867/20000000$. All $c_i>0$, $d_i\ge0$. Thus (3) and (4) exclude $\omega(\mathrm{pairWord})\ge T$ whenever $D(\mu)>0$, where
$$
D(\mu)=(16\mu-l)K_0(T,u(\mu))+(h-16\mu)K_1(T,u(\mu))-R .
$$
The switching points in (3) are $137247473/125000000$ and $32043/15625$, both inside the middle cell. On each of the resulting five intervals $[p,q]$, $D$ is a polynomial of degree at most two. [verify_fields.py](verify_fields.py) checks that all three Bernstein coefficients
$$
D(p),\qquad 2D((p+q)/2)-(D(p)+D(q))/2,\qquad D(q)
$$
are strictly positive. The Bernstein basis is nonnegative and sums to one, so the sign follows throughout the entire field range. The analysis step with $B=2T^2$ now precludes a violation, and $8T^2<(230781/10^6)^2$ proves the claim.

### Localization of the remaining test for 0.23

For the stronger target repeat the comparison at $T'=8131727/10^8$, with $8(T')^2<(23/100)^2$. Use just the $3/4$ trial line in (3) for $\mu\le541/500$, and the half-filled line for $\mu\ge1031/500$. The same three Bernstein comparisons pass on each of
$$
[-4,1],\quad [1,541/500],\quad [1031/500,9/4],\quad [9/4,19/2].
$$
This additional test leaves only $1.082<\mu<2.062$ for proving the stronger threshold. A field in this interval has not been shown to occur in a violating functional.

## 5. Reproduction

Run [the parent endpoint verification](../verify.py) as in the parent README. In the present directory, with Python and NumPy, run

~~~text
python -I -B prepare34.py --fetch
python -I -B verify34.py 4
python -I -B -S verify_fields.py
~~~

The first command retrieves one pinned data file if missing. It imports no external code from the data repository. A local copy can instead be supplied as the first positional argument without the flag. The second command can use fewer workers. The third uses only the standard library and is conditional on the two stored integers and six endpoint rows. The complete argument also uses the written analysis above and the public Lean theorems. These scripts do not recompile Lean.

[h3]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean
[gs]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L43-L70
[hfin]: https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L8506-L8540
[strip]: https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/density/strip16x4_n3-4.npz
[h13]: https://github.com/wjw12/hubbard-2d-certificates/tree/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds
[conv]: https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/energy/make_exact.py
[orig]: https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/energy/check_upper_exact.py
