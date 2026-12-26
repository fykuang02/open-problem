# PC-3637 · Sector-resolved golden-chain sums and the second critical coupling

Use $d=\varphi$, $z_+=d^{3/2}$, $z_-=d^{-1/2}$. Let $H(z)$ be the **bare** projected sum in the question. I compare $H(z_+)/d^2$ and $-H(z_-)$, which both have the required orientation and differ from $z^2(z^2-1)H(z)$ by positive factors. Here are two lattice results.

* On a ring of $2n$ spins, $n\ge3$, the first spectrum is an exact sum of four blocks. Each is the sum of two spectra from the **same** annular sector of an $n$-particle Fibonacci chain. Two of the blocks involve a one-charge twist. A recipe in §3 uses only ordinary golden-chain projectors and braids.
* At the other point a sign gauge gives the composite Temperley–Lieb Hamiltonian at the integrable two- and three-body point of [Kakashvili and Ardonne, Eqs. (23)–(30)](https://arxiv.org/pdf/1110.0719), on the parafermionic side. This also identifies the lattice algebra.

I give finite-size tests of the continuum interpretation. The exact statements concern finite spectra and thermodynamic free energies. A rigorous proof of convergence of the full scaling spectra to conformal field theories is outside this calculation.

## 1. Two-sided Fibonacci paths at the first point

Use the unitary Fibonacci category, with vacuum $1$ and simple $\tau$ satisfying $\tau^2=1+\tau$. Label the physical $P$ by $\tau$ and $N$ by $1$. A constrained spin word becomes a fusion path. Alternate multiplying the current label by $\tau$ on the **left** and on the **right**. The allowed steps are unchanged because the fusion rules are commutative. Keep the two sides distinct when associating products. Use the gauge where the only nontrivial associator matrix is
$$
 F^{\tau\tau\tau}_{\tau}=
 \begin{pmatrix}d^{-1}&d^{-1/2}\\d^{-1/2}&-d^{-1}\end{pmatrix}
$$
in order $1,\tau$.

On three steps left-right-left project the two left factors to vacuum, keeping the right step. Denote this orthogonal projection by $p^{\ell}_i$. Define $p^r_i$ on right-left-right by reflection. At fixed outer labels $(a,f)$ the projected subspace is one-dimensional if $f$ is in $a\tau$, zero otherwise. For the left projection the coefficient of intermediate labels $b,c$ in the unit vector before changing gauge is
$$
 [F^{\tau\tau f}_f]_{1,c}\ [F^{\tau a\tau}_c]_{b,f}.
$$
Indeed one can first perform the right step $a\to f$ and then two left steps $f\to c\to f$. Return the first left step to the beginning by the second associator. A forbidden channel has coefficient zero. Conjugate by the diagonal involution $U=(-1)^{\#N}$. Up to blockwise overall signs the vectors for $d^2 U p_i^\ell U$ as outer products $vv^\dagger$ are

| $a,f$ | inner words, in order | $v$ |
|---|---|---|
| $P,P$ | $PP,NP,PN$ | $(d^{-1/2},1,1)$ |
| $N,P$ | $PP,PN$ | $(\sqrt d,-1)$ |
| $P,N$ | $PP,NP$ | $(\sqrt d,-1)$ |
| $N,N$ | $PP$ | zero |

The right projection gives the same table. The nonzero squared norms are $d^2$. Thus a conventional Temperley–Lieb generator with loop weight $d$ is the table matrix divided by $d$.

The sum of table matrices is $H(z_+)$. Indeed a nearest-neighbor hop has coefficient one, and a flip with $k$ occupied sites among its two second neighbors has amplitude $(2-k)d^{-1/2}-k\sqrt d=b+(2-k)z_+$. Here $b=-(1+z_+^2)/z_+$. Write $C_j$ for the count of length-$j$ all-$P$ windows and $m$ for the number of $N$'s. The diagonal sum is
$$
 d^{-1}C_4+2d(C_3-C_4)+2m,
$$
equal to the stated bare diagonal since $a=-d^2,\ z_+^2-1=2d,\ c=2$. This check fixes the overall factor independently of the normalization of the generators in [the double golden chain paper, §8.2](https://arxiv.org/pdf/2405.15848).

## 2. The annulus and the periodic seam

Write $W=\tau^{\otimes n}$. Use the tube category of Fibonacci with morphisms
$$
 \mathcal T(X,Y)=\bigoplus_{s=1,\tau}\operatorname{Hom}(s\otimes X,Y\otimes s).
$$
It consists of annular diagrams cut along a radial line carrying $s$. Cutting a composite replaces a possibly reducible line by the sum of simple channels with dual trivalent bases. This is the composition rule of the tube category.

Following the alternating path from an initial cut label $s$ to the same final label and composing trivalent vertices gives a basis of $\bigoplus_s\operatorname{Hom}(s,W\otimes s\otimes W)$. Successive decomposition of tensor products at each step is an inverse basis construction. Bend the right $W$ down, reversing its order. Since $\tau$ is self-dual this gives the vector space $\mathcal T(W,W)$. In this annulus the left steps are the $n$ marked points of one boundary, the right steps the $n$ of the other.

Let $h$ in $\mathcal T(W,W)$ be the sum of vacuum cup-cap operators divided by $d$ between consecutive points on a boundary, **including the pair across the cut**. In particular the seam summand is the translate of a bulk summand by the annular rotation of one point. The left and right sums of §1 act by post- and precomposition with $h$. To see why this includes the last bond, choose a cut outside the pair being fused. At that cut the action is an ordinary two-factor projection, since the intervening opposite-side step moves by an associator as in §1. Moving the cut back inserts the resolution of identity on the line crossing it. Explicitly, if the moving line becomes $s\otimes\tau$, insert $\sum_{t,\mu}v_{t,\mu}v_{t,\mu}^\dagger=1_{s\otimes\tau}$ and close the two ends of each vertex across the cut. This is exactly the simple-channel sum in annular composition. Equivalently one can glue the cup-cap before cutting and then cut the whole diagram. More formally, for a composite of endofunctors $G F$ trace classes are maps $x\to G F x$ modulo sliding a morphism around the trace. For a simple-channel path whose first step is an isometry $v:y\to F x$ and whose remainder is $w:x\to G y$, the representative $G(v)w$ is sent by cyclicity to $F(w)v:y\to F G y$. This follows by applying $F$ to $G(v)w$ and sliding $v$ around the trace. Thus recutting cyclically reindexes the path basis without a dimension weight. Here $F$ is tensoring on the left or right. After bending, cycling such a step rotates the corresponding annulus boundary, using rigidity to cancel the bend with its inverse. Reversal on the second boundary preserves the sum. This construction uses only associativity and pivotal bending. It does not insert a physical braid between the left and right factors.

For a modular category, the complete simple tube representations are indexed by $(a,b)$ with underlying spaces
$$
 V_{ab}(X)=\operatorname{Hom}(X,a\otimes b),\qquad a,b\in\{1,\tau\}.
$$
The half-braiding is positive on $a$ and negative on $b$. See [Hardiman and King, Theorem 5.2 and Corollary 5.3](https://arxiv.org/pdf/1806.01800). With their contravariant convention the endomorphism algebra may be read in the opposite order, which just interchanges the two actions below. Semisimplicity, or their explicit matrix units, gives
$$
 \mathcal T(W,W)\simeq \bigoplus_{a,b}\operatorname{End} V_{ab}(W).
$$
Consequently $U H(z_+) U/d^2$ in each block acts as $X\mapsto h_{ab}X+X h_{ab}$, where $h_{ab}$ is the action of $h$ in that representation. In particular, for multisets $E_{ab}=\operatorname{spec}h_{ab}$,
$$
 \operatorname{spec}(H(z_+)/d^2)=
 \bigsqcup_{a,b} (E_{ab}\boxplus E_{ab}), \qquad
 A\boxplus B=\{x+y:x\in A,\ y\in B\}. \tag{1}
$$
Pairs are ordered, with all multiplicities. For Fibonacci numbers $F_0=0,F_1=1$, the dimensions are $F_{n-1},F_n,F_n,F_{n+1}$ in order $11,1\tau,\tau1,\tau\tau$. Their squared sum is the Lucas number of index $2n$, exactly the physical dimension.

## 3. Explicit recipe and a bulk consequence

An ordinary periodic golden chain on $n$ sites is the annulus with one unmarked boundary, $\mathcal T(1,W)$, by the same composition of path vertices. Its Hamiltonian $G_n$ is the sum of normalized vacuum projections. Because $V_{ab}(1)$ is one-dimensional for $a=b$ and vanishes otherwise,
$$
 \operatorname{spec}G_n=E_{11}\sqcup E_{\tau\tau}.
$$

To compute $E_{11}$ and $E_{\tau1}$, use ordinary open fusion paths from $1$ through $n$ factors of $\tau$ to total charge $1$ and $\tau$, respectively. Write $p_i$ for the pair projection at $i=1,\ldots,n-1$ and
$$
 g_i=e^{-4\pi i/5}p_i+e^{3\pi i/5}(1-p_i),\qquad B=g_1\cdots g_{n-1}.
$$
On each of these spaces diagonalize
$$
 \sum_{i=1}^{n-1}p_i+B p_{n-1} B^\dagger. \tag{2}
$$
For clarity, in a tube module of the form $(a,1)$ the half-braiding of the output $a$ with a moving $\tau$ is the ordinary braiding. Naturality moves this crossing through the fusion morphism to crossings with all the incoming strands. Closing the moving strand leaves the braid moving one end through the other $n-1$ strands and a scalar ribbon curl. The scalar cancels in conjugation. Thus rotation translates the last bulk projection to the seam as in (2). Choosing the opposite convention uses the inverse rotation acting on the first projection. In $(1,a)$ crossings are reversed, giving the complex conjugate Hamiltonian and the same real energies. The vacuum output is covered by either convention. Recover $E_{\tau\tau}$ by multiset subtraction from the ordinary chain. This avoids choosing any basis of splitting channels for the two-charge seam.

Let $Z_{ab}=\sum_{x\in E_{ab}}\exp(-s x)$ for real $s$, $Z_G=Z_{11}+Z_{\tau\tau}$ and $Z_D$ for $H(z_+)/d^2$. Then
$$
 \tfrac12 Z_G^2\le Z_D=Z_{11}^2+Z_{\tau\tau}^2+2Z_{\tau1}^2
 \le (1+2e^{2|s|}) Z_G^2 . \tag{3}
$$
Indeed the open part on $V_{\tau\tau}$ contains the open part on $V_{\tau1}$ since $\tau^2=1+\tau$. Adding the single positive seam projection shifts each ordered eigenvalue by an amount in $[0,1]$, by min-max. Hence $Z_{\tau1}\le e^{|s|} Z_{\tau\tau}$ for either sign. This proves equality of the pressure per physical site with that of the ordinary chain in the indicated normalization at every fixed $s$ in the thermodynamic limit. It also explains how a doubled thermal central charge can have the same pressure density. A velocity measured in original sites for a chain of $n$ cells on $2n$ sites carries a factor of two.

## 4. The other critical coupling

At $z_-$ use the **ordinary** nearest-neighbor Fibonacci projectors $p_i$ on the full $L$-site path. They annihilate unequal outer labels. They are one on $NPN$, and on $PPP,PNP$ form the projector onto $(d^{-1/2},d^{-1})$. I obtain
$$
 -U H(z_-) U=-\sqrt5 L+
 d^3\sum_i(p_i-p_i p_{i+1}-p_{i+1}p_i). \tag{4}
$$
Here $U$ flips the sign of the one-spin term. To verify (4), the anticommutator gives hopping $d^{-3}$ before rescaling. For the opposite of the nonconstant part on the right, the total single-spin amplitude is $d^{3/2}[-1+(2-k)/d+k]$ when $k$ second neighbors are down, as in $H(-z_-)$. For the diagonal use
$$
 \sum_i(p_i)_{ww}=C_3/d+m/d^2+q,\quad
 \sum_i(p_i p_{i+1})_{ww}=(C_4+2q)/d^2,\qquad
 C_3=L-3m+q,
$$
where $q$ counts $NPN$. Substitution gives the density in the question. These exhaust all transitions.

Thus $e_i=d p_i$ obey ordinary Temperley–Lieb relations and the nonconstant part of (4) is
$$
 d\sum_i\big[d e_i-(e_i e_{i+1}+e_{i+1} e_i)\big].
$$
At crossing angle $\gamma=\pi/5$ this is the **negative** of the composite height Hamiltonian in [Eqs. (23)–(24)](https://arxiv.org/pdf/1110.0719) times $d\sin(2\gamma)/2$, with the symmetric products read from (23). In their conventions it selects $u<0$ and $\tan\theta=(d^2-1)/d^2$, $\theta$ in the first quadrant. Their composite RSOS analysis identifies the $\mathbb Z_3$ parafermion critical theory at $k=3$, hence the three-state Potts value $c=4/5$. This is a transfer of the continuum identification in that work using (4). Local height characters do not by themselves prove every periodic-sector multiplicity.

## 5. Checks of the scaling interpretation

Run `python -B -I -X utf8 check.py` with NumPy and a single BLAS thread. See [output](check_output.txt) and [notes](log.md). The direct physical matrix is built from the supplied density. For even $6\le L\le14$ its complete spectrum at $z_+$ agrees with (1)–(2) to below $4\,10^{-14}$. The full matrix identity (4) is also checked.

For the first coupling use the [ordinary golden-chain conformal data](https://arxiv.org/pdf/cond-mat/0612341). If the Fibonacci charge split survives as the usual chiral one, the Potts weights in the two groups are $(0,2/3,2/3)$ and $(2/5,1/15,1/15)$. In tricritical Ising the corresponding lists are $(0,3/2,7/16)$ and $(3/5,1/10,3/80)$. Pairing left and right entries at the same index in different groups predicts lowest one-charge dimensions $2/5$ and $19/40$. Relative to the first ordinary gaps, of dimensions $2/15$ and $3/40$, the ratios are $3$ and $19/3$. This sector assignment is a **testable conformal hypothesis**. The one-charge gaps of (2) relative to the ordinary gaps rise from 2.813 to 2.953 for $n=6,9,12$ at the bottom and from 5.746 to 6.120 for $n=6,10,12$ at the top. These congruences keep the respective commensurate sector. For all these sizes the first gap of (1) is twice the ordinary one. That is the extra restriction imposed by the same-sector square. The lattice decomposition supports two copies with single-copy central charges $4/5$ and $7/10$, with a selection rule on their sectors. An unrestricted tensor square gives the wrong finite-size multiplicities and levels.

At the second coupling take the even-size first doublet and its candidate first descendants to set $2\pi v/L=E_4-E_1$, starting with $E_0$. Read scaled gaps at $E_1,E_3$ and estimate $c$ from the two-size slope of $E_0/L$ against $L^{-2}$. At $L=14$ the values are $0.13350,0.80634,0.79859$, close to $2/15,4/5,4/5$. The two first states have momenta $0,\pi$. Odd sizes behave differently. The ratio of the first gap to the next distinct gap is 0.4010 at $L=13$, consistent with a charge-conjugation twisted Potts spectrum, where the corresponding dimensions above the twisted ground state would be $1/5,1/2$ (compare [twisted weights](https://arxiv.org/pdf/1709.05560)). This last assignment is tentative. The small sizes and descendant normalization are insufficient for an independent continuum proof.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
