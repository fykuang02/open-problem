# Independent integer reconstruction of the three H3 certificates

This is a second finite check of the data in [H3, Solution.lean at a1992a2](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean). We use the operator words, Gram vectors, coefficients for stationarity and five terminal coefficients from that file. We recompute the Hamiltonian commutators, canonical anticommutation relations (CAR), symmetries and residuals. The packed table of product classes and the 6912 auxiliary hole identities in the original verification are unnecessary here.

The preliminary [trial and spin arguments](../BRIDGE.md) supply the cap $e=-11271/15625$ and the implication of a bound on the pair word. The finite calculation here gives
$$
t=81577394/10^9,\qquad 2\sqrt2\,t < 230736/10^6 .
$$
This bound uses no extra lower bound on the positive Gram forms. The rows can also be used with a separate proof of a positive lower bound.

## 1. The two positive forms

Use the real word functional $\omega$ in [the H3 definition of St, lines 28–71](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L28-L71). Write $q(B)$ for the number of creators minus annihilators in a monomial and $\delta_\mu B=[H,B]-\mu q(B)B$, extended by linearity. Put
$$
K(A,B)=\omega(A^\dagger B),\qquad
K_\mu(A,B)=\omega(A^\dagger\delta_\mu B).
$$
Both are positive semidefinite on real polynomials. Both are symmetric. For the second, testing $1+sB$ for all real $s$ forces $\omega(\delta_\mu B)=0$ by the vanishing constant term. Apply this stationarity to $A^\dagger B$ and use $\delta_\mu(A^\dagger)=-(\delta_\mu A)^\dagger$ and $\omega(W^\dagger)=\omega(W)$. Positivity on the finite CAR algebra permits norm and Cauchy–Schwarz bounds. Indeed one can first complexify the functional, since the mixed imaginary terms in $\omega((X+iY)^\dagger(X+iY))$ vanish by symmetry. On any finite set of modes, the CAR give the usual matrix algebra. To see this, reordering and the four one-mode matrix units give dimension at most $4^n$ for $n$ modes, while the occupation representation contains all matrix units by multiplying the vacuum projection on its two sides by strings of creation and annihilation operators.

Use the eight spatial maps $h=r^k s^f$, encoded by $k+4f$, where $r(x,y)=(-y,x)$ and $s(x,y)=(-x,y)$. Write $R_h$ for this action multiplied on each down-spin generator by $(-1)^k$. This is an action by algebra automorphisms. Both forms are invariant under applying $R_h$ to both arguments because $\omega$ is invariant and $\delta_\mu$ commutes with these transformations.

For vectors $x_a$ of a common dimension and the real orthogonal representation $T_h$ described below, put $G_{abh}=x_a^{\mathsf T}T_h x_b$. For a list $B_a$ define
$$
\mathcal P(G,K)=\sum_{a,b,h} G_{abh} K(B_a,R_h B_b)\ge0 .
$$
Indeed it is $1/8$ times the sum over components $i$ of $K(F_i,F_i)$, where $F_i=\sum_{a,g}(T_gx_a)_i R_g B_a$. Group the double sum by $g^{-1}g'=h$. Exactly the same statement holds for $K_\mu$. In this convention the sum over relative group elements in $\mathcal P$ has **no further factor of eight**.

The columns consist of four blocks with scalar characters $1,(-1)^f,(-1)^k,(-1)^{f+k}$, then two equal blocks of a repeated two-dimensional representation. On each of those pairs, exchange the two coordinates if $k$ is odd, then multiply them by signs determined by bits $h$ of the integers 156 and 198 respectively, with bit one giving minus. The verifier checks the multiplication table of these signed permutation matrices.

For the ground-state form, add the integer corrections $D_{abh}$ from the triangular table La to the Gram product. The checker verifies
$$
C_{abh}+C_{ba,h^{-1}}=2G_{abh},\qquad C=G+D .
$$
Since $K_\mu(B_a,R_h B_b)=K_\mu(B_b,R_{h^{-1}} B_a)$, summing with $C$ has the same value as summing with $G$ at the actual field. In particular this preserves nonnegativity. This equality uses stationarity at the actual $\mu$.

## 2. Which identities are checked

For each interval $[\mu_-,\mu_+]$ put $\ell=16(\mu_+-\mu_-)$ and $\theta=(\mu-\mu_-)/(\mu_+-\mu_-)$. The intervals are $[-4,1],[1,9/4],[9/4,19/2]$, so $\ell=80,20,116$ respectively. The first 428 decoded words form the list for $K$, and the first 60 of these form the list for $K_\mu$. Let $G_+$, $G_-$ be the ordinary Grams, in **upper endpoint first** order. These are the vectors named Ulo and Uhi respectively, since Ulo multiplies the distance from the lower endpoint. Denote their positive sums by $P_+,P_-$. Write $C$ for the single ground-state coefficient array for the entire interval.

The five terminal words are the identity, $n_{0\uparrow}$, $c_{0\uparrow}c_{\hat x\downarrow}$, $c^\dagger_{0\uparrow} c_{\hat x\uparrow}$ and $n_{0\uparrow}n_{0\downarrow}$. Write $p,h,D_0$ for the last three expectations starting with the pair. At each endpoint $i=+,-$, let $(a_i,b_i,c_i,d_i,-d_i)$ be the decoded coefficients and let
$$
F_i=a_i+\tfrac7{16}b_i+c_i p+d_i(h-D_0).
$$
The program forms the signed residual of
$$
\mathcal R_i=\ell P_i+16\mathcal P(C,K_{\mu_i})+\ell F_i .
\tag{1}
$$
Here $\mathcal P(C,K_{\mu_i})$ means the displayed contraction, computed with the endpoint parameter. A state at $\mu$ need not satisfy the ground-state inequality at the two endpoint fields. We require only the linear combination with weights $\theta,1-\theta$, whose ground-state form is at $\mu$. The CAR and symmetry reductions and the upper bounds on the residual apply independently of the field.

Writing $u=-e=11271/15625$, the energy constraint gives $h-D_0\ge u/8$. The coefficients satisfy $c_i>0$ and $d_i\ge0$. If $r_i$ is the upper bound on $\mathcal R_i$, define
$$
M_i(t)=a_i+7b_i/16+c_i t+d_i u/8-r_i/\ell .
\tag{2}
$$
For the true pair expectation $p$, (1) implies
$$
\theta M_+(p)+(1-\theta)M_-(p)
+\theta P_++(1-\theta)P_-\le0 .
\tag{3}
$$
In particular a nonnegative interpolated margin at $t$ proves $p\le t$. A separately certified lower bound on the interpolated positive sum can be added directly to the margin in (3). The fields in [rows.json](rows.json) give $16\mu_i$, $\ell$, the five terminal coefficients, the plain absolute sum, the refined numerator $8192 r_i$ and an upper rounding of the zero of $M_i$ in units of $10^{-12}$. Digit zero is the **upper** endpoint.

## 3. Reconstruction in the local CAR algebra

Each decoded word is an ordered product of one-mode factors. The four labels $0,1,2,3$ represent $1-n,c,n,c^\dagger$, respectively. The corresponding two-by-two matrix units are indexed by $00,01,11,10$. The mode rank in the code is determined by $256(x+16)+8(y+16)+4s$ and the factor label occupies the last two bits. To multiply words, insert the right factors one at a time into increasing mode order, picking up a minus sign each time two odd factors on distinct modes cross. On a repeated mode use matrix-unit multiplication, possibly giving zero. The adjoint exchanges labels 1 and 3 and reverses the factor order. Reordering the reversal contributes $(-1)^{k(k-1)/2}$ for $k$ odd factors.

For commutators first expand $1-n=cc^\dagger$ and $n=c^\dagger c$. Use the ordinary Leibniz rule and
$$
[H,c_{x\sigma}]=\sum_{y\sim x}c_{y\sigma}-8c_{x\sigma}n_{x,\bar\sigma},
\qquad [H,c_{x\sigma}^\dagger]=-[H,c_{x\sigma}]^\dagger .
$$
Finally add $-\mu q(B)B$. The upper triangle suffices in the ordinary sum by symmetry and $h\mapsto h^{-1}$. The code uses the full list of ordered pairs in the ground-state sum, including the skew multipliers.

Merge equal expectations under translations, the eight $R_h$, spin flip, and adjoint. Spin flip carries the same down-spin parity sign as a quarter turn, as stipulated in St. For every even word the factor is $(-1)^{(k+f')n_\downarrow}$ for rotation exponent $k$, spin flip flag $f'$ and number of down-spin letters $n_\downarrow$ before the transformation. The spatial reflection alone has no sign. The CAR reordering sign is applied separately. Every comparison is on even words because the original list consists of odd words and the generator preserves parity. A word equivalent to its negative has zero expectation. Replace each remaining hole projector by $1-n$ and repeat the merging. The plain sum of absolute coefficients now bounds (1) since each product has norm at most one. All six sums are below their respective original residual caps. No operator-class counts or check results from Lean are used to infer cancellation.

## 4. Refining the residual

Define $Z_i=2n_i-1$ on a single mode. Expand the remaining $n_i=(1+Z_i)/2$ and regroup. These new diagonal factors transform just like the old ones and have norm one. Multiply coefficients by 256 to clear denominators, checked by the number of diagonal factors. Keep the constant exactly. A single $Z_i$ has expectation $-1/8$ since both densities are $7/16$. Bound the other diagonal products by one in norm.

In each remaining word choose one odd factor, move it to the end and call the product of the other factors $F$. At least one odd factor remains in $F$. Equivalent orientations are obtained by translations, rotations, reflections, spin exchange and taking adjoints. Each orientation represents the same expected scalar up to a sign. In the adjoint case commute the singleton back to the end as needed. Choose a common representative of the ordered factors of $F$ and average over the transformations that attain it. The number used divides 32, which is checked. The singleton mode remains outside the support of $F$ after every transformation.

After this choice the sum for each fixed $F$ has mean $\omega(F C)$ with
$$
C=\sum_i (v_i c_i+w_i c_i^\dagger),\qquad
\|C\|^2\le\|CC^\dagger+C^\dagger C\|=\sum_i(|v_i|^2+|w_i|^2).
$$
The checker sums absolute contributions separately for each singleton mode and type, including repeated images. This dominates the absolute values of the signed coefficients. If $P=n_j$ is the occupation of any odd factor in $F$, then $FC=P(FC)(1-P)$ or $FC=(1-P)(FC)P$. The complementary projections and Cauchy–Schwarz give
$$
|\omega(FC)|\le \|FC\|\sqrt{\omega(P)\omega(1-P)}\le \|C\|/2.
$$
This is also valid when $C$ contains both creation and annihilation operators. The check of disjointness is made after grouping. Selecting which odd factor to remove changes only the strength of the estimate. The selection algorithm uses integers. The final sums are rebuilt for the selected choices and each Euclidean norm rounds upward by taking an integer square root plus one. The factor 32 from the orientation averages combines with the factor 256 above, giving the scale 8192 in the saved rows.

## 5. A smaller required interval for the field

The [original field bounds, lines 6803–6830](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean#L6803-L6830) suffice at the upper end, since $28/3<19/2$. At the lower end take $B=c_{0\uparrow}$ in $K_\mu(B,B)\ge0$. This gives
$$
\frac7{16}\mu\ \ge\ 8D_0-\omega(c_{0\uparrow}^\dagger C),
\qquad C=\sum_{y\sim 0}c_{y\uparrow}.
$$
Here $D_0\ge0$. The last product transfers occupation at the origin, and the estimate of Section 4 gives $|\omega(c_{0\uparrow}^\dagger C)|\le\|C\|/2\le1$. Thus $\mu\ge-16/7$. At this new lower endpoint in the first interval $\theta=12/35$. The script checks $12 M_+(t)+23 M_-(t)>0$ there and $M_+(t)>0$ at the other end. On the next two intervals it checks both endpoint margins. Linearity of the margins then proves the stated bound by (3). The same printed rows can be reused with any stronger positive-form inequality whose hypotheses are valid on its specified field subset.

## 6. Reproduction

From the directory containing this note, with Python 3.10 or later and NumPy installed, run

~~~text
python -I -B verify.py PATH_TO_H03_SOLUTION_LEAN
~~~

One may also pass a folder containing H03-Solution.lean. The default is the upstream folder in the parent directory. [factors.py](factors.py) checks the SHA-256 digest of the input before decoding the certificate data. [verify.py](verify.py) reconstructs all six inequalities and compares them with [rows.json](rows.json). The input supplies candidate words and coefficients only. Their validity is tested by the residual calculation itself, so the algebra check can be understood even without studying the compression scheme.

The only fixed-width numerical operations in the Gram products are signed 64-bit integer computations. Each input row has squared norm strictly below $2^{63}$ by a Python-integer check. For each pair of rows, the sum of the absolute values of all paired products is bounded by the product of their norms by Cauchy–Schwarz. The transformations are signed permutations of the columns, so this bound controls each product and every partial sum, including the sums of disjoint blocks. All further coefficient products, sums, square root bounds and comparisons use arbitrary precision integers or exact rational arithmetic. The original analytic H3 reduction and H13 energy theorem remain inputs to the mathematical conclusion.
