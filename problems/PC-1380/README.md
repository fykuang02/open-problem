# PC-1380 · All spatial profiles of short charges in the PXP deformation plane

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001380/) · Partial result

Take an even periodic chain with $L\ge 28$, projected onto strings without neighboring ones. Write $a=|0\rangle\langle1|$, $b=a^\dagger$, $n=ba$, and use a dot for identity. A word with subscript $j$ begins at $j$ and is compressed on both sides to the allowed space. Use the three lists

$$
D_0=(a,b),\qquad D_1=(a.n,b.n,n.a,n.b),\qquad D_2=(aba,bab).
$$

Set $X_i=\sum_j\sum_{w\in D_i} w_j$ and $H=AX_0+BX_1+CX_2$ with $A\ne0$. Allow arbitrary complex coefficients **at every site independently** in a candidate charge $Q$. Its only locality requirement is that it be a sum of compressed matrices on at most eight consecutive sites. Exterior blockade conditions cost no sites in this convention.

**Classification.** The commutant in this space consists of $I,H$, with exactly one exception. When $C=0,\ B=-A,\ 4\mid L$, add two more independent generators

$$
F_r=\sum_{k=0}^{L/2-1}(-1)^k n_{r+2k}n_{r+2k+2},\qquad r=0,1.
$$

Here and below a list of generators denotes its linear span. These are momenta $\pm\pi/2$ after taking complex combinations. They illustrate why a calculation at momenta $0,\pi$ cannot by itself settle the arbitrary-profile problem.

The card's Hamiltonian has $(A,B,C)=(1+2h-2g,-2h+g,-2g)$. In particular $C=0$ implies $A+B=1$. The entire bare-flip chart of that plane has only the two trivial generators, including an open neighborhood of the reported line. Indeed $Z=1-2n$ gives $H_p=2X_0-2X_1$. For the nested commutator, the inner flips touch on a single bond. With sites $0,1$ (even, odd), the outer flips can be at $-1,0,1,2$ with signs $+,-,+,-$. Translating the resulting expression over all bonds is legitimate because moving by one site changes both commutator signs. Multiplying these four local brackets gives $K=-2X_0+X_1-2X_2$. The [check](check.py) also verifies this identity by applying the original three flips to every allowed 12-site configuration.

## A local proof without choosing a momentum

The finite exact elimination below is part of the proof. The use of lifted variables follows [Qian's uniform calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7378). The new step is to keep **displacements**, prove relations using small windows of output sites, and transport those relations between coupling components and between windows.

1. Use words on $.,a,b,n$ trimmed of exterior dots, rejecting any adjacent specified letters that force neighboring ones on input or output. These span by expanding the fourth matrix unit $|0\rangle\langle0|=1-n$. Keep the scalar separately. Their anchored copies of width at most $w$ are independent for $L>2w$. To see this, fix all sites that change and the directions of the changes. For each remaining legal set of spectator ones, set every other unchanged bit to zero. The resulting matrix entry sums the word coefficients with the specified changes and subsets of that spectator set. Subtraction in increasing spectator count recovers each coefficient, starting with the vacuum entry in the diagonal sector. Each nonempty support fits in a unique shortest arc since the exterior gap is longer than half the chain. This also proves the statement for the output words below.

2. For a word place an explicit zero matrix unit at each unspecified neighbor of a specified letter. On legal strings this implements compression and preserves legality. Multiply the guarded words as tensor products of matrix units. Discard illegal products, drop zero tests already implied on compression by an adjacent $a,b,n$, then expand every remaining zero test as $1-n$. Terms whose original intervals have at least one intervening site commute, since the only possible common tests are diagonal guards. Thus an input of width eight and a Hamiltonian term of width three produce words of width at most $8+3+2=13$. There is no aliasing at the stated lengths.

3. Put $d=(A,B,C)$ and expand $Q=q_\varnothing I+\sum_{j,w} q_{j,w}w_j$. Introduce independent variables $v_{j,w,i}$ for the products $d_i q_{j,w}$ with $i$ in the active support $J=\{i:d_i\ne0\}$. For each input word at 0 form $[w_0,X_i]$. A term $t u_x$ contributes $t v_{j-x,w,i}$ to the equation for output $u$ anchored at $j$. Discard scalar equations. Every remaining equation is necessary. The code treats all integer indices as distinct even when a calculation would wrap on a ring. This only relaxes the equations since a periodic solution on the ring extends to integer indices.

4. Start with the 1,869 words through width eight. Use all outputs anchored at 0. Row reduce over the rationals. A row containing a single variable forces $q_{j,w}=0$ there since its coupling is active. The same equations hold with all indices shifted by any integer. Thus this word can be removed at **all** positions in every copy. Iterate to stability, then repeat with output anchors $0,1,2,3$. No uniformity of the unknown coefficients is used. The two surviving counts are given below. Here $D_J$ is the union of active lists.

| $J$ | Single anchor | Four anchors | Surviving words |
|---|---:|---:|---|
| $0,1,2$ | 55 | 8 | $D_J$ |
| $0,1$ | 117 | 7 | $D_J$ and $n.n$ |
| $0,2$ | 4 | 4 | $D_J$ |
| $0$ | 288 | 2 | $D_J$ |

5. For the surviving words use anchors $-6,\ldots,6$. For each active $i$ pivot first on variables outside copy $i$ or outside positions $-2,\ldots,2$. Each row left wholly in this block is an identity in the $q$'s after division by $d_i$. Multiply it by any active $d_l$ and shift by $-4,\ldots,4$, appending the resulting rows. After this step ordinary elimination verifies the following equalities (the script also tests for stabilization).

$$
v_{0,a,0}=v_{1,a,0},\qquad
v_{0,w,0}=v_{0,a,i}\quad(w\in D_i,\ i\in J).
$$

The final ranks in table order are $359,201,121,28$. The program uses integer cross multiplication and divides rows by their content. For each claimed equality it reduces the difference of the two coordinates to zero. These tests certify the required implications without relying on a numerical rank estimate.

By translating the first equality $q_{j,a}$ is constant, say $u$. Translating the second one fixes all listed coefficients to $ud_i/A$. Subtract $(u/A)H$ and the scalar. Only the $J=\{0,1\}$ case can have anything left, necessarily $F=\sum_j f_j n_j n_{j+2}$. A flip at $j$ with $d$ occupied distance-two neighbors has amplitude $A+Bd$. Its change in $F$ up to sign is $f_{j-2}n_{j-2}+f_j n_{j+2}$. The two neighbors can be set independently with all intervening bits zero. Hence commutation requires and suffices that

$$
(A+B)f_j=0,\qquad (A+2B)(f_{j-2}+f_j)=0
$$

at every site. This proves the exceptional case, including the divisibility condition and its converse.

## Scope and comparison

* [Floquet-PXP study](https://arxiv.org/pdf/2312.16288) motivates the parameter plane. [Corcoran, de Leeuw and Pozsgay, §8.3](https://arxiv.org/pdf/2405.15848#page=34) already test the $H_p$ perturbation for integrability and study nearby short-range parents. [Park and Lee](https://arxiv.org/abs/2403.02335) treat undeformed PXP with a much more general length bound.
* [Qian, #7378](https://github.com/OpenRSI-Foundation/physics-commons/issues/7378) covers the same nonzero-$A$ parent class with uniform charges through projected width seven. [PC-3632, #7975](https://github.com/OpenRSI-Foundation/physics-commons/issues/7975) allows broader period-two perturbations in a quantitative ball about one endpoint and period-two charges through width eight. The result here handles the entire chart with every spatial profile at once and identifies the exceptional charges away from the two-parameter surface.
* The Hamiltonian class is uniform, real Hermitian for real couplings, reflection even and excitation-parity odd. It contains all parents of those symmetries through projected width three, since the only possibilities are a single flip with an optional distance-two spectator and three alternating flips. A parent outside the class, one with a longer first charge, or a quasi-local hierarchy is still possible. No quantitative neighborhood in other Hamiltonian directions or explanation of the level statistics follows.

Run `python -B -I -X utf8 check.py` with standard Python 3.10+ and compare [stdout](check_output.txt). [Research record](log.md).
