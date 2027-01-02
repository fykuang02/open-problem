# Jain-root zero modes through 16 particles and a mixing constraint at every size

We study the spherical projector problem of [Sreejith, Fremling, Jeon and Jain, §§VI–VII](https://arxiv.org/pdf/1809.06325). The six-particle constraint explains the three reported non-Gaffnian mixing values without fitting. **We construct and verify the non-Gaffnian Jain-root state for N = 8, 10, 12, 14 and 16.** Existence at arbitrary sizes, the spectral gap and adiabatic continuity remain open.

Set $N=2M\ge8$ and $d=2Q=3(M-1)$. Represent each one-body spin by a binary form of degree $d$. **No total singlet assumption** is needed in the following regular range. Write the allowed degree-six relative polynomial as $B+bA$, where
$$
 B(0,0,x,y)=x^3y^3,\qquad A(0,0,x,y)=x^2y^2(x-y)^2 .
$$
For finite $b\ne1$, any nonzero zero mode is unique up to normalization and has
$$
 b=0\quad\text{or}\quad b=-1/4 .
$$
The first value gives Gaffnian mixing. For the second, the projector parameter in the sign convention with opposite leading $33$ and $42$ signs is
$$
 \lambda_N=-\frac{\sqrt{(A,A)/(B,B)-r^2}}{4-r},
 \qquad r=(A,B)/(B,B).
 \tag{1}
$$
In particular $\lambda_\infty=-\sqrt{61}/48$ along any such sequence. The excluded lines $b=1$ and $b=\infty$ have limiting mixing **magnitudes** $\sqrt{976}/23$ and $\sqrt{976}/20$, far outside the branch near $-0.18$. These two exceptional lines are treated separately below.

## Relative polynomials and the sphere normalization

Work in an affine chart, so a wavefunction is a symmetric polynomial $F$ of degree at most $d$ in each coordinate. In a subset of $l$ particles, the first possible Taylor form at coincidence has relative degree $j$ when its highest possible total spin is $lQ-j$. Indeed the highest-weight polynomials in that spin have total degree $j$ and are annihilated by the sum of affine derivatives. The rotated evaluations of their leading term span each spin multiplet by irreducibility. Equivalently one can move any chosen coincidence point to zero by a common sphere rotation. The nonvanishing coordinate factors and common first derivative of the chart change only scale the first homogeneous term. Thus, after exclusion of lower orders, excluding a line of multiplicities imposes orthogonality to that line on the leading relative form at each center.

A triple zero forces at least two powers at triple coincidence by symmetry. For four particles the first degree is at least four, as setting two particles to zero forces the factor $x^2y^2$, and a symmetric polynomial vanishing on every pair diagonal contains the squared Vandermonde of degree 12. The order-four projector removes degree four. Degree five is impossible. In fact on monomial symmetric polynomials with weakly increasing exponent tuples summing to five, omit triples of zero exponents and impose the sum-of-derivatives equation. The allowed tuples $0023,0113,0122,1112$ have coefficients satisfying $2a+2b'=6a+2c=3b'+4c+e=8e=0$.

In degree six the corresponding two-dimensional kernel is spanned by the following coefficients, one per **distinct** permutation.

| tuple | 0024 | 0033 | 0114 | 0123 | 0222 | 1113 | 1122 |
|---|---|---|---|---|---|---|---|
| A | 1 | −2 | −1 | 1 | −3 | 0 | 0 |
| B | 0 | 1 | 0 | −3/2 | 6 | 6 | −3 |

A factor of order three on approaching a third particle characterizes $B$. The translation-invariant symmetric degree-two form on three variables is one-dimensional and is nonzero on a generic paired diagonal, so the third-order zero of $B(0,0,x,y)$ in $x$ suffices to exclude the triple $3Q-2$ channel. Use the sphere scalar product with each unsymmetrized monomial of tuple $q$ having squared norm $\prod_i\binom d{q_i}^{-1}$. Take $T_{33}=B/\|B\|$ and $T_{42}=-(A-rB)/\|A-rB\|$. Orthogonality to $T_{42}+\lambda T_{33}$ gives $\lambda=bt/(1+br)$ with $t=\|A-rB\|/\|B\|$. This implements the opposite signs of the $P_{33}$ coefficient in $T_{33}$ and the $P_{42}$ coefficient in $T_{42}$ specified just before Eq. (27) of the linked arXiv version. It also reproduces the reported negative signs for the three numerical roots. Reversing one basis sign reverses the mixing sign. After multiplying all norms squared by $d^6$, the monomial weights tend to $\prod_i q_i!$, giving $r\to-20/43$, $t^2\to976/1849$.

## A five-particle exclusion

For finite $b\ne1$, a five-particle coincidence costs at least **eleven** powers. To see this, specialize a putative first form of degree at most ten to $(0,0,x,y,z)$ and remove $x^2y^2z^2$. The remaining symmetric three-variable polynomial $G$ has degree at most four. At $y=z=t$, the two fused pairs supply a sixth-order zero when their centers meet, and the remaining particle supplies a double zero at each center. Thus $G(x,t,t)=c\,t^2(t-x)^2$. This determines $G$ uniquely since the squared three-variable Vandermonde has degree six. The answer is
$$
 c(x^2 y^2+y^2z^2+z^2x^2-xyz(x+y+z)).
$$
As $x,y$ approach zero with $z$ fixed, the leading quadratic in $G$ is proportional to $x^2+y^2-xy$, forcing $b=1$ if $c\ne0$. A zero specialization would force the entire translation-invariant first form to contain the squared five-variable Vandermonde, also impossible. The argument applies with arbitrary spectators.

## Injectivity of full pairing

Put $k$ pairs at $w_i$ and leave $u=2(M-k)$ single particles $z_a$. Factor the restriction as
$$
 F(w_1,w_1,\ldots,z_u)=
 \Delta(w)^6 \prod_{i,a}(z_a-w_i)^2 G_u(w;z).
$$
The degree bounds on $G_u$ are $u$ per pair and $3M-3-2k$ per single. At $u=0$ the remainder is a constant $C$. I claim $C=0$ implies $F=0$.

Otherwise take the maximal $k$ giving a nonzero restriction. Then $u\ge2$ and $G_u=\Delta(z)^2 R$ where $R$ has degree at most $k-u/2-1$ per single. At $z_1=w_i=w_j$ the five-particle exclusion forces $R=0$, since the extracted factors there cost only ten powers. Also $R=0$ at $z_1=z_2=w_i$. Indeed the degree-six form at this four-particle cluster has zero double-pair restriction by maximality, hence vanishes since $b$ is finite. These arguments at generic other points are polynomial identities.

Set $z_1=w_1=x$. The resulting $R$ contains
$$
 \prod_{j>1}(x-w_j)\prod_{a>1}(x-z_a).
$$
For $u>2$ the required degree $k+u-2$ exceeds the available $k+u/2-1$. Thus $R$ vanishes on every single-pair diagonal, impossible by the degree per single. If $k=0$ the negative degree bound already suffices.

For $u=2$ denote the other single by $y$. Now the specialization is
$$
 (x-y)\prod_{j>1}(x-w_j)D(y;w_2,\ldots,w_k)
$$
where $\deg_y D\le k-3$ and each remaining pair degree is at most one. Put $y=w_2$ and interchange the two marked pair-single groups. Cancelling common factors gives
$$
 \prod_{j>2}(x-w_j)D(y;y,w_3,\ldots)=
 \prod_{j>2}(y-w_j)D(x;x,w_3,\ldots).
$$
Consequently $D(w_i;w_2,\ldots,w_k)=c\prod_{j>1,j\ne i}(w_i-w_j)$ for $i>1$ with one constant $c$. Indeed divisibility exhausts the individual degree in all the remaining pairs and symmetry gives the same constant for each $i$. Interpolation at the $k-1$ nodes gives leading coefficient $(k-1)c$ in degree $k-2$, so $c=0$ and $D=0$. This again contradicts the degree per single. Injectivity follows.

Normalize $C=1$. Uniqueness makes the state a singlet because its line is rotation invariant and SU(2) has no nontrivial one-dimensional representations.

## Two unfused particles

Write $k=M-1$, $D_i=(x-w_i)(y-w_i)$. Singlet covariance and the five-particle exclusion give
$$
 G_2=\prod_iD_i+
 a(x-y)^2\sum_{i<j}(w_i-w_j)^2\prod_{\ell\ne i,j}D_\ell .
 \tag{2}
$$
Indeed the degrees in homogeneous spinors are 2 per $w_i$ and $k$ per $x,y$. Send $x,y$ to zero and infinity by complexified rotations. The remaining symmetric form has total affine degree $k$ by diagonal scaling, and at most one exponent zero and at most one exponent two by the five-particle exclusion at the two poles. Thus there are at most two independent orbit sums, spanned by the displayed forms. The first coefficient follows by setting $x=y$. Taking $x,y$ to any $w_i$ gives $b=(M-2)a$.

## Six-particle compatibility

Take $k=M-2$ paired centers, one at zero and the others fixed at generic nonzero values. Bring the four remaining singles to zero. In $G_4$ specialize the last two singles to $t,t$ and use (2). Directly from the extracted factors this gives
$$
 G_4(x,y,t,t)=\left[\prod_i(t-w_i)^2\right](x-t)^2(y-t)^2 G_2(w,t;x,y),
$$
where the two factors involving $x,y$ outside the product occur only once. Removing the common constant $\prod_{i:w_i\ne0}w_i^4$, the degree-ten term is
$$
 t^2(x-t)^2(y-t)^2
 \left[xy(x-t)(y-t)+(x-y)^2
 \{a t^2+h((x-t)(y-t)+xy)\}\right],\qquad h=(M-3)a.
 \tag{3}
$$
There are no lower orders even before identifying the last two singles, since the squared Vandermonde has degree 12. The homogeneous degree-ten form in four singles is likewise uniquely determined by (3). Each single has degree at most five in this form, since sending the other three to the paired center costs at least eleven powers, of which six have been extracted.

Write $c_q$ for its monomial coefficients as in the first table. Comparing (3) yields
$$
 c_{0235}=-h/2,\qquad c_{1135}=3h .
$$
The check script verifies all coefficients of the extension with integer arithmetic after clearing denominators. In the first two variables the quadratic coefficient multiplying the spectator monomial of powers $3,5$ must be proportional to $xy+b(x-y)^2$ by the degree-six rule at the pair at zero. All lower coefficients in those two variables vanish by the order-six constraint. Hence
$$
 -h/2=b(3h-h)=2bh .
$$
Since $M\ge4$, either $a=0$ or $b=-1/4$. This proves (1) for the non-Gaffnian branch. It predicts magnitudes $0.19033588,0.18190627,0.17742931$ for $N=8,10,12$ in agreement with the reported diagonalizations, then $0.17464884$ approximately at $N=14$ (see exact check output for the rounded value).

Neither the local extension in (3) nor uniqueness proves that an entire sphere polynomial exists at (1). It also does not exclude sequences changing branches via the exceptional lines. No root dominance was assumed. The following arguments determine the root and prove existence for five sizes.

## Dominance at the Jain root

In the regular range, take an arbitrary subset of $n$ particles and let its first homogeneous form at a common center have total degree $S$. This inherits the triple, four-particle and five-particle vanishings, including the degree-six line, by rescaling the coordinates of the subset and taking the leading term. Choose a maximal specialization of these $n$ variables to $k$ pairs and $u=n-2k$ singles on which the form survives. After extracting the same factors as in the injectivity argument, including the squared single Vandermonde, the residual polynomial $R$ has degree
$$
 S-3k(k-1)-2ku-u(u-1).
$$
It vanishes if two centers and a single are equal, or if two singles and a center are equal, by the same local arguments as above.

Match as many centers as possible to distinct singles by setting their coordinates equal, retaining a nonzero result. Suppose there are $\ell$ such matches, with new variables $t_1,\ldots,t_\ell$. In the restriction of $R$ we have

* one factor for each difference between an unmatched center and unmatched single, by maximality,
* one for each difference between a matched variable and any unmatched variable, by the two vanishings,
* two for each difference between matched variables. To see the last assertion, hold the first match fixed and temporarily undo the second. Both the separate center and the separate single must supply a factor against the first match. Reimposing the second match gives the square.

The resulting degree lower bound on $R$ is
$$
 (k-\ell)(u-\ell)+\ell(k+u-2\ell)+\ell(\ell-1)=ku-\ell .
$$
Thus $S\ge3k(k-1)+3ku+u(u-1)-\ell$. For even $n=2j$, subtract $3j(j-1)$ from the right side to obtain $u(u+2)/4-\ell\ge0$ since $u$ is even and $\ell\le u$. For odd $n=2j+1$, subtract $3j^2-1$ to obtain $(u+1)^2/4-\ell\ge0$. For $n=1$ simply use degree zero.

Apply this at center zero. Every monomial of the singlet, with exponents sorted in increasing order, has every prefix sum at least the corresponding Jain prefix sum
$$
 S_1=0,\quad S_{2j}=3j(j-1),\quad S_{2j+1}=3j^2-1\quad(j\ge1,\ 2j+1<N-1),
$$
with the even formula also at $2j=N$. The total degree is fixed by the singlet condition, so the individual degree cap supplies the final odd bound $S_{N-1}=3M(M-1)-d=3(M-1)^2$. Thus no monomial lies outside Jain dominance.

## The Jain coefficient is nonzero

In fact the entire root can be read off without extending a single extra wavefunction. Order the variables in successive pairs from low to high exponents. Normalize the full paired restriction to $\Delta(w)^6$. The outermost pair has exponents $(d,d)$, the innermost $(0,0)$, and pair $j$ for $2\le j\le M-1$ has exponents $(3j-4,3j-2)$. I claim the coefficient of this **one ordered monomial** is
$$
 \frac{b}{M-2}(-1/2)^{M-3}.
 \tag{R}
$$

Peel off the outer pairs successively by taking their prescribed coefficients. Denote the remaining polynomial on $2j$ particles by $H_j$, of degree $3j(j-1)$. It inherits the cluster rules by linearity. It is translation invariant: translating all its variables cannot generate lower-degree terms by the even cluster bound just proved, and its highest homogeneous part is unchanged. It obeys the same prefix bounds by direct coefficient extraction. In particular its individual degrees are at most $3j-2$. Denote the constant multiplying $\Delta^6$ in its fully paired evaluation by $C_j$, allowing zero.

Extracting the two highest powers $d,d$ simply sets the final pair at infinity in the full-pair calculation, so $C_{M-1}=1$. More generally, the two-single restriction of $H_{M-1}$ is obtained from (2) by sending one paired center to infinity and extracting its highest power. In this restriction put the remaining $M-2$ centers at zero after removing their mutual Vandermonde and their factors against the singles. The residual polynomial is
$$
 (xy)^{M-2}+a(M-2)(xy)^{M-3}(x-y)^2 .
$$
Thus $C_{M-2}=a(M-2)=b$, by extracting the last prescribed pair of $H_{M-1}$. In this extraction the factors against the singles supply their highest powers because the required sum of the two single exponents is maximal by the preceding even prefix bound.

For the recursion put $j=k+2$ with $3\le j\le M-1$. Use the same extracted pairing factors for $H_j$, writing its remainders as $G_2,G_4$ locally. No divisibility here needs division by $C_j$. With $k+1$ centers at zero,
$$
 G_2(0^{k+1};x,y)=C_j(xy)^{k+1}+E_j(xy)^k(x-y)^2,\qquad E_j=C_{j-1}.
$$
Indeed $G_2$ has degree $2k+2$ in total and at most $k+2$ in each single. The diagonal fixes $C_j$ and the extreme coefficient fixes $E_j$ by maximal pair-degree extraction as above. For $k$ centers at zero and one at $t$, prefix dominance forces divisibility by $(xy)^{k-1}$. To see this, fuse the first $2k$ particles in pairs, scale their centers to zero, and remove their mutual Vandermonde. A single joining that cluster must have exponent at least $3k-1$ by the odd prefix bound. The extracted factors contribute $2k$ and the factors against $t$ are generically nonzero. Hence
$$
 G_2(0^k,t;x,y)=(xy)^{k-1}
 \left[C_j xy(x-t)(y-t)+(x-y)^2\{a' t^2+h(x-t)(y-t)+gxy\}\right].
$$
The diagonal determines the first term. The remaining symmetric quadratic after division by $(x-y)^2$ has exactly the indicated basis. Differentiate at $t=0$. By center symmetry and translation invariance the derivative is $-(\partial_x+\partial_y)/(k+1)$ applied to the preceding all-centers-zero expression. Comparing the coefficient of $(xy)^{k-1}(x-y)^2(x+y)$ after removing the $C_j$ term gives
$$
 h=\frac{k}{k+1} E_j.
$$

Now set the $k$ centers in $G_4$ to zero and divide by the product of the four single variables each to power $k-1$, justified by the same odd prefix argument. The result is a symmetric degree-ten polynomial $Q$ with individual degree at most five. Every two exponents sum to at least two by the even prefix bound, since each of the four single variables has already supplied $3k-1$ powers including the extracted factors. Consequently the coefficient of $x^0y^5 t^5$ in $Q(x,y,t,t)$ equals twice the coefficient of tuple $0235$. No other exponents are possible on the two identified variables. By specializing the pair $t,t$ as in (3),
$$
 Q(x,y,t,t)=t^2(x-t)^2(y-t)^2
 \left[C_j xy(x-t)(y-t)+(x-y)^2\{a't^2+h(x-t)(y-t)+gxy\}\right].
$$
Setting $x=0$ shows this coefficient is $-h$. But tuple $0235$ corresponds precisely to the two outer prescribed pairs, after adding $3k-1$ to each entry. Its coefficient is $C_{j-2}$, since the inner $k$ pairs were evaluated at the minimal total degree. We have proved
$$
 C_{j-2}=-\frac{j-2}{2(j-1)} C_{j-1}.
$$
Applying this for $j=M-1$ down to 3 gives (R) from $C_{M-2}=b$. The final polynomial $H_1$ is constant. For the non-Gaffnian regular branch $b=-1/4$, the coefficient never vanishes. Together with dominance this gives exactly the Jain root whenever the state exists.

## The two exceptional lines

A singlet with the Jain root already has the five-particle exclusion from the prefix bound $S_5\ge 11$ at zero and translation invariance. For finite $b=1$ the arguments from injectivity through six-particle compatibility therefore apply without change and rule out this value. Equation (R) also rules out the Gaffnian value for the prescribed root.

For $b=\infty$ and **even** $M$ there is no zero mode at this flux. Indeed $A(0,0,t,t)=0$, so every pair-pair zero has order at least eight by symmetry of the two centers. Take a maximal nonzero specialization with $k$ pairs and $u=2M-2k$ singles. After the standard extraction, its remainder contains both $\Delta(w)^2$ and $\Delta(z)^2$. The case $k=0$ violates the individual single degree bound and $u=0$ violates the pair degree bound. Otherwise
$$
 u\ge 2(k-1),\qquad k+3u/2-3\ge 2(u-1).
$$
They force $u=2k-2$, or $M=2k-1$ odd. We leave this exceptional odd-$M$ case open. In particular if singlet Jain-root states exist at all sufficiently large even particle numbers and their mixings converge, the subsequence with $4\mid N$ alone fixes the limit to $-\sqrt{61}/48$ in this convention.

## Extending from a partially paired polynomial to the full wavefunction

This lemma reduces existence on the $b=-1/4$ line at a fixed size to a shorter sequence of polynomial identities. Fix $M\ge4$, and at level $u$ let $k=M-u/2$, $d_u=k+3u/2-3$. The unknown $G_u(w;z)$ is symmetric separately in $k$ pair centers and $u$ singles, of degree at most $u$ in each center and $d_u$ in each single. Start with $G_0=1$. At successive even levels impose

$$
 G_u(w;z,t,t)=
 \prod_{i=1}^k(t-w_i)^2\prod_{\ell=1}^{u-2}(z_\ell-t)^2
 G_{u-2}(w,t;z). \tag{P}
$$

In addition require two local tests whenever there are enough variables.

* **Four.** With two singles at $w_i+x,w_i+y$, the terms below degree two in $x,y$ vanish and the quadratic part is a spectator-dependent multiple of $xy+b(x-y)^2$.
* **Five.** $G_u$ vanishes when two centers coincide with one single.

**Tail lemma.** Once (P) and the two tests hold through the largest even $u<M$, all further levels exist uniquely and obey all three conditions. In particular the top level $G_{2M}$ is a nonzero zero mode for the specified mixing line. The condition for an automatic step is $u\ge 2k$.

### Pair extension

At any step (P) admits a lift with the required degree bounds if (P) holds at the preceding levels. Here are details since interpolation on repeated roots can have derivative obstructions.

Fix the old centers temporarily. A symmetric polynomial of degree at most $d$ per single corresponds to a homogeneous polynomial of degree $d$ in the $u+1$ coefficients of the binary form whose linear factors are the $u$ single spinors. Indeed substitution is injective by factorization, and both dimensions are $\binom{u+d}{d}$. The forms with a double root constitute the discriminant hypersurface. It is irreducible by parametrizing it with one repeated and $u-2$ other roots. Its reduced equation has degree $2u-2$ in the coefficients, since the squared product of all pair brackets has that degree per spinor and vanishes simply in the squared separation of a generic colliding pair.

Take $d=d_u$. The right side of (P) has degree at most $2d$ in $t$ and $d$ in every other single, and is symmetric in the others. Homogenize each spinor to these degrees. This defines a rational function homogeneous of degree $d$ on the affine discriminant cone: the choice of repeated root is unique generically, recovered by taking the polynomial's gcd with its derivative in a finite chart. Equivalently on a root chart multiply the monic evaluation by the $d$th power of the leading coefficient. Homogenization makes this independent of the factor scalings. It is regular where there is just one double root and the remaining roots are distinct.

In codimension one on this cone there are only two additional collision patterns. Locally one may separate clusters and work in the coefficients of the factors of the respective degrees. The multiplication map has invertible differential for coprime monic factors, as seen by reducing its differential modulo each factor. Thus these are valid formal coordinates at such points, with an extra nonzero scale coordinate. A choice of affine chart moves all roots away from infinity.

1. At two double roots the transverse equation is $p q=0$ for the two squared separations. Restrictions to the two branches glue if they agree at $p=q=0$, by adding the two power series and subtracting their common restriction. Substituting (P) twice gives exactly that agreement: the two new centers $t,v$ occur symmetrically, including the factor $(t-v)^6$.
2. At a triple root use the cluster centroid $c$ and write the roots as $c+s,c+s,c-2s$. The centered coefficients generate the cusp ring of series in $s^2,s^3$. The value in (P) is divisible by $s^2$ because one factor is $(-3s)^2$. Hence there is no forbidden linear coefficient.

For clarity, these local checks suffice even though the discriminant need not be normal. Write the rational function as $A/B$ in its affine coordinate ring $R$, with $B$ nonzero. The series checks give $A\in(B)$ locally there, since completion of the Noetherian local ring is faithfully flat (equivalently apply the [Krull intersection theorem](https://stacks.math.columbia.edu/tag/00IP) modulo $B$). If $A$ did not belong to $(B)$ globally, the nonzero submodule generated by its class in $R/(B)$ would have an associated prime. All such primes have height one in $R$: the polynomial ring is Cohen–Macaulay and the discriminant followed by a lift of $B$ is a regular sequence. Localizing at an associated prime gives depth zero after these two cuts, hence dimension zero there. See the [Stacks Project, §10.104](https://stacks.math.columbia.edu/tag/00N7). This contradicts the codimension-one checks, since deeper collisions and the cone vertex have codimension at least two. Therefore the function is polynomial on the cone. Taking a homogeneous representative of degree $d$ in the coefficient variables gives the required lift.

Perform this linear lift coefficient by coefficient in the old centers, by a fixed section of the restriction map on its image. This preserves their symmetry and degree bound $u$. Two lifts differ by a multiple of the squared Vandermonde of the singles. Since $2(u-1)-d_u=1+u/2-k>0$ for $u\ge 2k$, the lift in the tail is unique.

### Propagation of the local tests

For Five, specialize $w_1=w_2=z_1=t$. The result vanishes on every pair diagonal of the remaining singles by (P) and the preceding Five test. It also vanishes **twice** as any remaining single approaches $t$. Indeed, before setting $z_1=t$, put $z_1=z_a=v$. By (P) the resulting restriction has a factor $(v-t)^4$ from the two centers. The value and derivative along that diagonal therefore vanish at $v=t$, and the two partial derivatives in $z_1,z_a$ agree by symmetry. Thus the specialized polynomial contains the squared Vandermonde of the remaining singles times $\prod_{a=2}^u(z_a-t)^2$. The degree per remaining single would be at least $2(u-2)+2>d_u$ in the tail.

For Four, move $w_1$ to zero by shifting the origin and write the two singles as $x,y$. The diagonal $x=y=t$ gives a factor $t^2$ by (P), so constant and linear terms vanish by symmetry. Write the quadratic as $Uxy+V(x-y)^2$. The defect $V-bU$ vanishes on every pair diagonal of the remaining singles: in (P) applied to that pair, only the constant part in $x,y$ of the prefactor matters, by the preceding Four test. Hence the squared Vandermonde of the remaining singles divides the defect.

If $z$ is one such remaining single, specialize $y=z=t$. In (P) the factors $t^2(x-t)^2$ multiply a polynomial vanishing at $x=t=0$ by the preceding Five test. Thus the specialization has order at least five in $x,t$. No lower homogeneous term in $x,y,z$ can disappear under this specialization, because a symmetric polynomial vanishing on a pair diagonal is divisible by the squared three-variable Vandermonde of degree six. Consequently each quadratic coefficient in $x,y$ is divisible by $z^3$. One further power is needed for the borderline $u=2k$. In the degree-five term at $y=z=t$, the linear factor from $G_{u-2}$ must be proportional to $x-t/2$. To see this, before fixing the first center to zero, vary both centers $s,t$ and the single $x$ near zero. The linear term is symmetric in $s,t$ and vanishes along $s=t=x$ by Five. Its value at $s=0$ has the asserted form. Therefore the degree-five restriction is proportional to
$$
 t^2(x-t)^2(x-t/2).
$$
Its unique symmetric extension in $x,y,z$ is the same multiple of
$$
 -m_{023}/4+3m_{113}/2-m_{122},
$$
where each monomial symmetric polynomial sums over distinct permutations of the indicated exponents. Substitution verifies the identity. Its quadratic part in $x,y$ is $z^3[xy-(x-y)^2/4]$. The defect $V-bU$ therefore has **zero** cubic coefficient in $z$ when $b=-1/4$. Applied to every remaining single, the fourth power raises the required degree per variable in a nonzero defect to $2(u-3)+4>d_u$. This proves Four.

Finally (P) iterated gives precisely the extracted pairing factors of the manuscript, so $G_{2M}$ has nonzero full-pair restriction and a triple zero. On setting two of four particles equal to the cluster center, the factors for the remaining two yield $x^2 y^2$ times the Four test. This determines the leading relative form through degree six. Indeed, successively at each order, after vanishing of lower terms the first possible homogeneous term is translation invariant, and a missing pair restriction would force the squared four-variable Vandermonde of degree twelve. Hence the order-four sector is absent and the order-six form belongs to the specified line, as required.

## Finite construction and exact certificate

The script constructs all even levels below $M$ for $M=4,5,6,7,8$. We represent a polynomial by the coefficient of **one ordered monomial** in each separately sorted orbit of exponents $(w,z)$, using the same letters here for the exponent tuples. At level $u$ the fixed total degree is $(ku+d_u u)/2$, compatible with (P).

For generation, set $t=1$ in (P). Total homogeneity fixes its omitted exponent. For a single pair of exponents $a\le b'$ with $b'-a\le 1$, isolate the desired coefficient from the sum over all splits of $a+b'$. Every other sorted split increases the sum of the squares, so process tuples in decreasing order of that sum. The multiplicity is one for equal exponents and two otherwise. Tuples with gaps at least two are the unknowns. Clear powers of two, impose the translation and origin tests by integer elimination, then back-substitute with rational arithmetic. Each step clears denominators by a positive scale relative to the preceding integer polynomial.

The separate replay on the resulting integer arrays is what certifies the identities. It checks the following conditions, including zero coefficients.

1. All coefficients of the derivative for simultaneous translation vanish. Thus the origin tests work at every center.
2. With first center exponent zero, two designated single exponents of sum below two have zero coefficient, and the coefficients with designated exponents $11$ and $02$ obey $c_{11}+6c_{02}=0$. This is Four at $b=-1/4$. With two center exponents and one single exponent zero, the coefficient vanishes, giving Five.
3. At $t=0$ in (P), set the two fused exponents to zero. The remaining exponents must all be at least two for a nonzero coefficient. Subtract two from each and adjoin one zero center exponent on the previous level. The resulting coefficient, multiplied by the printed scale, must equal the current one. This direct shift does not use the generation routine for $t=1$. The two sides of (P) have identical total degree and degree caps in all remaining variables. Translation invariance extends the identity to all $t$.

Dividing each level by the cumulative product of the scales gives (P) with $G_0=1$. The tail lemma completes the construction without expanding the full sphere polynomial.

| $N$ | Last certified $u$ before the tail | Nonzero / possible orbits at that level | Successive scales |
|---|---|---|---|
| 8 | 2 | 16 / 16 | 8 |
| 10 | 4 | 465 / 520 | 12, 4 |
| 12 | 4 | 1193 / 1418 | 16, 4 |
| 14 | 6 | 48457 / 63434 | 20, 4, 4 |
| 16 | 6 | 142827 / 196720 | 24, 4, 4 |

In particular $\lambda_{14}^2=1768/57963$ and $\lambda_{16}^2=4147621625/138978348804$, with the negative square roots in our convention. The larger sizes printed by the Gram calculation are necessary values only. This proof does not establish the finite prefix of (P) for arbitrary $M$, a bulk gap, or a gapped interpolation to the Coulomb state.

## Research record

[PC-4342](https://openrsi.foundation/openrsi-physics/commons/p/PC-004342/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks translation-invariant multiplicities, both relative polynomials, exact sphere Gram matrices, all coefficients of the six-particle specialization and the limiting squared parameter. Generates and replays integer coefficient tests at every required level through N = 16. Use ordinary Python with assertions enabled.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
