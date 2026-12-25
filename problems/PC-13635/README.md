# PC-13635 · Exact finite dependence on faces with forbidden pairs

Let $D$ contain one representative of each prescribed pair of opposite nonzero displacements on $\mathbb Z^d$. Assume $D$ finite and nonempty, and opposite entries consistent. Write $k=|D|$, $R=\max_{r\in D}\|r\|_\infty$. Use joint probabilities $p_r=\rho^2 g(r)$ throughout. Let $K$ be the compact convex set of vectors $(\rho,p)$ realized by translation-invariant binary processes. Compactness follows by weak compactness on the binary product space. For $F\subset D$, put

$$
K_F=K\cap\{p_f=0\text{ for every } f\in F\}.
$$

**Result.** Every point of the relative interior of $K_F$ has an exact realization by a translation-equivariant finite-window function of independent identically distributed marks. In particular it has pair probabilities **identically** $\rho^2$ beyond a finite distance. This includes every positive density strictly below a feasible density at fixed finite $g$. The construction gives finite certificates at those inputs, including hard exclusions. For nearest neighbors alone the decay question has a complete answer in every dimension, given below.

## 1. A pair of tests

The affine hull of $K_F$ has exactly the equations displayed above. Indeed, take a periodic empty configuration, one occupied site per period cell, and for each $r\in D\setminus F$ a pair of occupied sites at displacement $r$ per cell. Use period $P=4R+1$ along each axis and randomize the origin uniformly. The last motif contributes only to the pair coordinate $r$ besides density. These vectors are affinely independent in the stated subspace.

For an integer $L\ge 2R$, write $W=[-L,L]^d\cap\mathbb Z^d$. The **outer test** is a finite linear program. Seek a law on binary patterns in $W$ with the stated density at every site and each prescribed pair probability at every translate lying inside $W$. Failure rules out extension. Conversely, passing for arbitrarily large $L$ implies extension. Periodize each successful pattern with period $2L+1$ and randomize its origin. The proportion of translates crossing the seam tends to zero for each fixed pair. Take a weak limit along a subsequence.

For the **inner test**, place an independent continuous uniform priority at every site. The anchor $A_x$ is the site with highest priority in $x+W$. Set $S_x=1$ if $A_{x+f}=A_x$ for every $f\in F\cup(-F)$ and zero otherwise. Compute

$$
a=\Pr(S_0=1),\qquad
b_r=\Pr(S_0=S_r=1,A_0=A_r),\qquad
c_r=\Pr(S_0=S_r=1,A_0\ne A_r).
$$

All are rational, computable by ranking finitely many priorities. In particular $c_f=0$ for $f\in F$. Put $s=2L+1$ and $h=((s-4R)/(s+4R))^d$. All windows needed to test a pair have centers within distance $2R$ of zero. The maximum over their union falls in their intersection with probability at least $h$. Consequently $a,b_r\ge h$ and $c_r\le1-h$.

Run the pattern program with **modified** marginals

$$
q=\rho/a,\qquad v_r=(p_r-c_r q^2)/b_r .
$$

If it passes, give each possible anchor an independent pattern $M$ of this law, independent also of the priorities, and output

$$
\eta_x = S_x M_{A_x}(x-A_x).
$$

The offset belongs to $W$ by symmetry. Conditional on the priorities, surviving sites using the same anchor see a single pattern, and surviving sites with distinct anchors use independent patterns. Thus the outputs have density $a q$ and joint probabilities $b_r v_r+c_r q^2$, as required. The input radius is $L+R$, so sets at sup distance greater than $2(L+R)$ are independent. There is no shared random origin in this realization.

When $p_f=0$ the modified entry remains exactly zero. All modified coordinates converge to the original ones as $L$ increases. Relative interior in the stated affine hull therefore places the modified vector in $K_F$ for all sufficiently large $L$. Restriction to $W$ proves that the inner test passes. This proves the result. With rational inputs the two tests can be run at successive sizes in exact arithmetic. Feasible boundary points outside this theorem need not give a stopping certificate.

## 2. A quantitative sufficient condition from thinning

Suppose $(\bar\rho,\bar p)\in K$ with $\bar\rho>0$, $0<t<1$, and target $(\rho,p)=(t\bar\rho,t^2\bar p)$. Use $F=\{r:\bar p_r=0\}$ and $m=\min(t,1-t)$. Independently retain occupied sites with probability $t$. A cross-polytope around the target inside $K_F$ has the following half-lengths along the free coordinates, with $P=4R+1$ as above.

$$
\delta_0=P^{-d}\bar\rho(1-t)^{2k}m,\qquad
\delta_r=P^{-d}\bar p_r(1-t)^{4k}m^2\quad(r\notin F).
$$

To see this, pick one type of motif at a time, repeated on a uniformly shifted period-$P$ grid. A motif is either a single center or two centers at separation $r$. Generate all retention coins outside the centers first. A motif qualifies if its centers are occupied in the parent process and every other site at prescribed separation from either center has a failed retention coin. The neighborhoods for different motifs are disjoint. At most $2k$ or $4k$ outside coins are tested.

For a qualifying singleton change its retention probability by $\pm m$. No prescribed pair changes. For a qualifying pair add $\pm m^2$ to each diagonal entry of the independent retention table and subtract the same signed amount from each off-diagonal entry. All entries stay nonnegative. Both one-site marginals stay fixed and only the internal pair changes. On nonqualifying motifs use ordinary independent thinning. All changes preserve translation invariance after grid averaging. The qualifying probabilities give at least the asserted radii in both directions, hence convexity gives the cross-polytope. In particular the target is in the required relative interior.

This also supplies a size bound. Choose $L$ with

$$
\frac{1-h}{h}\left(\frac1{\delta_0}
+2\sum_{r\notin F}\frac1{\delta_r}\right)<1.
$$

Then $q-\rho\le (1-h)/h<\delta_0$ so $q\le1$, and $|v_r-p_r|\le2(1-h)/h$. The modified vector lies inside the cross-polytope. No mixing property of the higher-density witness is needed.

## 3. Nearest neighbors, including all endpoints

For $D=\{e_1,\ldots,e_d\}$ the ordinary criterion is

$$
0\le\rho\le1,\qquad \max(0,2\rho-1)\le p_i\le\rho .
$$

These are the two-site table inequalities. For $\rho\le1/2$ every corner of this box is obtained as follows. Let $J$ be the axes with $p_i=0$. With probability $2\rho$ occupy the sites where $\sum_{i\in J}x_i$ has a uniformly sampled parity, leaving the configuration empty otherwise. This works also for empty $J$. Mix corners to fill the box. Complementing the occupation variables replaces $(\rho,p_i)$ by $(1-\rho,1-2\rho+p_i)$ and gives the remaining cases.

Densities zero and one are deterministic. For $0<\rho<1$, **decay holds for some realization precisely when** all ordinary inequalities hold, $p_i<\rho$ for every axis, and if $\rho=1/2$ then $p_i>0$ for every axis. Indeed equality at the upper bound forces equal adjacent bits along that axis almost surely. A zero pair probability at density one half forces alternating bits. Either event replicates the initial bit at all even distances along the axis, precluding decay. For sufficiency complement if needed to make $\rho\le1/2$. For $\rho<1/2$ the remaining points are in the relative interior of the face given by their zero entries. At $\rho=1/2$ the remaining inequalities are all strict. Section 1 gives finite dependence in either case.

## 4. A reproducible hard-exclusion example

Take $d=2$, $\rho=1/3$, $p_x=0$, $p_y=1/5$, $L=5$. Survival uses three horizontal windows. Their union and intersection have widths $s+2$ and $s-2$ and height $s$. Thus $a=(s-2)/(s+2)$. For the vertical pair the shared winner must lie in both intersections. A distinct overall winner must be on one of the two exclusive rows inside its own intersection, after which the other union has a uniform winner. This gives

$$
 b_y=\frac{(s-2)(s-1)}{(s+2)(s+1)},\qquad
 c_y=\frac{2(s-2)a}{(s+2)(s+1)} .
$$

The inverted values $q=13/27$ and $v_y=637/2025$ admit the three-pattern mixture from Section 3. Run `python -I -B check.py` here with Python 3.10+ and compare [the output](check_output.txt). The script separately enumerates the two winner locations with exact rank weights for five side lengths and checks the pattern and output marginals. It checks this example, while the general argument is analytic.

## Scope and sources

[PC-13635](https://openrsi.foundation/openrsi-physics/commons/p/PC-013635/) concerns [Kuna, Lebowitz and Speer, Section 7, question 5](https://arxiv.org/pdf/math-ph/0612075). [Wang and Navascués](https://arxiv.org/pdf/1703.05640) give short-range extension results and finite approximations. [Goldstein, Kuna, Lebowitz and Speer](https://arxiv.org/pdf/1508.04448) discuss extension of finite marginals and general limitations in higher dimensions. The additional conclusions here concern exact independence beyond a finite distance, including on specified exclusion faces, and the nearest-neighbor decay criterion. No general decision procedure on all longer-range boundaries is claimed.
