# PC-14054 · Triplet-sensitive initialization of a two-purity gap test for integer spins

For the [higher-spin ring](https://openrsi.foundation/openrsi-physics/commons/p/PC-014054/), take $J=1$ and $Z_n(t)=\operatorname{Tr}\exp(-t H_n)$. Set
$$
 p=P_s(n,t)=Z_{2n}(t)/Z_n(t)^2,\qquad q=P_\tau(2n,t)=Z_{2n}(2t)/Z_{2n}(t)^2 .
$$
For every integer spin $S\ge3$, any even $n\ge4$ and $t>0$, **either** of the finite tests
$$
 \min(p,q)\ge0.74,\qquad\text{or}\qquad
 \frac{Z_{2n}(2t)}{Z_n(t)^4}\ge0.61
$$
implies $\Delta_L\ge\log(20)/(32t)$ for every even $L\ge32n$. In particular the second test only needs a lower estimate at the doubled rectangle and an upper estimate at the original one. The implication is unconditional. I have no certified input satisfying it at $S=3$ or beyond. Neither the existence of one such spin nor the infinite family question is settled here.

The [spin-two manuscript](https://raw.githubusercontent.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture/060ed850fb1cf0687dbc50a6eb8571140ea6b46d/paper/spin2-en.tex) already supplies the moment bound and the width and inverse-temperature updates. [Tasaki, Appendix C.1 and Eq. (A.11)](https://haltasaki.github.io/writings/AI/OpenAI_Haldane_DT.pdf) explains the two-purity criterion for general spin, the $7/8$ and $15/16$ sufficient thresholds and the successive update form. See also [the two-purity argument, Eqs. (4)–(7)](https://arxiv.org/pdf/2611.11049). The specialization here extends the four-strand multiplicity argument to $2S$ strands in both directions, combines it with the successive updates to handle inputs $p=q=0.74$, and gives explicit all-length constants. The single-ratio test at $0.61$ is also accessible via the published simultaneous recursion, as detailed below. These numerical criteria do not establish that the inputs occur.

## An extremal inequality

This is the spin-two manuscript's moment lemma in the section on how much purity determines about higher powers. In its notation set $u=X^{-1}-1$. Then $G(a)=A_2(u,u/3)$ exactly. I recall the specialization for use below.

Suppose a probability list has a simple top entry $x$ and its largest remaining value occurs at least three times. For purity $a>1/4$ the purity after squaring and renormalizing is at least
$$
 G(a)=\frac{X^4+(1-X)^4/27}{a^2},
 \qquad X=\frac{1+\sqrt{3(4a-1)}}4 .
$$
In fact $x\ge a>1/4$ and $a-x^2\le(1-x)^2/3$ imply $x\ge X$. Let $z=a-x^2$. By Hölder the tail fourth moment is at least $z^3/(1-x)^2$. At fixed $a$ the derivative of $x^4+z^3/(1-x)^2$ is $2(x-y)(2x^2+2xy-y^2)$ with $y=z/(1-x)$. The derivative is nonnegative since $0\le y\le x$. Indeed $a\le x$ is equivalent to $y\le x$ along this interval. Evaluation at $X$ proves the bound. The endpoint $a=1$ is immediate. Equality holds on a four-entry list with three equal smaller entries. On that list the new largest weight is $X^2/a$, increasing in $X$, and the new tail is again equal. Thus $G$ increases.

## Why both directions have the required multiplicity

Here are details of the extension from four strands per site to $k=2S$. Use occupations $a=0,\ldots,k$ and the alternating sign change $(-1)^a$ on one sublattice. In the signed basis a bond is $S^z\otimes S^z-(S^+\otimes S^-+S^-\otimes S^+)/2$. Embed occupation $a$ as the normalized sum over $a$-subsets of $k$ binary strands by $V$.

I use the cited spin-two paper's minor lemma. For a real positive definite transfer $T$ preserving occupation, take an injective occupation-preserving embedding $W$. If $WT^jW^T$ is nonnegative with upper-half-plane stable symbol for every integer $j\ge1$, and the leading neutral eigenvector embeds as strictly positive on every neutral word, then its second neutral eigenvalue is bounded by the geometric mean of the leading adjacent-sector eigenvalues. The symbol is $\sum_{A,B} D_{A,B} x^A y^{B^c}$ for matrix $D$. In brief, extracting a four-variable quadratic around a pair of neutral words differing by one exchange bounds their principal minor by twice the geometric mean of the four diagonal entries at those words, their intersection and union. Cauchy–Binet lower bounds some such minor by a fixed positive constant times the product of the top two neutral eigenvalues to power $j$, since the ratio of the two embedded eigenvectors changes on a neighboring pair. Taking $j$th roots gives the stated comparison.

* For a physical gate $G_0$ of positive time, the signed heat symbol is stable. Indeed each cross-site pair of strands has symbol proportional to $(x+u)(y+v)+c(x+y)(u+v)$ with $c=(e^\tau-1)/2$, and the adjacent-strand symmetrizer has symbol $[(x+u)(y+v)+(x+v)(y+u)]/2$. Both are stable by the quadratic test in that paper. Composition extracts the product of all intermediate variables and preserves stability. Cycling adjacent symmetrizers converges to the symmetric projection by strict contraction off the common fixed space. The product formula over $k^2$ cross pairs gives the physical gate on that space. The same construction for the ring gives the hypothesis with $W=V$ on all sites. Nearest-neighbor moves connect each sector.
* For the spatial direction take $2l$ alternating checkerboard layers at time step $t/l$. Turn the signed gate by
$$
 R_{(a',k-a),(k-b',b)}=(G_0)_{a'b',ab}.
$$
Its embedded symbol permutes the four groups of variables of the original one because the complemented inputs are interchanged with outputs and binomial normalizations respect complementation. It has strictly positive entries at every allowed pair of occupations by the two-site heat expansion. Put $C|a\rangle=|k-a\rangle$. After conjugating $R$ by $I\otimes C$, its entries with double indices $(i,j),(u,v)$ are those of a Gram matrix of vectorized words in $S^z,S^+/\sqrt2,S^-/\sqrt2$ with weights $\tau^r/r!$ at length $r$. This follows by expanding the gate after conjugating its second spin by $C$. Words span the matrix units by diagonal interpolation and ladder moves, giving strict positive definiteness.
* In operator notation this Gram matrix is the Choi matrix of the exponential of $\mathcal L(X)=\sum_{\alpha=x,y,z} S^\alpha X S^\alpha$. Indeed each word contributes its single Kraus map. The map is rotation covariant, so the Gram matrix commutes with $U\otimes\overline U$ for spin rotations $U$. Undoing the complement gives the usual sum of the two longitudinal generators and the **difference** of the two raising generators. Thus products $A,B$ on alternating temporal pairs, including the reversed pairing at depth one, share a single signed SU(2) symmetry, since reversing the pair only negates the transverse generator. They are positive definite.
* The partition function at finite depth is $\operatorname{Tr}T^{n/2}$ for $T=A^{1/2}BA^{1/2}$. To see the contraction, at site $i$ after layer $j$ retain the occupation for even $i+j$ and complement it otherwise, using bonds starting at even $i+j$. Each active gate then reads as $R$ across space. One two-column period gives $AB$, similar to $T$. Each sector of $AB$ is primitive by individual reversible moves and positive diagonal. With $W=VA^{1/2}$ the positive Perron vector for $AB$ gives precisely the required embedded vector, and $WT^jW^T=V(AB)^jAV^T$. Thus the minor lemma applies without a stability assumption on the square root.

In each direction the signed symmetry is unitarily equivalent to ordinary total spin. The top neutral vector is unique and has nonzero overlap with a product of opposite-sublattice singlets, nonnegative up to a common phase in this basis. Hence it is a singlet. All multiplets have integer spin and contribute a neutral vector. This gives a unique global top. Spin reversal and the minor lemma put the second neutral eigenvalue at most at the leading weight-one eigenvalue, which itself belongs to a multiplet of dimension at least three. The largest subleading weight thus occurs at least three times. This applies to the physical heat spectrum and to every spatial checkerboard. Take the product-formula limit after applying the continuous purity inequality at finite depth.

## Propagation and all lengths

The following is the $j=2$ specialization of the spin-two manuscript's width and inverse-temperature steps, using the successive order in Tasaki's Eq. (A.11) with the triplet moment bound.

The ratio $s=p^2q$ is also $P_s(n,2t)P_\tau(n,t)^2$. Consequently $P_s(n,2t)\ge s$. Squaring the spatial list yields $p'\ge G(s)$ at the doubled pair. Similarly $P_\tau(4n,t)\ge q^2p'$, so $q'\ge G(q^2p')$. Use these replacements on lower bounds wherever the arguments exceed $1/4$. For the second criterion start with $s\ge0.61$ and $q\ge s$, using the product directly in the first step.

Five doublings give lower pairs $(0.999625601,0.999987038)$ and $(0.995652597,0.995528190)$, respectively. The [integer check](check.py) rounds the square root down using integer square root, then each output down to nine decimal places. The numerator is increasing in $X\ge1/4$. All required arguments exceed $1/4$.

**Comparison of initializations.** In the simultaneous scheme the two lower inputs are for $a=P_s(n,2t)$ and $b=P_\tau(2n,t)=q$. The update is
$$
 a'\ge G(a^2G(b)),\qquad b'\ge G(b^2G(a)).
$$
For example $P_s(n,4t)\ge a^2P_\tau(2n,2t)\ge a^2G(b)$, followed by spatial squaring. The other order gives the second bound. Hence $s\ge0.61$ initializes both entries at $0.61$ and the simultaneous scheme alone reaches above $0.99$ in five steps. In contrast $p=q=0.74$ only guarantees $a\ge0.74^3$ by the product estimate. Inserting this lower input into the simultaneous spatial step would put the argument below $1/4$ even with $G(b)=1$. The successive order retains the directly available $p'$ instead.

For a numerical refinement with exactly these same inequalities, [integer bounds](thresholds.py) and [output](thresholds_output.txt) also certify the pair threshold $0.737$ and the single-ratio threshold $0.605$, separately. At the pair threshold the successive lower pair after five steps is $(0.993665185,0.999283811)$. At the ratio threshold use the simultaneous scheme from common input $z=0.605$, iterating $z\leftarrow G(z^2G(z))$. At the fifth step $G$ of the fourth common bound also bounds $P_s(32n,32t)$ from below by squaring the spatial list at $(16n,32t)$. Thus the pair needed for interpolation is at least $(0.998535857,0.993666625)$. The same all-length argument applies. These are sufficient thresholds, with no optimality claim.

For completeness, once both defects are at most $u\le0.01$, squaring a generic list of defect $v$ gives defect at most $v^2/[2(1-v)^2]$ by summing squared products of distinct pairs. Since $1-(1-u)^3\le3u$, each of the two replacements costs at most $5u^2\le u$. After $j$ further doublings the common bound is $u_j=20^{-2^j}/5$. Set $w=32n\,2^j$, $b=32t\,2^j$. For even $w\le L\le2w$ the power-mean comparison $Z_v(b)^{1/v}\le Z_u(b)^{1/u}$ for even $v\ge u$ follows from the spatial lists. Apply it in opposite directions at $b,2b$ to get
$$
 P_\tau(L,b)\ge [P_\tau(2w,b)P_s(w,b)^2]^{L/(2w)}\ge1-3u_j .
$$
The largest physical probability is at least this purity. Hence $\exp(-b\Delta_L)\le3u_j/(1-3u_j)<20^{-2^j}$. This proves the claim for every length in the tail.

Run `python -B -I -X utf8 check.py` with SciPy and NumPy. The rational part certifies the recursion. The [spin-three gate check](check_output.txt) tests index conventions and symmetry. A separate four-site check contracts checkerboards of depth one or two in both directions for spins one through three. It is not a partition-function certificate. A parity-sensitive way to satisfy the input test is still needed.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
