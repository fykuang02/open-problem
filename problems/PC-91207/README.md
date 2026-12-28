# One central potential value determines the exact sandpile square

## Result

In [Physics Commons PC-91207](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91207), let $u=u_m$ be the integer potential with zero exterior and $\Delta u=e_m$ on $Q_m=\{-m,\ldots,m-1\}^2$. Put $w_m=-u(0,0)$, $T_j=j(j+1)/2$, and $x_+=\max(x,0)$. Then for **every** $m\ge1$ the exact half-side of the largest central square of height two is

$$
 \boxed{\displaystyle k_m=m-\left\lceil
 \frac{\sqrt{1+8(w_m-T_m)}-1}{2}\right\rceil .} \tag{1}
$$

In fact there exists $p\in\{k_m+1,\ldots,m\}$ if $k_m<m$, with $p=m$ denoting no exception, such that

$$
 u(j,0)-u(0,0)-T_j=T_{(j-k_m)_+}-(j-p)_+
 \qquad(0\le j\le m). \tag{2}
$$

If $k_m=m$ take $p=m$. Thus even the entire axial trace, including the exterior endpoint, follows from one integer. The proof uses the real first defect anywhere in the square.

Let $d$ be the positive root of $2d^3+3d^2+d=2$, $a=1-d$. A consequence is the two-sided bound

$$
 \left|k_m-am\right|
 \le \frac{2}{d}+\frac{2}{dm}
 \left|w_m-\tfrac12(1+d^2)m^2\right|. \tag{3}
$$

The open bounded-displacement question is therefore **equivalent** to an $O(m)$ error in this one central potential. We do not establish that error.

## 1. Comparison and symmetries

Write $q(i,j)=T_i+T_j$, $h=u-q$, $C=h(0,0)$, $A_i=h(i,0)$, $B_i=h(i,i)$. Use this definition even on the exterior where $u=0$. Uniqueness gives all square symmetries about $(-1/2,-1/2)$. We use [Kaiser, Propositions 3.3–3.5](https://arxiv.org/html/2612.11003v1) for the following discrete order properties on this exact even wired square:

* $A_i$ is nondecreasing and $B_i$ nonincreasing on $0\le i<m$.
* $h(i,j)$ is nonincreasing in $j$ on $0\le j\le i<m$. At $i=m$ this also holds since $h=-q$.

The integer comparison principle applies to any subset of the box. A potential $f$ whose Laplacian satisfies burning there is below any integer $g$ with $\Delta g\le3$ there and $f\le g$ on the outer vertex boundary. Otherwise, on the positive maximum set $S$ of $f-g$, each edge leaving $S$ decreases $f-g$ by at least one. Then $\Delta f\le3-(4-\deg_S)<\deg_S$, violating burning. Restriction and translation preserve burning on the relevant subsets. In particular, $u$ minus any integer potential of Laplacian three cannot have a maximum strictly exceeding all boundary values.

## 2. An upper bound on axial curvature, through the last interior site

First $u<0$ throughout the box. The ordinary maximum principle gives $u\le0$ since $e_m\ge0$, and attaining zero propagates throughout, contradicting burning. Also

$$
 D(i,j)=u(i,j)-u(i,j-1)\ge0
 \qquad (-m\le i<m,\ 1\le j\le m).
$$

Indeed compare the translated potential $u(i,j-1)$ with $u(i,j)$ on the strip $1\le j<m$. At $j=0$ use reflection, on the vertical exterior use zero data, and at $j=m$ use $u<0$ inside. Integer comparison gives the assertion.

If $D(i,1)=0$, then $e_m(i,0)\le2$. Otherwise the nonnegative difference $D$ at $(i,1)$ is zero and $\Delta D(i,1)=e_m(i,1)-3\le0$. All neighboring differences must vanish and $e_m(i,1)=3$. Induction upwards would force $D(i,m)=0$, impossible. Here the seam and vertical exterior differences are zero. For $m=1$, $D(i,1)>0$ already.

At $(0,0)$ symmetry yields $\Delta h=2(A_1-C)\le1$, so $A_1=C$ by integrality and axial monotonicity for $m\ge2$. For $m=1$ the four heights agree, are at least two by burning on the whole square and equal $-2u(0,0)$, so all are two and (1)–(2) hold. Henceforth $m\ge2$. Set

$$
 c_i=A_{i+1}-2A_i+A_{i-1},\qquad 1\le i\le m-1.
$$

At the seam $e_m(i,0)=1+c_i+D(i,1)$. If $D(i,1)>0$, integrality and stability give $c_i\le1$. If $D(i,1)=0$, the stronger height bound gives the same conclusion. This includes $i=m-1$ since $A_m=-T_m$.

## 3. Identifying the onset with the height square

Let $t$ be the first $1\le i<m$ with $c_i=1$, or $m$ if absent. Before the first increase, $A_i=C$ through $i=t$ if $t<m$, by monotonicity and the upper bound. If $t=m$, we have $A_i=C$ for $i<m$ and $A_m\le C$.

Consider the set $S$ of sites of $Q_t$ where $h=C$. It contains the center. On $Q_t$ and its outer vertex boundary, $h\le C$ by transverse ordering and symmetry. At $x\in S$, let $b_x$ count its neighbors outside $Q_t$ with $h=C$. Then

$$
 e_m(x)=2+\Delta h(x)\le2-(4-\deg_S(x)-b_x).
$$

Burning forces $b_x\ge2$ somewhere. This requires a corner of $Q_t$ with $h=C$ and both exterior neighbors at the same value. Thus $B_{t-1}=C$, and diagonal monotonicity and transverse ordering give $h=C$ throughout $Q_t$. Also $h(t,t-1)=C$ forces the entire adjacent side to have value $C$, and similarly on the other sides. Consequently $k_m\ge t$, and if $t=m$ we also get $A_m=C$.

If $2\le t<m$, then $A_{t+1}=C+1$ and $h(t,1)=C$. Hence $e_m(t,0)=3$, giving $k_m=t$. For $t=1$, the only complication is that $(1,1)$ lies beyond the adjacent side. If $D(1,1)=0$ then $e_m(1,0)=2$, and $\Delta D(1,1)\ge D(0,1)=1$ since $A_1=C$. This would force $e_m(1,1)\ge3$, impossible because interchange symmetry makes that height even. Thus $D(1,1)>0$, and $e_m(1,0)=3$ also in this case. This proves $t=k_m$ for every size.

## 4. At most one skipped increment

Write $k=k_m$. For $k<i<m$ we have $A_i>C\ge B_i$ by (the first increase and) axial monotonicity. Consider

$$
 g(i,j)=h(i,j)-T_i,\qquad G_i=A_i-T_i .
$$

For any integer $s$, $g(i,j)-si$ is $u$ minus an integer polynomial of Laplacian three. Its axial trace is $G_i-si$ and the second difference of $G$ is $c_i-1\le0$.

Suppose $c_i<0$ for some $k<i<m$. The successive integer slopes $G_i-G_{i-1}$ and $G_{i+1}-G_i$ then drop by at least two. Choose an integer $s$ strictly between them. The tilted axial trace at $i$ strictly exceeds both neighbors. More generally, a flat maximum over **any** interval $[P,Q]\subseteq[k+1,m-1]$ with strictly smaller values at $P-1,Q+1$ is impossible. Indeed take the region

$$
 \{(i,j):P\le i\le Q,\ -i\le j\le i-1\}.
$$

Its top and bottom exterior neighbors on each column are diagonal or reflected diagonal, strictly below the maximum since $B_i<A_i$. The left neighbor at the sloping edge of an interior column can also be diagonal on the preceding column, again strictly below. At the two ends the exterior neighbors are bounded by the strictly smaller tilted axial values by transverse ordering, including $Q+1=m$ if necessary. The tilted maximum is attained inside on the axis, contradicting integer comparison. This excludes $c_i<0$ by the one-column case.

Thus $c_k=1$ when $k<m$ and every later $c_i$ is zero or one. If there were two successive occurrences of zero at $P<Q$ after $k$, the slopes of $G$ would drop by one at $P$, stay constant from $P$ to $Q$, and drop by one at $Q$. Subtracting that constant integer slope gives exactly the forbidden flat maximum. There is therefore at most one zero after onset.

Summing twice from $A_0=A_1=C$ proves (2), with $p$ the exceptional index or $m$. At the exterior $j=m$ the left side is $w_m-T_m$. If $n=m-k>0$, then $0\le m-p\le n-1$, so

$$
 T_{n-1}<w_m-T_m\le T_n .
$$

For $n=0$ the residual is zero. Inverting gives (1) and also $p=m-T_n+w_m-T_m$.

## 5. Error transfer and limits of the result

Equation (2) at $m$ gives $|w_m-(m^2+n^2)/2|\le m$ directly. Since $|k_m-am|=|n-dm|$, division by $n+dm\ge dm$ proves (3). Conversely,

$$
 |w_m-\tfrac12(1+d^2)m^2|\le m+\tfrac12(1+d)m|k_m-am|.
$$

This proves the equivalence and removes a square-root loss in both directions. More generally if the uniform rescaled potential error at cell centers is $E_m$, then $|k_m-am|=O(1+m E_m)$ using [Kalinin's central quadratic, equation (2)](https://hexagonmath.org/pdf/2612.01033v1). Only the center is needed, where moving from the origin to the cell center costs $1/(4m^2)$ in the continuum formula for sufficiently large $m$.

[Kaiser, §4](https://arxiv.org/html/2612.11003v1) gives convexity and excludes three consecutive equal axial increments after trace separation. [Kalinin, equations (15)–(17) and Remark 4](https://hexagonmath.org/pdf/2612.01033v1) uses a square-root transfer for the lower side. The [Zhang–Cui proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10810) and [pinned proof, §§5–6, 15–18](https://github.com/DelicateNorman/sandpile-central-square/blob/c6408a9b983a08ae8289c746f9e3cd50f07b3726/proof.md) identify the last layer given two traces and obtain $O(m^{1-\gamma/8})$ from $E_m=O(m^{-\gamma/4})$. Taking that potential bound as an input, (3) gives $O(m^{1-\gamma/4})$ with the **same** $\gamma$. The finite identities here use no continuum construction, truncation estimates or interface angle hypotheses. We have no independent proof of the cited potential rate. We do not claim priority over sources that were inaccessible, including the later HAL revision of Kalinin.

## Verification

Run `python -B -I -X utf8 check.py` for [the full-grid checks](check_output.txt). The standard-library code stabilizes six grains per site, then stabilizes six minus that result. If the two toppling counts are $a,b$, the resulting heights are $\Delta(b-a)$, so $w=a-b$. The code checks class, stability and burning directly, scans every site for $k_m$, and compares the independently computed axis and square with (1)–(2). These finite checks cover $1\le m\le32$. The problem has expert review and no official checking program.
