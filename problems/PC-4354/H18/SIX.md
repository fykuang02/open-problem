# One saved scale sum for four external fields

This note and [SHELLS.md](SHELLS.md) use **Part I** of
[Xinyi Bai, H18 v6, fixed manuscript](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md)
(abbreviated B). We use its intermediate results as cited inputs.
We do not invoke its Part II. Our application only needs to save
**one** logarithm at orders three and higher. The new geometric
estimate below is for a particular sum over two quartic vertices.
A uniform extra power for the refinement of each fixed coarse tuple
would contradict B, Proposition 6.7.

## 1. Precise input and conclusion

Use the scales $h_\beta\le j\le0$, $\gamma=2^{400}$, and the running
curves of B §§3,5,8 on $I=[-0.30,-0.18]$, $e_0=0.01$. Use the
sector representatives, tree contractions and pruned trees of B
§§7.1–7.3. In this note the norm on a position-space kernel is its
total variation after removing one translation, i.e. decay parameter
zero. At scale $j$ an ordinary leg has angular sectors of spacing
comparable with $\gamma^{j/2}$ on a centrally symmetric oval with
uniform upper and lower curvature bounds. The radial thickness
is $O(\gamma^j)$. Refining sends a fine angle to a coarse sector
covering it, with at most $(\gamma^{(h-j)/2})$ children from $h$ to
$j<h$. A pinned leg is a singleton carrying one prescribed momentum
and frequency. We allow **up to four distinct labeled pins** of either
spin and sign and arbitrary momenta. They are never contracted.
There may be fewer pins and several of their momenta can coincide.

Use only quartic endpoints bounded in the supremum sector norm by
$A U$, and ultraviolet endpoints of degree $2l\ge6$ bounded by
$(A U)^{l-1}$. Their orders are 1 and $l-1$. No quadratic endpoint
is used in the estimate below. Pinning a slot just evaluates it
and reserves it as an external leg, retaining its coordinate when
taking the measure norm. Use only momentum-conserving tuples
at degrees up to eight. The root with four legs is an **increment**
at scale $j$, so at least one contraction occurs there. All other
internal nodes have degree at least six. Write $m$ for total endpoint
order, $N_j=1+|j|$.

**Claim.** The sum of absolute kernel bounds of these four-leg
increments at order $m\ge2$, uniformly in the external sectors,
is bounded by
$$
             (C A U)^m N_j^{\max(0,m-3)} .                 \tag{1}
$$
Here and below constants are independent of the pins and of
$U,T,j$. For the physical application these estimates are used
in infinite spatial volume. For mere convergence with more general
endpoints the proof of B Theorem 7.5(1) with the singleton
extension below suffices.

We spell out where the counting changes. For a nonnegative array of
sector bounds write $(F)$ for the maximum over any $F$ fixed legs and
their sector values of the sum over all remaining sectors. A singleton
can be one of the fixed legs. At a quartic endpoint $(3)$ costs a
constant by momentum conservation. For $(1)$ the bound is
$C\gamma^{-j/2}$. With no pins use B Lemma 6.5(1), and with the only
pin fixed use Lemma 6.5(2). If at least one unfixed leg is pinned,
there are at most two unfixed ordinary legs. Choose all but the last
ordinary leg freely. The last lies within $O(\gamma^{j/2})$ of a
prescribed momentum up to finitely many translates and has $O(1)$
choices. With no such leg the cost is one. This argument also works
when the sole ordinary leg is fixed. At degree six or eight the same
last-leg argument gives the refinement bound of B Lemma 6.3 with
any fixed shifts, including when only one ordinary leg occurs.
If there are no free ordinary legs the cost is again one. At higher
degrees the trivial fiber bound suffices. Thus the elementary endpoint
and refinement bounds of B Lemma 7.4 apply to these pins. For a
quadratic endpoint used only in the convergence argument, one fixed
leg gives at most a bounded number of choices for the other as well.
A label assigned to one of four pins throughout a tree is inherited
along its path. Choosing these labels at the endpoints costs at most
an exponential in the total order, since the sum of endpoint
degrees is at most four times that order. The determinant and the
tree line bounds of B Lemma 5.3 are unchanged.

## 2. The special six-leg tree

Two quartic endpoints at scale $h>j$ are joined by one tree line.
No loop occurs at this node. Put $\Delta=\gamma^{h/2}$ and
$\delta=\gamma^{j/2}$. Fix one of the six fine external sectors.
Sum over the other five fine labels and the common coarse sector
of the tree line, imposing both coarse vertex filters and the
six-point fine filter. We claim a bound
$$
 C\Delta^{-2}(\Delta/\delta)^4
       [\Delta^{1/4}+(\delta/\Delta)^{1/4}] .              \tag{2}
$$
Without the square bracket this follows from the two successive
quartic $(1)$ counts at scale $h$ and the last-leg refinement.
If a pin occurs among the five free legs the refinement costs at
most $(\Delta/\delta)^3$, sufficient for (2). Hence all five are
ordinary. Set $r=\max(\Delta^{1/4},(\delta/\Delta)^{1/4})$.
We may take $r$ smaller than any fixed positive constant, using the
crude estimate otherwise.

For a fine tuple with some two free angles at distance at least $r$
modulo $\pi$, fix the other three refinements. Including the fixed
fine leg, their signed sum is specified up to $O(\delta)$.
Absorb leg signs by central symmetry. For each of a bounded number
of reciprocal translations, B Lemma 6.1(2) on the fine oval gives
at most two angular balls of radius $C\delta/r$ for the pair,
hence at most $C/r^2$ choices. The hypothesis $\delta\ll r^2$ holds
for small $r$. Relative to the crude refinement this costs at most
$C\delta/(\Delta r^2)\le Cr^2$. The choice of pair costs at most ten.

For the remaining tuples all five free angles are within $O(r)$
of one direction modulo $\pi$. Their signed sum on the fine oval is
within $O(r)$ of $m_0 b$ where $b$ is on the oval and
$m_0\in\{\pm1,\pm3,\pm5\}$. The fixed fine leg is known up to
$O(\delta)$ or exactly. Thus $b$ and its negative belong to a
bounded number of arcs of length $O(r)$, independent of the
coarse labels. Here we used the nonzero odd multiplier, bounded
reciprocal translations and a uniformly Lipschitz inverse angle
on the annulus. All five coarse directions therefore lie in the
same specified $O(r)$ neighborhoods modulo $\pi$. This uses
only angular inclusion. Now count **coarse** labels in those
neighborhoods before applying the crude refinement.

Call the vertex with the fixed leg the first vertex. On the
second one, reflect the three free directions to the common
neighborhood and incorporate all reflections into signs.

* If the three resulting signs are mixed, first count the first
  vertex by $C/\Delta$. For each resulting tree sector the second
  vertex costs at most $Cr/\Delta$. Here are details of the
  local restriction in B Lemma 6.4(2). The tree momentum is close
  to $\pm b_h$ modulo a reciprocal vector for a coarse oval point
  $b_h$ in that neighborhood. Since the oval is bounded away
  from the zone boundary this vector is zero after the appropriate
  sign choice. In the common tangent chart all four variables
  are within $O(r)$ of the tree-sector center. Write the convex
  graph function as $f$, $f'(0)=0$, $c\le f''\le C$, and the
  relation as $p_1+p_2=p_3+p_4$ with $x_4=O(\Delta)$ in that
  chart. Then $x_3=x_1+x_2+O(\Delta)$ and
  $|f(x_1+x_2)-f(x_1)-f(x_2)|\le
  C\Delta(|x_1|+|x_2|+\Delta)$, taking $f(0)=0$. The thickness
  contributes $O(\Delta^2)$. The left side is at least
  $c|x_1x_2|$ by double integration, so the smaller coordinate
  is $O(\Delta)$. The larger has $O(r/\Delta)$ sectors, and
  $x_3$ has boundedly many choices after these two.
* If the signs coincide, the tree momentum is close to
  $\pm3b_h$ modulo a reciprocal vector. Its direction is
  uniformly transverse to $b_h$. Indeed every point $b_h$ on
  the running ovals satisfies
  $0.08\le\cos b_{h,1}+\cos b_{h,2}\le0.16$ by the annulus
  in B §§2,5. For $n=2,4$ the cosine sum is integer on
  $(2\pi/n)\mathbb Z^2$, and it is 2-Lipschitz in the maximum
  norm. Thus $\operatorname{dist}_\infty(nb_h,2\pi\mathbb Z^2)
  \ge0.04n$. Nearly parallel or antiparallel directions on the
  same oval would give a tree point close to $\pm b_h$, contradicting
  this bound for small $r$. In the first vertex choose one free
  ordinary leg in $O(r/\Delta)$ ways. The other free leg and
  the tree sector have only $O(1)$ choices by B Lemma 6.1(2)
  with fixed transversality and uncertainty $O(\Delta)$.
  Use the unrestricted $C/\Delta$ count on the second vertex.

Both cases give $Cr\Delta^{-2}$ coarse choices. This proves (2).
In particular the use of the transverse pair and the use of the
two linked coarse vertices concern different sets of tuples.

## 3. Propagation of the saved logarithm

In B (7.6)–(7.7) use only $F=1,3$ and the merge rule in Lemma 7.2.
The dimension is $D(p,F)=(9+F-3p)/4$. The contraction at a node of
scale $h$, with $s$ children and $b$ contracted pairs, costs
$C^b\gamma^{[-(s-1)+3(b-s+1)/2]h}$ before the sector sum.
The tree deltas distribute $F=1$ as all ones and $F=3$ as one
three and the rest ones. For example take the median vertex of the
three fixed slots in the tree of children. First sum away the
branches with no fixed slot using $(1)$. For fixed labels on
the remaining incident edges use $(3)$ at the median vertex.
The branches each carrying a fixed slot can now sum over their
connecting label using $(1)$, as in B Lemma 7.2.
The dimensions then add to the parent
dimension after including the displayed contraction cost. These
steps hold for singleton legs since tree edges are ordinary.
The location of the child receiving three fixed legs has at most
$s$ choices. The product of these costs over the tree is at most
$2^{n_{\rm leaves}-1}$ since $s\le 2^{s-1}$. Also a subtree of
order $m$ has at most $2m+2$ surviving slots. This holds at every
endpoint, and merging $s$ children removes at least $2(s-1)$ slots.
In particular degree at least eight requires order at least three.
The refinement exponents after removing $\gamma^{D(p,F)j}$
are those of B (7.4), strictly summable with the same high-degree
factor $\alpha(p)$ except at $(6,1)$.

At $(6,1)$ and $m=2$, the only internal node is the one in §2.
A degree-six UV endpoint itself has no scale sum. For the internal
node the line costs $C\Delta^{-2}$, so (2) leaves exactly
$\delta^{-4}=\gamma^{D(6,1)j}$ times a summable factor,
since $\sum_{h=j+1}^0(\gamma^{h/8}+\gamma^{(j-h)/8})$ is bounded.
This is a bound on the refined kernel itself, before its parent
merges it. No loop pairing constraint has been presumed.

For all internal non-root nodes use the following powers of $N_j$
in the induction of B (7.6), also allowing UV endpoints at these
bounds.
$$
 n(6,1,m)=m-2,\qquad
 n(p,1,m)=\max(0,m-3)\ (p\ge8),\qquad
 n(p,3,m)=\max(0,m-3)\ (p\ge6).
$$
Quartic endpoints use exponent zero. For a branching node with
$m\ge3$ the children save at least three powers relative to $m$.
A child of order one saves one, every child of order at least two
saves at least two, and a sole child cannot occur in this count.
For a unary node the child has at least eight legs and order at
least three, giving the same saving. Refinement costs at most one
power at $(6,1)$, zero elsewhere. Order two at $F=3$ costs no
power. These rules establish the induction. At the four-leg root
use three fixed legs and no refinement after the merge. A unary
four-leg root may have a six-leg child, which receives $F=3$ and
already has exponent $\max(0,m-3)$. The fourth
fixed sector can always be bounded by the sum over it. Thus the
root exponent is as in (1). The remaining combinatorial sum is
exactly the exponential estimate of B Theorem 7.5(1), proof after
(7.8), using the unchanged $\alpha(p)$ and increasing the
endpoint-label constant. This proves (1).
