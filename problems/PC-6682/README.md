# PC-6682 · Marked-hull insertions, a shorter-arc relation and a reflection-positivity test

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006682/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I propose two insertions on critical percolation hulls with a source coupled to natural length. A single auxiliary sign field supplies the exchange subtraction. Its elimination gives an explicit integral over marks on **two** disjoint pieces of the hull parameter space. The representation is exact in the class-C percolation mapping at equal broadening. Its conformal interpretation in the continuum is conditional.

A separate consequence of the stated leading asymptotic is unconditional given that asymptotic. It rules out representing this channel by the ordinary autocorrelation of a single reflection-positive scalar, even allowing contact terms.

## 1. Lattice identity, including the removed field

Use the normalization of [Karcher, Gruzberg and Mirlin, Eqs. (8), (9), (18), (62)–(64)](https://arxiv.org/pdf/2203.12617). Let $D_{11}$ be the spin-summed density product and $D_2$ the exchange term, $z=e^{-\gamma}$, $P=D_{11}-2D_2$, and $c_0=(2\pi)^2/4$. In the mapped percolation ensemble, do the following independently conditional on the loops.

1. Put Poisson cuts of rate $\lambda=2\gamma$ per unit of oriented hull length, including on winding loops.
2. On an uncut loop set $A=B=0$. On a cut loop set $A=1$. Give each interval between successive cuts an independent sign $B=\pm1$ with equal probabilities. One cut on a cycle makes one interval. Thus $A=B^2$.
3. Sample the two fields at the specified links, using occurrences along the oriented loops to resolve multiple visits.

The identities are

$$
c_0D_{11}=\mathbb E[A_1A_2],\qquad
2c_0D_2=\mathbb E[B_1B_2],\qquad
c_0P=\mathbb E[A_1A_2-B_1B_2].
\tag{1}
$$

Indeed let $I,J$ be the two entire cycles for distinct loops, or the two complementary directed arcs joining the sites on one loop. Write $F(I)=1-e^{-\lambda |I|}$. On distinct loops the conditional expectations are $F(I)F(J)$ and zero. On a single loop they are $F(I\cup J)$ and $F(I\cup J)-F(I)F(J)$. This follows because after averaging signs the second product indicates that both points lie in the same active interval. Two arcs with at least one cut each put the sites in distinct intervals. These are precisely the separate coefficients of Eq. (63) of the paper, hence (1), with

$$
c_0P=\mathbb E_{\rm hulls}\big[F(I)F(J)\big].
\tag{2}
$$

[Karcher, Gruzberg and Mirlin, Eqs. (62) and (64)](https://arxiv.org/pdf/2203.12617) already give (2), $c_0P=\mathbb E[F(I)F(J)]$ with $F(N)=1-z^{2N}$. Their Eqs. (66), (68) and (70) give $x=5/4$ and the $r^{3/4}\gamma^{5/7}$ law.

The cancellation is exact before scale estimates. The sign is an auxiliary representation of the exchange observable, with no identification as a microscopic spin. No extra term for a noncontractible cycle arises in this argument.

## 2. Proposed continuum insertion

Assume a conformally covariant ensemble of critical percolation loops carrying natural length $\mu$ of dimension $D=7/4$, with convergence of the marked measures relevant to separated insertions. Such a choice is motivated by [Garban, Pete and Schramm](https://arxiv.org/abs/1008.1378) and [Holden, Li and Sun](https://arxiv.org/abs/1804.07286) on planar triangular-lattice percolation. Their interface results do not by themselves prove these hypotheses for a periodic network.

With a short-loop regulator, define the smeared insertions

$$
\mathcal A(f)=\sum_\ell\int_\ell f(x) A(x)\,d\mu_\ell(x),
\qquad
\mathcal B(f)=\sum_\ell\int_\ell f(x) B(x)\,d\mu_\ell(x).
$$

Take disjoint test supports and the difference of the two product expectations. Up to normalization of length and the link-to-area conversion this is the proposed correlator. In particular the mesh factor for one insertion is proportional to the natural length of one step, of order $a^D$ at mesh $a$ after the choice of normalization. Match $\lambda_{\rm lattice}$ to the continuum rate times this length. The continuum prescription assumes the regulator can be removed for separated smeared products. It assigns fields to occurrences on curves, avoiding a claim that a deterministic point lies on a continuum hull.

There is an equivalent integrated insertion. Allow a nonnegative length source $\lambda(x)$ and write $d\Lambda=\lambda\,d\mu$. After eliminating signs and all cuts except the first in each oriented piece, the pair kernel in the two natural-length integrals is

$$
\int_I d\Lambda(s)\int_J d\Lambda(t)\,
\exp\big[-\Lambda(I_{<s})-\Lambda(J_{<t})\big],
\tag{3}
$$

where $I_{<s}$ is the part traversed before $s$, starting at the sampled occurrence. The kernel is $(1-e^{-\Lambda(I)})(1-e^{-\Lambda(J)})$. In particular (3) has two integrated length insertions and the exact survival factors. Inhomogeneous sources here describe a geometric extension. Only the constant, common-width case is identified with the spectral correlator.

For a conformal change $w=f(z)$ transport $\mu$ by $d\mu'=|f'|^D d\mu$ along curves and take $\lambda'(f(z))=|f'(z)|^{-D}\lambda(z)$. Then the entire mark law and (3) are invariant. Each field as an area density transforms by $|f'|^{D-2}$ and so has weight $x_1=2-D=1/4$. This is covariance with a transformed source. Holding the same nonzero constant width in an arbitrary new coordinate chart would violate that prescription.

## 3. Relation between the shorter-arc tail and the known correlator scaling

Use lattice units, $R=r^D$, $T=\min(|I|,|J|)$, and $G=c_0P$. An advantage of (2) is that one need not postulate a precise joint density or statistical independence of the two lengths. For every ensemble,

$$
(1-e^{-1})^2\Pr(T>1/\lambda)
\ \le G\le\
\lambda\int_0^{1/\lambda}\Pr(T>t)\,dt .
\tag{4}
$$

The lower estimate retains two long pieces. The upper follows by bounding the product by $\min(1,\lambda T)$.

Here are sufficient geometric inputs for transferring a tail assumption to the correlator in the bulk regime $1\ll r\ll\lambda^{-1/D}\ll L$ on a torus of linear size $L$.

* Up to constants, for $R\lesssim t\le1/\lambda$, assume $\Pr(T>t)\asymp r^{3/4}t^{-5/7}$. This is the two-long-piece form of the hull hierarchy of [Karcher et al., Eq. (58)](https://arxiv.org/pdf/2203.12617). In that scaling argument, ordered lengths $u\ge v\gg R$ have density proportional in order to $r^{3/4}u^{-1-1/7}v^{-1-4/7}$. Integrating first in $u\ge v$ and then in $v\ge t$ gives just this power. The corresponding annular picture uses a two-leg factor from each point to scale $r$ and four legs from $r$ to $t^{1/D}$, namely $r^{-1/2}(r/t^{1/D})^{5/4}$.
* For short lengths use the one-point bounds $\Pr(\text{hull length}>t)\lesssim t^{-1/7}$ and $\Pr(\text{hull leaves a disk of radius }r/3)\lesssim r^{-1/4}$ for central links. To see why these suffice, explore separately in disjoint disks around the two links until exit or closure. At each site require exit or a completed length greater than $t$. The events are independent in the percolation model and both are necessary if $T>t$. Thus $\Pr(T>t)\lesssim (r^{-1/4}+t^{-1/7})^2\lesssim t^{-2/7}$ for $1\le t\le R$. This uses local independence only for the disk explorations.

The short part of the upper bound in (4) is $O(\lambda R^{5/7})$, smaller than $r^{3/4}\lambda^{5/7}$ by $O((\lambda R)^{2/7})$. The long part and the lower bound give

$$
G\asymp r^{3/4}\gamma^{5/7}.
$$

The input already contains the fused dimension $5/4$. There is no independent extraction of that exponent here. Indeed, for any $1/2<x<7/4$, replace the long-tail assumption by $\Pr(T>t)\asymp r^{x-1/2}t^{-4x/7}$. Then (4) gives $G\asymp r^{x-1/2}\lambda^{4x/7}$ by exactly the same integration. The short contribution relative to this scale is $O((\lambda R)^{1-4x/7})$. The useful implication is the relation between a one-length tail and the two-mark observable, including the partial converse below.

The implication is nearly reversible. Suppose the upper and lower scaling bounds on $G$ hold uniformly over a broad bulk window. The left inequality of (4) gives the upper tail bound at all intermediate $t$ by setting $\lambda=1/t$. In the right inequality split at $\eta/\lambda$ for a small fixed $\eta$. The short estimate and that upper tail make the first part at most $o(r^{3/4}\lambda^{5/7})+C\eta^{2/7}r^{3/4}\lambda^{5/7}$. Choose $\eta$ small enough to absorb this in the assumed lower bound. Monotonicity bounds the remainder by $\Pr(T>\eta/\lambda)$. This gives the matching lower tail away from window edges. The shorter length can therefore be used to compare the two observables away from the window edges.

At fixed finite torus size the $\gamma\to0$ asymptotic is instead $G\sim4\gamma^2\mathbb E[|I||J|]$ by bounded length. Small $r/L$ and $r\gamma^{4/7}$ alone do not justify uniformity of the bulk law through that finite-size limit.

## 4. One conformal interpretation excluded

Suppose the correlator were the reflection-positive autocorrelation $C(t)$ of a Hermitian reflection-even scalar measured along a Euclidean time axis, with no additional insertions. Reflection positivity at positive times $r/2,3r/2$ requires

$$
C(r) C(3r)-C(2r)^2\ge0 .
$$

For the leading power stated on the card, the determinant divided by $C(r)^2$ tends to $3^{3/4}-2^{3/2}<0$ as all three separations lie deep in the scaling window. Contact terms cannot repair this. Here the ratio limit uses the leading proportionality, stronger than the two-sided order estimates alone. This rules out that specific positive scalar interpretation. Equation (1) involves a difference of two channels and (3) is nonlocal on the loop, so the test imposes no contradiction on it. This does not decide local conformal invariance of the full class-C network or construct a microscopic reduced action.

## 5. Provenance and checks

[Tracker challenge 7647](https://github.com/OpenRSI-Foundation/physics-commons/issues/7647) flagged the original source mismatch. The [integer quantum Hall paper](https://arxiv.org/pdf/2606.21679) motivates the question about integrated insertions. I use [the class-C study](https://arxiv.org/pdf/2107.06414) for context and [the class-C mapping](https://arxiv.org/pdf/2203.12617) for all lattice coefficients and the geometric scaling inputs. The prior challenge concerns attribution and contains no marked-field construction.

Run `python -B -I -X utf8 check.py` with SciPy. The calculation enumerates mark occupations and all signs on two small geometries including nonuniform rates. It also tests the minimum-length prediction on artificial tails $\Pr(T>t)=t^{-\alpha}$ for $t\ge1$, $\alpha=5/7$, with longer length $bT$. For these tails the leading coefficient of $\lambda^\alpha$ is $\Gamma(1-\alpha)[1+b^\alpha-(1+b)^\alpha]$ by integrating the two mark factors by parts. This checks the kernel and the exponent transfer independently of a simulation of percolation universality.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
