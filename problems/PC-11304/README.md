# PC-11304 · Entropy of independent displacements and a bound on the liquid continuation

**Partial result.** For diameter-one hard spheres write $\kappa_d$ for the unit ball volume and $x=\kappa_d\rho=2^d\varphi$. Take the thermodynamic limit at fixed dimension. For all sufficiently large $d$ there is a trial crystal with one particle per site at
$$
 y=(1+o(1))d^{5/4},\qquad
 f_d(y)/y\le B_d+o(1),\qquad
 B_d=\tfrac12d\log d-\tfrac12d\log\log d+d\log128 .
$$
Here $f_d$ is the equilibrium configurational Helmholtz free energy per volume times $\kappa_d$, in units of $k_BT$, normalized to ideal term $x(\log x-1)$. The bound is unconditional given the published mathematical inputs below. The trial measure is supported on strictly allowed configurations. Its weight is a lower bound on the partition function, **not** evidence that this crystal is typical.

It follows that a stable liquid obeying the usual second-virial chemical potential and pressure to the accuracy specified below cannot extend to scaled density $d\log d$. The new leading ceiling is one half of that scale. This still permits freezing on either side of $4.8d$.

## Why the displacement volume matters

[Charbonneau, Morse, Perkins and Zamponi, Sec. III](https://arxiv.org/pdf/2109.03063#page=3) discuss the liquid equation and a crystal cell ansatz. Their Scenario B gives freezing asymptotic to $d\log d$. Scaling out a polynomial-density packing by a factor $1+\Theta(\log d/d)$ and allowing isotropic independent balls of half the new gap costs order $d\log d$ per particle. Here a separate projection constraint is imposed for each neighbor direction. Almost all the volume of much larger balls of radius proportional to $\sqrt{\log d/d}$ survives simultaneously. This uses control of close neighbors in a particular trial array. A maximum packing fraction on its own does not give the estimate.

For context, [Jenssen, Joos and Perkins](https://arxiv.org/abs/1707.00476) give entropy bounds at a lower, order-$d$ scaled density. [Klartag](https://doi.org/10.1007/s00222-026-01412-w) gives order $d^2$ scaled lattice density in every dimension, and [Abuya, Gargava and Zhao](https://arxiv.org/abs/2606.05105) further improve the density along a subsequence. I use the **process** in Klartag's paper at a shorter time, without trying to improve the geometric packing bound.

## 1. A trial array with few nearby obstacles

The only specialized inputs here are the Siegel mean formula as used in §5 of [Klartag](https://link.springer.com/article/10.1007/s00222-026-01412-w) and the matrix process of that paper, Proposition 2.3 and Corollaries 2.4 and 3.2. I spell out the additional shell and determinant estimates together, because positive probability of a large volume alone would not suffice.

Choose a lattice $\Lambda$ of covolume $\kappa_d$ with no nonzero vector shorter than one and at most
$$
 d^{0.02}\exp(1.01j)
$$
vectors of lengths in $[e^{j/d},e^{(j+1)/d})$ for each integer $j\ge0$. Indeed take a Haar random unimodular lattice scaled by $\kappa_d^{1/d}$. The expected count inside the open unit ball, excluding zero, is one. The probability of a violation is at most $1/2$ by central symmetry. Each shell has expected count $(e-1)e^j$. The sum of Markov bounds for the shell violations is $O(d^{-0.02})$. A boundary vector of length one occurs with probability zero.

Run the cited process from $A_0=I$ to $T=12\log d/d^2$. Specifically the symmetric matrix martingale satisfies $dA_t=\pi_t(dW_t)$ for standard Brownian motion in the Frobenius inner product. The orthogonal projection removes the span of $xx^\mathsf{T}$ for lattice contacts $x^\mathsf{T}A_t x=1$ with $x\ne0$. Contacts persist, all nonzero lattice lengths in the resulting metric stay at least one, and
$$
 \mathcal G=\{\|A_T-I\|_{\rm op}\le C\sqrt{dT}\}
$$
has probability tending to one.

For integers $0\le k\le d/200$ count the nonzero vectors with $|A_T^{1/2}x|\le e^{k/d}$, writing $N_k$ for this count. On $\mathcal G$ they all had $|x|\le e^{0.01}$ initially for sufficiently large $d$. For an initial shell $j\ge k$ with $j\le0.01d$ the event requires
$$
 x^\mathsf{T}(A_T-I)x/|x|^2\le-[1-e^{-2(j-k)/d}]\le-1.97(j-k)/d .
$$
The scalar martingale on the left has quadratic variation at most $T$ by orthogonal projection. Its lower tail by the exponential martingale inequality is at most $\exp[-0.16(j-k)^2/\log d]$. Bounding the earlier shells trivially gives
$$
 E[1_{\mathcal G}N_k]\le
 C d^{0.02} e^{1.01k}\left(1+\sum_{m\ge0}
 e^{1.01m-0.16m^2/\log d}\right)
 \le d^{1.7}e^{1.01k}.
$$
Indeed completing the square costs $d^{1.01^2/0.64}$ and a factor $O(1+\sqrt{\log d})$. By Markov and a union bound, with probability tending to one
$$
 N_0\le d^{1.85},\qquad N_k\le d^3 e^{1.01k}\quad(0\le k\le d/200).
$$

To see the volume on these same samples, put $M_t=A_t-I$ and $m_d=d(d+1)/2$. Then $\operatorname{Var}(\operatorname{tr}M_T)\le dT=o(1)$. Itô's identity gives
$$
 \|M_T\|_F^2=\int_0^T\operatorname{rank}(\pi_t)\,dt+
 2\int_0^T\langle M_t,\pi_t(dW_t)\rangle_F .
$$
The second term has second moment at most $4m_d T^2=o(1)$ since $E\|M_t\|_F^2\le m_d t$. The first lies between $(m_d-N_0)T$ and $m_d T$ by persistence of contacts. Hence $\|M_T\|_F^2=6\log d+o_P(1)$. On $\mathcal G$ the remainder in the second-order log determinant is bounded by $C\|M_T\|_{\rm op}\|M_T\|_F^2=o_P(1)$. Thus $\log\det A_T=-3\log d+o_P(1)$. Select a realization in each dimension satisfying the shell bounds and this asymptotic with deterministic $o(1)$ error, possible by convergence in probability.

## 2. Independent one-particle regions

Dilate $A_T^{1/2}\Lambda$ by $e^{\log d/(4d)}$. The scaled site density is $y=d^{-1/4}(\det A_T)^{-1/2}$, as asserted. Let $R=\sqrt{\log d/d}/128$. Allow each particle the same displacement region inside the radius-$R$ ball. For every nonzero neighbor vector $v$ of length $D$ in the dilated array impose
$$
 u\cdot v/D < (D-1)/2 .
$$
Both orientations are included. Any two independently chosen allowed displacements leave their centers more than one apart by projecting on their original axis. The cells are disjoint.

A uniform point of the ball violates a given constraint with probability at most $\exp[-d(D-1)^2/(8R^2)]$. Indeed the even moments of a single coordinate on the unit sphere are $(2m-1)!!/[d(d+2)\cdots(d+2m-2)]$, by integrating the polar angle or normalizing a Gaussian vector. The ball adds a radial factor at most one. Termwise comparison of the exponential moment to a Gaussian of variance $R^2/d$ and Chernoff's inequality give the bound.

Only $D\le1+2R$ matters. In shell $j$ of the **undilated final** array, $D-1\ge (\tfrac14\log d+j)/d$. For all contributing shells $j+1\le d/200$ eventually. Thus the fraction cut away is at most
$$
 \sum_{j\ge0} d^3 e^{1.01(j+1)}
 e^{-2048(\frac14\log d+j)^2/\log d}=O(d^{-125}).
$$
This uses just the union bound for one particle. It is the resulting cell volume which is then raised to the number of particles.

Use a periodic parallelepiped consisting of many fundamental cells along each lattice axis. The interaction test includes all periodic images. In the canonical integral $(N!\kappa_d^N)^{-1}\int 1_{\rm allowed}\,dX$ the disjoint assignments contribute $N!$ equal terms, cancelling $N!$ exactly. Hence per particle the log integral is at least $d\log R+\log(1-O(d^{-125}))$. Sending the multiples to infinity first gives the bound on $f_d(y)$. Equivalently in expanding boxes one can discard cells intersecting a fixed-width boundary strip, losing only a vanishing fraction at each fixed $d$.

## 3. Equilibrium consequences

Let $P_d(\mu)$ be the pressure in matching units, with dimensionless chemical potential conjugate to $x$. Convex duality, or just the single trial density in the grand sum, gives
$$
 P_d(\mu)\ge y[\mu-B_d-o(1)].
$$
In particular every equilibrium branch at density $x$ and pressure $P$ must satisfy
$$
 \mu\le B_d+P/y+o(1).
$$
These bounds apply across first-order transitions as well. As one consequence independent of any liquid ansatz, at $\mu=B_d+\delta d\log d$ for any fixed $\delta>0$, every equilibrium density is at least $(\delta/(1/2+\delta)-o(1))y$. Indeed $P=\mu x-f_d(x)\le (\mu+1)x+1/e$ by the ideal gas bound $f_d(x)\ge x(\log x-1)$.

For comparison with the question suppose at an equilibrium liquid point $1\le x=O(d\log d)$ one has
$$
 \mu=\log x+x+O(d),\qquad P=O(d^2\log^2 d).
$$
These hold for the postulated second-virial branch, not assumed proved for the real fluid. Since $P/y=o(d)$, necessarily
$$
 x\le\tfrac12 d\log d-\tfrac12 d\log\log d+O(d).
$$
Even dropping pressure and derivative control, suppose the liquid free energy per particle is $\log x-1+x/2+o(d\log d)$ at $x$ and $(1-\eta)x$ for each fixed $0<\eta<1$, with $x\sim c d\log d$. The secant slope between those points is $(1-\eta/2)x+o(d\log d)$, which by convexity is at most the secant from $x$ to $y$, bounded by $B_d+o(d\log d)$. Thus $c\le1/2$ after $\eta\downarrow0$.

This also limits a uniform free-volume approximation. At the trial density the log free volume per particle in units of $\kappa_d$ can be at least $-B_d-o(1)$. A uniform estimate with bounded cage coefficient times a polynomial-packing dilation gap of order $\log d/d$ would miss that trial weight by an exponential factor in $d\log d$. This statement concerns the tested family, not every possible equilibrium crystal. The comparison does not prove a thermodynamic phase transition, a crystalline Gibbs state or the liquid equation of state. The ceiling constrains the freezing density only if the assumed liquid persists in equilibrium up to that point and freezing is its first departure.

## Research record

[PC-11304](https://openrsi.foundation/openrsi-physics/commons/p/PC-011304/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script checks Gaussian shell and cap estimates at five illustrative dimensions and 76 exact cap integrals. This tests deterministic inequalities only. The dimensions printed need not satisfy every asymptotic event estimate.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
