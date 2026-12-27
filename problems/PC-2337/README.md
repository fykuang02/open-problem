# PC-2337 · A sliding density wave with an exactly controlled loss of inter-ring coherence

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002337/) · [Log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## Scope

I give a solvable equilibrium construction. In an array of annular traps, a cavity harmonic orders the angle of the density maximum. A distinct collective channel transfers atoms between traps in their **uniform angular mode**. Increasing the density coupling at fixed hopping destroys inter-ring coherence while leaving a continuously translatable modulation. I prove a density plateau on the incoherent side. The positions of the rings are fixed externally. The angle within each ring is spontaneous. Thus the geometry has a sliding compact direction and a separate direction for intercluster coherence.

This is a partial answer. Orbital truncation, charging energy, a number cap, a uniform repulsive channel and collective hopping are assumptions of the model. No claim is made that a particular experiment realizes its couplings, that an axial crystal forms in a single unstructured gas, or that a plateau entails vanishing laboratory-frame transport of a sliding array.

The question is motivated by [multimode crystallization](https://arxiv.org/abs/1007.0922). For comparison see [ring cavity translation symmetry](https://arxiv.org/abs/1801.00756), [a local mean-field cavity phase diagram](https://arxiv.org/abs/1606.00912) and [the supersolid review](https://arxiv.org/abs/2502.06660). Here the thermodynamic variational reduction follows from exchange symmetry. We control the entire minimization in two intervals without relying on local stationary solutions.

## 1. Hamiltonian and results

On each of $M$ identical rings keep angular momenta $0,+1,-1$ and occupations $n_i=0,1,2,3$ in total. Write $a_{ij}$ for annihilation in mode $j$ at ring $i$, compressed to this space. Put
$$
 A=\sum_i a_{i0},\quad N=\sum_i n_i,\quad
 D=\sum_i (a_{i+}^\dagger a_{i0}+a_{i0}^\dagger a_{i-}).
$$
The last operator is the first Fourier component of the projected density. In units of the local charging energy take
$$
 H_M=\sum_i\left[K(n_{i+}+n_{i-})+\tfrac12(n_i-2)^2\right]
  -\frac{J}{M} A^\dagger A+\frac{g}{M}
  \left(\frac{N^2}{2}-\frac{D^\dagger D+DD^\dagger}{2}\right),
 \quad K=100,\qquad J=13/100 .                                      \tag{1}
$$
The density term is the sum of two attractive squares of cosine and sine quadratures with equal strengths plus a repulsion in the spatially uniform density. The latter is constant at fixed filling and must be included for the chemical-potential statement. Uniform rotation by $\varphi$ multiplies $D$ by $e^{i\varphi}$ up to the convention for the sense of rotation. No standing-wave phase is selected. The additional number symmetry rotates $A$ independently.

Take thermodynamic ground states at $N=2M$, symmetrizing over permutations of the rings. Test angular density order and shared phase coherence by the large-$M$ expectations of $D^\dagger D/M^2$ and $A^\dagger A/M^2$, respectively. Then:

1. For every fixed $g\ge40$ the density order has strictly positive liminf. For $40\le g\le41$ both orders have strictly positive liminf.
2. For $g\ge500$ the limiting canonical energy per ring is $e_*(g)=K-K^2/(8g)$. All limiting components have exactly two atoms per ring in a single angular orbital. All inter-ring one-body coherences vanish. The limiting grand-canonical density is exactly two throughout $|\mu-50|\le0.01$.
3. The energy per ring is strictly below $e_*$ in the first interval. There is at least one nonanalytic point in between or at the endpoints, with density order preserved. We do not locate all boundaries or determine the order of the transition.

## 2. Thermodynamic reduction

For a one-ring density matrix write
$$
 m=\langle n\rangle,\quad Q=\langle(n-2)^2\rangle,\quad
 X=\langle n_0\rangle,\quad b=\langle a_0\rangle,\quad
 d=\langle a_+^\dagger a_0+a_0^\dagger a_-\rangle.
$$
The energy per ring on products, up to $O(1/M)$, is
$$
 \mathcal E=K(m-X)+Q/2-J|b|^2+g(m^2/2-|d|^2).                       \tag{2}
$$
The grand minimum per ring is exactly the minimum of $\mathcal E-\mu m$ in the limit. Indeed permutation averaging preserves the energy. On every subsequence one may extract all fixed-size marginals converging to a consistent exchangeable family since the one-ring space is finite dimensional. By the [quantum de Finetti representation](https://arxiv.org/abs/quant-ph/0104088) this is a probability mixture of one-ring tensor powers. Terms with the same index in collective squares cost $O(1/M)$ per ring, so the limiting energy is the mixture average of (2), with the chemical term when present. Products give the converse. Likewise the two orders are mixture averages of $|d|^2,|b|^2$.

In the canonical problem $\langle(N/M-2)^2\rangle=0$ forces $m=2$ almost surely in this mixture. Conversely any one-ring state with $m=2$ can be used for an upper bound. First mix in an arbitrarily small amount of a number-diagonal state with positive probabilities at $1,2,3$ and mean two. Project its product onto $N=2M$ and normalize. For any fixed $k$-site observable preserving total number on those sites, each trace contribution of local total occupation $j$ is multiplied by
$$
 \frac{\Pr(S_{M-k}=2M-j)}{\Pr(S_M=2M)}\longrightarrow 1,
$$
where $S_l$ sums $l$ independent samples of the one-site number distribution. Indeed the centered characteristic function has modulus strictly below one away from zero on $[-\pi,\pi]$, and at zero it is $1-\sigma^2 t^2/2+O(|t|^3)$ with $\sigma^2>0$. Fourier inversion with $t=u/\sqrt M$ gives the same leading Gaussian integral for numerator and denominator. Apply this to all one- and two-site terms and then remove the small admixture by continuity. The canonical minimum therefore tends to the minimum of (2) with $m=2$.

Rotate to make $d$ real and nonnegative and put $s=(a_++a_-)/\sqrt2$, $c=\operatorname{Re}\langle a_0^\dagger s\rangle$. Thus $d=\sqrt2\,c$. Cauchy–Schwarz gives $\Delta=2X(m-X)-|d|^2\ge0$. Completing the square yields
$$
 \mathcal E=Km/2-K^2/(8g)+Q/2-J|b|^2
         +2g(X-m/2-K/(4g))^2+g\Delta .                              \tag{3}
$$
At $m=2$ define
$$
 z=\tfrac12+K/(8g),\qquad u^\dagger=\sqrt z\,a_0^\dagger+\sqrt{1-z}\,s^\dagger .
$$
Two atoms in this same orbital on every ring have energy per ring tending to $e_*$, with $\Delta=0$. Their angular density is proportional to $(\sqrt z+\sqrt{2(1-z)}\cos(\theta-\varphi))^2$, allowing all common phases $\varphi$. The occupation fraction of the uniform orbital decreases as the pump parameter increases.

## 3. Density order and a coherent interval

At $m=2$ any state with $d=0$ costs at least $2g-2J$ by (2). This exceeds $e_*$ for $g\ge40$: the difference at 40 is $10.99$ and its derivative is positive throughout this range. Thus every canonical minimizing component is angularly ordered.

Use a one-ring vector in the orbital $u$ with positive amplitudes at occupations $1,2,3$ of probabilities $t/2,1-t,t/2$. Here $Q=t$, $X=2z$, $\Delta=0$, and the gain relative to the incoherent benchmark is
$$
 e_*-\mathcal E=t\left[Jz\,\frac{5+2\sqrt6}{2}(1-t)-\frac12\right].  \tag{4}
$$
For $40\le g\le41$ even $t=1/100$ works. The expression is positive at the worst endpoint $41$. Every component with $b=0$ has energy at least $e_*$ by (3). Consequently each minimizer has $|b|>0$ and $|d|>0$. Compactness gives the strict liminf assertions, including for mixtures that restore rotation and particle-number symmetry.

## 4. Excluding every coherent competitor at strong coupling

For any normalized orbital $v$ let $a_v$ annihilate it. With $p_k$ the probabilities of the four occupation sectors, block Cauchy–Schwarz gives
$$
 |\langle a_v\rangle|
 \le \sqrt{p_0p_1}+\sqrt{2p_1p_2}+\sqrt{3p_2p_3}.
$$
Pair $(2\sqrt{p_0},\sqrt{p_1},\sqrt{p_3})$ with $(\sqrt{p_1}/2,\sqrt{2p_2},\sqrt{3p_2})$. Hence
$$
                    |\langle a_v\rangle|^2\le5Q.                    \tag{5}
$$
This also holds for mixed states by purification. Applying it to the hopping orbital alone is insufficient since $5J>1/2$.

Fix $g\ge500$ and $|\mu-K/2|\le1/100$. Suppose $\mathcal E-\mu m\le e_*-2\mu$. Since $|m-2|\le Q$ by integrality, (3) gives
$$
 0.49Q+2g(X-m/2-K/(4g))^2+g\Delta\le J|b|^2\le0.39 .               \tag{6}
$$
Thus $m\ge1$, $|X-m/2|\le0.07$, $X\ge0.48$ (use $K/(4g)>0$ for the last bound), and $\Delta\le0.00078$.

Put $l=c/X$, $a_v=(a_0+l s)/\sqrt{1+l^2}$ and $a_w=(s-l a_0)/\sqrt{1+l^2}$. If $a_t=(a_+-a_-)/\sqrt2$ denotes the remaining orbital, then
$$
 (1+l^2)\langle a_w^\dagger a_w\rangle+\langle a_t^\dagger a_t\rangle
   =m-X-c^2/X=\Delta/(2X).
$$
The uniform weight of $v$ thus satisfies
$$
 z'=\frac1{1+l^2}=\frac{X}{m-\Delta/(2X)}
 \le\frac{m/2+0.07}{m-0.001}<0.58 .
$$
Resolve $a_0$ in $v,w$. Apply (5) to $v$, bound the squared expectation in $w$ by its occupation, and use the weighted square inequality with weights $1.1,11$:
$$
 J|b|^2\le J\left[1.1(0.58)5Q+11\Delta/(2X)\right]
             \le0.415Q+1.50\Delta .
$$
Comparing with (6) forces $Q=\Delta=0$ and $X=m/2+K/(4g)$. There are exactly two atoms in $v$ and none in either orthogonal orbital. The state is the claimed number state up to a common angle. Its inter-ring one-body matrix elements vanish even after mixing over that angle. The argument proves the plateau in the grand variational problem and also applies at fixed $m=2$.

Finally the canonical energy is continuous as a minimum over a fixed compact set, and agrees with the real analytic $e_*$ throughout $g\ge500$. At the left endpoint of the maximal such terminal interval it cannot be real analytic, by continuation and (4). This proves the transition assertion without deciding whether the loss of coherence is continuous.

## 5. What the model distinguishes

The first density harmonic can be monitored by its squared amplitude even when its phase wanders. The uniform angular mode across the rings gives a separate interference signal. In the strong-coupling window the first remains macroscopic but the latter has no macroscopic eigenvalue, and varying the common chemical potential inside the plateau leaves the density unchanged. These are Mott-like signatures in the model. No finite-system addition gap was deduced from the thermodynamic plateau.

The proof relies on distinct channels for angular order and atom transfer. Hopping all angular modes equally would remove the small factor $z'$ in the suppression mechanism. The three-mode truncation is part of the Hamiltonian, with no assertion of a weak occupation of higher orbitals in an unrestricted deep optical potential. Establishing a controlled microscopic realization, phase stiffness in other geometries and experimental observation remain open.

Run `python -B -I -X utf8 check.py` here with Python 3. The checks cover the strict constants, the energy decomposition, and the fixed-number projection of the trial vector. The project specifies expert review.
