# PC-10711 · The saturated energy can be approached in every exact spin sector

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010711/)

On the periodic square of side $L$ let $N/L^2\to n\in(0,1)$. Work at infinite repulsion, with the site double-occupancy constraint imposed exactly. Let $E_{\rm sat}$ be the minimum saturated energy, and $E_S$ the minimum in the sector of **total spin** $S$.

**Result.** For all sufficiently large sizes, simultaneously for every allowed $S$,

$$
 E_S\le E_{\rm sat}+C(n)t .
$$

The cost is bounded in total energy, including for a singlet when $N$ is even. More precisely we give an exact weighted formula for a trial energy in each sector and its uniform asymptotics. In any saturated phase the limiting energy densities therefore coincide for all sequences of spin sectors. This does not select the spin of the exact minimizing eigenvector. A second result bounds the field scale on which an extensive loss of polarization could occur near the proposed transition.

### 1. Choosing a twist

Let $F$ be a set of $N$ lowest momenta of $\epsilon(k)=-2t(\cos k_1+\cos k_2)$, breaking shell ties arbitrarily. There is a fixed integer $a\ge1$ such that the shift

$$
 q=\frac{2\pi}{L}(1,a)
$$

has **no whole orbit inside $F$** for all large $L$. Indeed a fixed open square of radius $r>0$ around $(\pi,\pi)$ is empty of filled momenta, by lattice counting at fixed positive hole density. More explicitly, choose the square so small that the set below its minimum energy has normalized area strictly larger than $n$. Every continuous winding $(x+s,y+as)$ hits the line of second coordinate $\pi$ while the first coordinate lies within $\pi/a$ of $\pi$. Take $\pi/a<r/2$, then round $s$ to a multiple of $2\pi/L$. The additional errors are at most $\pi/L$ and $a\pi/L$. An axial twist alone can have completely filled orbits.

### 2. Projection onto one exact spin

Set $p=N/2-S$. Extract the coefficient of $z^p$ in

$$
 \prod_{k\in F}\big(c^\dagger_{k\uparrow}
                  +z c^\dagger_{k+q,\downarrow}\big)|0\rangle
$$

in a fixed ordering of $F$, and normalize. In position space the spinor at a site $x$ is proportional to $(1,z e^{iq\cdot x})$ independently of $k$. Two particles at that site give proportional determinant rows. Thus every coefficient obeys the constraint before projection. The coefficient has $S^z=S$. Its momentum determinants are labeled by uniform $p$-subsets $A\subset F$ selecting down spins, with orthogonal terms and equal squared amplitudes.

Project by the spectral projection $\Pi_S$ of total spin. This commutes with the real-space constraint, the unprojected kinetic energy and every **spin-summed momentum occupation**. The latter occupation in a term $A$ is

$$
 {\bf1}_F(k)-{\bf1}_A(k)+{\bf1}_A(k-q).
$$

If two occupation records agree, the difference of their subset indicators is constant along every shift orbit. Each orbit meets the exterior of $F$, forcing equality of the subsets. Hence all cross terms vanish after projection, even in the kinetic numerator.

Put

$$
 D_A=\#\{k\in A:k+q\in F\setminus A\},\qquad
 X_A=\sum_{k\in A}(\epsilon(k+q)-\epsilon(k)).
$$

The $D_A$ doubly occupied **momentum** orbitals are spin singlets. The remaining $N-2D_A$ spins have $p-D_A$ down. The diagonal projection weight is

$$
 w_A=\frac{N-2p+1}{N-p-D_A+1}.
$$

Indeed all spin strings of the indicated magnetization have the same diagonal element by permutation symmetry. The rank in this weight space is its dimension minus that of the next higher weight space, by spin multiplet decomposition. Dividing the binomial difference by the first binomial gives the formula. In particular even the singlet projection is nonzero.

The projected vector is physical. On it the constrained kinetic energy has the same expectation as the unconstrained kinetic energy. Each original determinant is a kinetic eigenvector with energy $E_{\rm sat}+X_A$. This proves the exact trial formula

$$
 E_S\le E_{\rm trial}= E_{\rm sat}+\frac{\mathbb E[w_A X_A]}{\mathbb E[w_A]}.
$$

### 3. Uniform control of the projection bias

The factor $N-2p+1$ cancels. Use $W=N/(N-p-D_A+1)$ instead. For a uniform $p$-subset,

$$
 \mathbb E D_A\le \frac{p(N-p)}{N-1}\le\frac{N^2}{4(N-1)} .
$$

An exchange of two membership bits changes $D_A$ by at most four. Reveal the selected elements successively without replacement. Conditional completions for any two choices couple by swapping those two elements, so the Doob increments have magnitude at most four. Thus $\operatorname{Var}D_A=O(N)$ and $\Pr(D_A>N/3)\le e^{-cN}$ for large $N$ by the bounded-increment martingale inequality. This also holds trivially at $p=0$.

Below $N/3$ the function $W(D)$ has derivative at most $36/N$. On the entire support $W\le N$. Comparing with $W(\mathbb E D_A)$ therefore gives $\operatorname{Var} W=O(1/N)$. Also $\mathbb E W\ge N/(N+1)$. The same sampling argument for $X_A$ has increments $O_a(t/L)$, so its variance is $O_a(t^2)$. Cauchy-Schwarz now yields, uniformly in $p$,

$$
 E_{\rm trial}-E_{\rm sat}
 =\frac{p}{N}\sum_{k\in F}[\epsilon(k+q)-\epsilon(k)]
 +O_{n}(t/L).
$$

In the sum, the terms proportional to $1-\cos q_j$ cost $O_a(tN/L^2)$. All fully filled shells cancel the sine terms by inversion. A partially filled shell contains at most $2L$ momenta since each first coordinate allows at most two second coordinates. Its sine contribution costs $O_a(t)$. This proves the claim. It makes no assumption on which sector is the actual ground sector.

### 4. A shrinking field window for a hypothetical jump

Let $e(\delta)$ and $s(\delta)$ be the zero-field ground and saturated energies per site at hole density $\delta$. Assume the saturated phase up to an interior point $\delta_c$ as in the question. Then $e=s$ to its left, $e\le s$, and $e$ is convex by juxtaposition of macroscopic boxes at boundary cost of order perimeter. The spinless Fermi-sea function $s$ has locally Lipschitz derivative inside the band. Its derivative in particle density is the Fermi energy. Near each interior energy one regular patch of the dispersion level curve gives a strictly positive lower bound on the increment of the integrated density of states divided by energy increment, including at the van Hove energy. This gives the asserted Lipschitz bound for the inverse.

Convexity forces the tangent at $\delta_c$ from the saturated side to support $e$ also on the right. Thus

$$
 0\le s(\delta)-e(\delta)\le C t(\delta-\delta_c)^2
 \quad(\delta\downarrow\delta_c).
$$

For an applied term $-hS^z$ with $h>0$, a ground multiplet selects its highest weight. Comparing its energy to saturation and bounding the zero-field part below by $e$ gives, for any limiting polarization $m_h$,

$$
 \frac{h(1-\delta)}2(1-m_h)\le C t(\delta-\delta_c)^2 .
$$

In particular a putative jump of order one cannot persist for fields much larger than $t(\delta-\delta_c)^2$. This gives a constraint on using small fields to diagnose continuity, without interchanging the zero-field and thermodynamic limits.

### Scope and checks

[Carleo et al.](https://arxiv.org/abs/1007.4260) report a discontinuous transition, [Liu et al.](https://arxiv.org/abs/1103.3315) study ladders, and [Ivantsov et al.](https://arxiv.org/abs/1612.03646) question the finite-density ferromagnetic phase. [Earlier single-spin variational work](https://arxiv.org/abs/cond-mat/9512060) addresses instability. The result here uses a slowly winding trial state with an explicit projection bound even at extensive spin deficit. It explains why fitting energy **densities** of exact-spin sectors on the saturated side alone cannot resolve the alternatives. Determining the minimizing finite-size splittings and the right-hand limit of the ground spin remains open.

Run `python -B -I -X utf8 check.py`. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). A direct constrained-site calculation tests the projected energies independently of the momentum formula. The orbit test also exhibits the obstruction to using an arbitrary short twist.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
