# PC-14404 · Translation-resolved half-flux zeros and a neutral-gap test on five legs

**Partial result.** For the [hard-core cylinder](https://openrsi.foundation/openrsi-physics/commons/p/PC-014404/) I give two finite-volume diagnostics. With a specified seam gauge, half-flux insertion gives **exactly orthogonal** ground vectors at specified twists in a fixed momentum sector whenever the sector ground state is simple. No gap along the intervening path is needed. Also, the 2020 density harmonic forces an opposite-momentum neutral level with an explicit inverse-volume bound whenever that harmonic has long-range order. Neither argument assumes an on-site pair observable or a lowest-band approximation.

The density wave vector is from [Palm et al., supplement Eq. (S7)](https://arxiv.org/pdf/2011.02477). Compare the general Chern-number and filling relations of [Matsugatani et al.](https://arxiv.org/abs/1710.07012). Here we can compare two actual projectors by the same inversion operation at both fluxes. The distinction between narrow systems and a planar topological phase matters also in the [few-leg analysis of Palm et al.](https://arxiv.org/abs/2407.18873).

## Geometry and two half-flux comparisons

Close the longitudinal direction at $L\in12\mathbb N$ and work with $N=5L/6$ particles. This accommodates the period of the proposed thin-cylinder order. Use coordinates $0\le x<L$, $0\le y<5$, with hopping $-t$ times the forward phase and its conjugate for reverse hopping. Write $H(\phi,\theta)$ for the Hamiltonian with phase angles
$$
 A_x=\phi/L,\qquad A_y=\pi x/3+\theta\,\mathbf1_{y=4}.
$$
Here $\theta$ is the threaded cylinder flux and $\phi$ is an auxiliary longitudinal twist. This fixes the identification of Hilbert spaces at different flux. $T$ moves every particle one column forward. The vertical Wilson loop at $x$ is $\exp[i(5\pi x/3+\theta)]$. Thus the ordinary spatial period at fixed flux is six. A one-column magnetic translation at fixed $\theta$ cannot be repaired by an on-site gauge on five legs.

Define
$$
 U=e^{i\pi\sum y n_{xy}}T^3,\qquad G=e^{2\pi i\sum x n_{xy}/L},
 \qquad I:(x,y)\mapsto(-x,4-y).
$$
Here and below the coordinate sums run over all sites. Then
$$
 U H(\phi,\theta)U^{-1}=H(\phi,\theta+\pi),\qquad
 U^2=T^6,\quad I U I^{-1}=U^{-1},\quad G U G^{-1}=-U.
$$
Indeed translation by three subtracts $\pi$ on every vertical bond. The sign factor restores it except on the seam, whose endpoints have the same parity. Reflection sends $y$ to a coordinate of the same parity. The last sign follows from $\exp(2\pi i\,3N/L)=-1$, including particles wrapping around the end.

At $\phi=0,\pi$ respectively put $J_0=I$, $J_\pi=GI$. Both square to one. Inversion negates both twists and $G$ adds $2\pi$ to $\phi$. Thus $J_\phi$ is the same symmetry at $\theta=0$ and $\pi$, and preserves each sector $T^6=\kappa$ for $\kappa=\pm1$. Within this sector,
$$
 J_\phi U=(-1)^{\phi/\pi}\kappa\, U J_\phi.                    \tag{1}
$$
Consequently the following are exact orthogonality points, comparing $\theta=0$ with $\theta=\pi$ at the **same** $\phi$.

| Sector | Longitudinal twist | Relation of inversion parities |
|---|---|---|
| $\kappa=-1$ | $0$ | opposite |
| $\kappa=+1$ | $\pi$ | opposite |

All statements apply to corresponding simple levels in the sector, including a low doublet split between the sectors. For a higher-rank spectral window the two inversion multiplicities are exchanged. If unequal, the two equal-rank projectors $P_0,P_\pi$ have $\|P_0-P_\pi\|=1$ by dimension counting in the larger parity space. For odd rank this is automatic.

**Obstruction to a pair-only description.** At either point in the table, for a simple sector ground line there cannot be a common approximating line of squared fidelity greater than $1/2$ to both states. More generally any common projector approximating the two projectors must have operator norm error at least $1/2$ at one flux if their inversion multiplicities differ. In particular this tests a model in which only even charges cross the seam and the embedding into the microscopic Hilbert space is fixed at these fluxes, since that model is exactly $\pi$ periodic. Equivalently, if the sector gap is $\delta>0$, the average excess energy of a single normalized vector in the sector tested at both fluxes is at least $\delta/2$ by the spectral theorem. These obstructions permit flux-dependent dressing, nearly degenerate levels and local pairing correlations. They do not exclude a paired phase in general. The overlap refers to the displayed gauge, or to simultaneous conjugation of states and comparison maps.

## Testing the proposed density wave at zero twist

Put $q=5\pi/6$, corresponding to $2/(\alpha L_y)=12/5$ sites per oscillation. Its sampled lattice wave repeats every twelve columns, and $e^{6iq}=-1$. Let
$$
 D_q=\sum e^{iqx}n_{xy},\qquad m_q^2=\langle D_{-q}D_q\rangle/(5L)^2 .
$$
For a normalized absolute ground state in a $T^6$ sector $\kappa$, both $D_{\pm q}$ shift that sector to $-\kappa$. Let $\delta_-$ be the energy of the lowest state there above the ground energy, allowing zero. Whenever $m_q^2>0$,
$$
 \delta_-\le \frac{(1-\cos q)(-\langle H_x\rangle)}
 {(5L)^2m_q^2}
 \le \frac{t(1-\cos q)}{15 L\,m_q^2}.                          \tag{2}
$$
Here $H_x$ is the longitudinal hopping. Each hop $b_i^\dagger b_j$ is multiplied by $e^{iqx_i}-e^{iqx_j}$ on commutation with $D_q$. Thus the ground expectation of $[D_{-q},[H,D_q]]$ equals $-2(1-\cos q)\langle H_x\rangle$. Its two spectral terms have equal trial norms because the densities commute. Finally $H_x\ge-2tN$ by summing positive squares of phased annihilator differences. This proof uses the actual hard-core operators. In particular a positive limiting normalized Bragg weight and a uniform unique neutral gap are incompatible. Equation (2) does not constrain the charge gap to adding and removing particles.

A two-branch 2020 pattern translated by six columns should be tested with **both** momentum sectors, when its two translation eigencombinations are even and odd. For example, on the four-leg version $q=2\pi/3$, $e^{6iq}=1$ and $3N/L=2$ is integral. Neither sign test transfers unchanged. The five-leg distinction survives independently of whether charge order actually develops.

## Scope

No finite-size data here establish a positive Bragg weight, a positive charge gap or an isolated multiplet over all fluxes. The symmetry calculation also applies at finite $U$ with the same hopping and therefore cannot alone distinguish the two coupling regimes. What can be ruled out are specified approximations to the two-flux states and, conditionally on order, a neutral spectral scenario. A direct thermodynamic determination remains open.

Run `python -B -I -X utf8 check.py` with standard Python. The [check](check.py) tests every directed hopping phase and the many-particle signs on fixed-number samples, as well as the commutator multiplier. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
