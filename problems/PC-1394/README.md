# PC-1394 · Spin spreading and ballistic modes in supersymmetric chains

**Partial result.** A weak spin-population step in the supersymmetric $t$–$J$ chain and a weak doublon–vacancy step in the Essler–Korepin–Schoutens (EKS) chain give a signed response. We prove bounds on its spreading at fixed filling and determine the scale on which it leaves ballistic motion near a pure background. The stationary KPZ shape at generic filling remains open.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001394/) · [Sources, conventions and earlier work](sources.md) · [Dated log](log.md)

## At fixed filling

We study the static nearest-neighbor graded swap Hamiltonian $H=g\sum_xP_{x,x+1}$ in the infinite-temperature product state with specified mean populations. We take the infinite-volume and linear-response limits at fixed time before studying long times. Use the measured density $s=(E^{++}-E^{--})/2$ on two same-parity colors of equal probabilities $p>0$. The other colors have the opposite parity. The normalized gradient is
$$
       f_x(t)=\omega(s_x(t)s_0)/\chi,\qquad
       \chi=p/2,\qquad M_2(t)=\sum_x x^2 f_x(t).
$$
The proofs use the signed second moment. It is nonnegative by the continuity equation, even though the profile need not be positive. We obtain, for some $\gamma>0$, at every fixed interior filling,
$$
 cT^{3/5}\le \left(\frac1T\int_0^T M_2(t)\,dt\right)^{1/2}
                 \le CT^{1-\gamma}\quad(T\ge1).
$$
The limsup growth exponent of this width is at least $(3-\sqrt3)/2$. We prove zero spin Drude weight and a positive Drude projection of the additional occupation density. No linear admixture of a peak from that density into the measured response is possible, by a symmetry valid at every time. The estimates allow nonlinear coupling.

| Question | Review route |
| --- | --- |
| How does the step give a correlation and why does the moment grow faster than diffusion on average? | [Bilinear charge and lower bound](lower.md). Equations (7)–(11) handle the string operators by their parity. Equation (19) gives the power. |
| How can ballistic and nonballistic modes coexist? | [Energy current and the extra charge](ballistic.md) and [the spin upper bound](upper.md). The coincident positions in (U10)–(U13) recover the spin current. The opposite-parity currents end a branch of the iteration. |
| Which bounds survive changes of density? | [Filling-uniform lower estimates](uniform.md), including a lower bound at each time, and [the uniform upper estimate](uniform_upper.md), with a nonoptimal polynomial scale. |
| When does a filling dependence first appear? | [Fourth-order term for the entire profile](short.md), including derivatives in the extra population and a cut-transfer comparison. |

## Near a pure background

Set $|g|=1$. For $t$–$J$ the background is a hole and $r=2p$ is electron density. For EKS the background is **one** singly occupied color of probability $1-r$. The combined probability of the measured colors is now $r\alpha$, with fixed $0<\alpha\le1$. The EKS limit here does not describe a dense, equally populated mixture of the two singly occupied colors.

The main [time criterion](threshold.md) is a joint limit as $r\downarrow0$ and $t\to\infty$.
$$
 \begin{aligned}
    M_2(t)/t^2\to2 &\quad\Longleftrightarrow\quad rt\to0,\\
    M_2(t)/t^2\to0 &\quad\Longleftrightarrow\quad rt\to\infty.
 \end{aligned}
$$
The first and last crossings of every fixed squared-speed threshold between zero and two take place at times of order $1/r$. This is a delay in departure from ballistic spreading. It gives no estimate of when a KPZ fit should first become accurate.

At $rt\to\lambda$ finite the response tested in $x/t$ converges to a law given by a finite Poisson experiment with coherent spin scattering. Near $\lambda=0$ its second moment is
$$
        2-\frac{35G_{\rm Cat}-121/18}{3\pi^2}\lambda+O(\lambda^2).
$$
The coefficient is independent of the internal split. At the next order interference makes the coherent second moment strictly larger than under independent random exchanges with the same one-event probabilities. Changing the EKS split at fixed $r$ changes the limiting second moment first at order three in $\lambda$.

| Part of the argument | Files |
| --- | --- |
| Early motion and the loss coefficient | [Weighted free-profile approximation](dilute.md) and [two-electron force and spectral integral](collision.md). The force calculation gives an independent derivation of the coefficient for $t$–$J$. |
| Full finite-$\lambda$ limit | [Packet construction and coherent gates](kinetic.md) and [first variation of the profile](profile.md). The conditioned initial site, the order of the internal factors and the time derivatives are dealt with separately. |
| Coherence and color dependence | [Three-line interference](triangle.md) and [four-line mixture effect and two-cut formula](square.md). Equation (F7) gives an alternative description for all finite $\lambda$. |
| Why the limiting gas itself loses its ballistic spin projection | [Ordered area in the two-color gas](gas.md) and [the graded extension](graded_gas.md). A rapidity has infinite second moment. The two sweeps before (G5) bound the change of the weighted spin sum. |
| Why the result holds beyond compact intervals of $rt$ | [Subadditivity and the time criterion](threshold.md). This argument does not require interchanging an infinite-time limit with the dilute limit. |
| A separate lower bound for the limiting gas | [Two-color gas superdiffusion estimate](gas_lower.md). This concerns the gas after taking the kinetic limit and is not required for the lattice crossover. |

Equation labels are local to the linked files. Neither the moment bounds nor the collision limit determine the central scaling exponent or the asymptotic tails at fixed filling. The finite-occupancy cause of the slower convergence observed in numerical KPZ comparisons remains unresolved.

## Reproduction

Use Python 3 with NumPy and SciPy. From this directory run

```text
python check_static.py
python check_primitive.py
python check_collision.py
python check_triangle.py
python check_square.py
```

| Script | What is tested | Recorded output |
| --- | --- | --- |
| [check_static.py](check_static.py) | Short-time moments and weighted energy-current overlaps by enumerating local basis labels | [output](check_static_output.txt) |
| [check_primitive.py](check_primitive.py) | Coincident sites, projection and narrowed kernels in finite matrices of both gradings, with omission controls | [output](check_primitive_output.txt) |
| [check_collision.py](check_collision.py) | Ring and half-line comparison of the two-electron force, quadrature, gates and area conservation | [output](check_collision_output.txt) |
| [check_triangle.py](check_triangle.py) | Integer and rational lower sum proving the sign in (T1) of the three-line calculation | [output](check_triangle_output.txt) |
| [check_square.py](check_square.py) | Two to four particles, all permutations, several mixtures and the integral reduction for a finite momentum distribution | [output](check_square_output.txt) |

These tests need no network access or external data. Numerical residuals and quadratures can vary with the libraries. The three-line sign check uses only the standard library and exact arithmetic. The other finite checks do not certify the infinite-volume or long-time theorems. The Commons problem uses expert review.
