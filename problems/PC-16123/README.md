# A three-moment test of the easy-axis spin-transfer law on a 46-qubit data set

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-16123](https://openrsi.foundation/openrsi-physics/commons/p/PC-016123/) · Partial result · Secondary analysis of published data

## What the existing window can tell us

I tested the finite-bias, half-normal domain-wall mixture of [Gopalakrishnan et al.](https://arxiv.org/pdf/2203.09526), as given in [the GHD perspective, Eq. (8)](https://arxiv.org/pdf/2311.03438) against the easy-axis series in [Rosenberg and Andersen's archive](https://zenodo.org/records/10957534). Even if the wall diffusion constant, bias and transfer calibration are allowed to vary with time, **no member of this family reproduces the first three moments together at any experimental cycle from 4 through 23**. The same obstruction occurs at cycles 4 through 18 of the archived statevector simulation. The statement holds in the deterministic uncertainty boxes below. It refers to using the displayed continuous law at those finite times.

At cycle 23 the measured third central moment is 2.681. Fitting just the measured mean and variance requires 12.128. Even allowing independent centered symmetric additive noise, matching these three moments anywhere in the cycle-23 box would require assigning more than 41% of the variance to the noise. A common conditional variance coefficient across cycles 4 and 22 is impossible even with arbitrary such noise. The experimental error mechanism need not be additive or symmetric.

These checks quantify the distance from the proposed crossover description. They leave the late-time question open. The device implements a finite Floquet circuit and uses postselection, and there is no implication that the asymptotic law must already apply at these depths. I have no new measurements at zero bias or on longer chains.

## 1. Eliminate the shape and scale parameters

Write $A=\mathbb E Q>0$, $V=\operatorname{Var} Q$ and $K=\mathbb E[(Q-A)^3]$. Take independent standard normals $Z,G$ and let $Y=\sqrt{\pi/2}|Z|$. Then $\mathbb E Y=1$, $\operatorname{Var}Y=c=\pi/2-1$ and the third cumulant of $Y$ is $d=2-\pi/2$. In fact the second and third raw moments are $\pi/2$ and $\pi$. The proposed spin-transfer variable, with sign chosen for positive mean, has the form

$$
 Q_0=A Y+\sqrt{b A Y}\,G,\qquad b\ge0 .
$$

For conditional mean $m|X|$ and conditional variance $(1-m^2)|X|$ with centered Gaussian $X$, one has $A=m\mathbb E|X|$ and $b=(1-m^2)/m$. A change of transfer units rescales both $A$ and $b$. I allow arbitrary $A>0,b\ge0$, avoiding any need to identify the physical clock from a Floquet step. At zero bias this parameterization by a positive mean is singular and the tests below are inapplicable.

Expansion conditional on $Y$ gives

$$
 V_0=cA^2+bA,\qquad K_0=dA^3+3cbA^2 .
$$

Hence the exact criterion for matching the first three moments of the signal alone is

$$
 V\ge cA^2,\qquad K=F(A,V):=3cAV+(d-3c^2)A^3 . \tag{1}
$$

Necessity is immediate, and $b=(V-cA^2)/A$ proves sufficiency for these moments. For a dimensionless version divide by $V^{3/2}$ and use $A/\sqrt V$. The criterion tests the conditional law and mixing distribution jointly. It requires neither a fit to a power of time nor an independent measurement of the diffusion constant.

## 2. Sharp sensitivity to an independent symmetric contaminant

Suppose $Q=Q_0+E$ where $E$ is independent, has mean and third cumulant zero and finite third absolute moment. Symmetry about zero is sufficient. It follows that $K=K_0$ and $V=V_0+\operatorname{Var} E$. The exact three-moment criterion now reads

$$
 dA^3\le K\le F(A,V).
$$

Indeed these inequalities give $b\ge0$ and $V_0\le V$ in the inversion

$$
 b=\frac{K/A^2-dA}{3c},\qquad
 V_0=H A^2+\frac{K}{3c A},\qquad H=c-\frac{d}{3c}>0. \tag{2}
$$

One can take a Gaussian with the residual variance for $E$. These are moment statements only. They do not identify a microscopic source of the residual.

Consider a box $\ell\le A\le h$, $u\le V\le v$, $k\le K\le U$ with $\ell,u>0$ and $U\ge0$. For a signal-only fit the smallest possible right-hand side of (1), even dropping the variance constraint, is

$$
 \min\{F(\ell,u),F(h,u)\}.
$$

This follows from monotonicity in $V$ and concavity in $A$ because $d-3c^2<0$. With the contaminant, every feasible fit must satisfy

$$
 \frac{\operatorname{Var} E}{V}
 \ge 1-\frac1u\max_{a\in\{\ell,h\}}
       \left(Ha^2+\frac{U}{3ca}\right). \tag{3}
$$

Here the maximand is convex for positive $a$. This bound can be conservative since the endpoint combination need not be feasible. Finally any common $b$ across different times must lie in the intersection of their intervals

$$
 \left[\frac{\max(0,k)/h^2-dh}{3c},
       \frac{U/\ell^2-d\ell}{3c}\right]\cap[0,\infty).
$$

These intervals only use mean and third moment. They tolerate a different independent symmetric error distribution at each time.

## 3. Data and calculation

The [experiment](https://arxiv.org/pdf/2306.09333) measures twice the net number of excitations transferred through the central cut. The easy-axis run uses 46 qubits, imbalance parameter $\mu=0.5$ (polarization magnitude $\tanh\mu$), and fSim angles $\theta=0.17\pi$, $\phi=0.60\pi$. See especially the measurement definition and supplement on postselection, amplitude damping and readout. The source data are Eliott Rosenberg and Trond I. Andersen, *Dynamics of magnetization at infinite temperature in a Heisenberg spin chain*, [Zenodo v2, 4 April 2024](https://zenodo.org/records/10957534), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I selected the following columns and rows, repacked them in [check.py](check.py), and computed the derived quantities below. The source authors have not reviewed this analysis.

* Experiment. From `Delta_greater_than_1_mu=0.5.pickle`, use entries 1 through 23 after the zero at entry 0 of the 24-element mean array. Use the 6 by 24 central moment array, rows 2 and 3 (zero-based), with the corresponding uncertainty arrays. The separately stored skewness and kurtosis vectors have length 41. I do not assume a pointwise alignment of those vectors with the 24-element series.
* Simulation control. From `numerical_simulation_results.zip`, use `theta0.5340707511102649_phi1.8849555921538759/mu0.5.pickle`. Use all 18 entries of the mean, variance and skewness arrays and their uncertainty fields. Label them starting at cycle 1, consistent with the first mean $2\sin^2\theta\tanh\mu$. Reconstruct $K$ as skewness times variance to the power $3/2$. This uses the simulation's reported summary values, which may separately have estimation error.

Each input box uses the reported value plus or minus **three times its own archived uncertainty**. For simulation $K$ take the interval product of the skewness box and the positive variance box raised to $3/2$. The tests allow all combinations inside the boxes. These are sensitivity checks, with no claim of a confidence level, independence of errors, or coverage for experimental systematics. Cycle 4 and the later window starting at 8 are descriptive choices after inspection. The [output](check_output.txt) gives the numerical checks. Selected values follow.

| Series | Cycle | Observed $K$ | $F$ at central inputs | Box minimum of $F$ | Box upper $K$ | Lower bound (3) |
|---|---:|---:|---:|---:|---:|---:|
| Experiment | 4 | 0.819 | 1.951 | 1.404 | 1.081 | 0.215 |
| Experiment | 8 | 1.274 | 4.518 | 3.624 | 1.630 | 0.469 |
| Experiment | 18 | 2.158 | 9.497 | 8.202 | 2.699 | 0.444 |
| Experiment | 23 | 2.681 | 12.128 | 10.466 | 3.520 | 0.410 |
| Simulation | 8 | 0.324 | 2.689 | 2.585 | 0.515 | 0.680 |
| Simulation | 18 | 0.958 | 6.135 | 5.554 | 2.201 | 0.478 |

The box minimum of $F$ exceeds the upper bound on $K$ at every tested cycle from 4 onward. Among all cycles from 8 through the end, the smallest lower bound (3) is 0.41013 in the experiment and 0.47199 in the simulation, rounding down. Experimentally cycle 4 requires $b\ge0.17467$, while cycle 22 requires $b\le0.13038$ in the same units. Even though these two cycles are widely separated, that last conclusion only addresses a hypothesis of one common coefficient over a window including both.

## 4. Interpretation and reproduction

The simulation control shows why assigning the mismatch exclusively to hardware readout is unwarranted. Microscopic transfer is discrete, the domain of influence is short, and the continuum law is a scaling prediction. Even at late times a distributional limit alone would require moment control to imply convergence of the moment tests. Conversely a future pass of (1) cannot establish the whole distribution. The [equilibrium analysis](https://arxiv.org/abs/2602.24242) concerns zero mean polarization, outside this data test. The bias crossover and the late-time experimental shape remain open.

Run `python -B -I -X utf8 check.py` for the embedded series. To audit the transcription, pass one extra argument giving a directory containing the two named original files from Zenodo. The program verifies both SHA-256 digests, reads only numeric byte literals via pickletools without unpickling, and requires equality to every embedded value. The simulation member is read inside the zip. The checks use standard Python and floating point. All reported inequality gaps exceed the displayed rounding error.
