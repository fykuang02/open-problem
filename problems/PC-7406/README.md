# A speed-independent phase concentration ceiling and a crowding test for chiral swimmers

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-7406](https://openrsi.foundation/openrsi-physics/commons/p/PC-007406/).

## Observable and hypotheses

Let $\theta_i$ have intrinsic angular speed $\omega_i$, torque $b_i(t)$ and independent rotational Brownian noises of amplitude $\sqrt{2D}$ with $D>0$. Positions follow the specified constant-speed dynamics. We allow any adapted neighbor graph and any fixed intrinsic rates, including a quenched sample. For the normalized rule $|b_i|\le K$ and for the sum rule $|b_i|\le K d_i(t)$ with $d_i$ the number of neighbors. A bounded sine kernel of strength $K>0$ suffices. Write $M_N(\delta)$ for the maximum empirical fraction in a circular arc of half-width $\delta\in(0,\pi)$ at observation time zero.

## A radial coupling

Fix a candidate center $c$ and a look-back interval $[-T,0]$. Put $R_i(t)$ equal to circular distance from $c+\omega_i t$. In this frame the intrinsic rates cancel. The piecewise linear folding map into $[0,\pi]$ gives by Tanaka's formula normal reflection at both endpoints, noise $\sqrt{2D}\,dW'_i$ and drift $\pm b_i$. The noise transformation multiplies each original increment by the predictable local slope. Its vector bracket is the identity times time, since the nonsmooth set is occupied for zero time. Thus the transformed processes are independent Brownian motions by Lévy's characterization, although their sign factors may use the whole interacting history.

Drive independent reference distances $Y_i$ by these same Brownian motions from zero at time $-T$, with the same reflections and constant drift $-B$, $B\ge0$. Then

$$
 (Y_i(0)-R_i(0))_+\le \int_{-T}^0 (|b_i(t)|-B)_+dt .
$$

Indeed on the set $Y_i>R_i$ all reflecting increments of $Y_i-R_i$ are nonpositive. The difference has finite variation, so positive-part comparison gives the estimate. The reference variables are iid for each deterministic center. We do not need independence between centers.

## Averaged torques

Use $B=K$. At stationary observation, let $T$ tend to infinity at fixed $N$. The comparison diffusion converges to the unique reflecting equilibrium with density proportional to $e^{-Kr/D}$ by the zero-current equation and compact ellipticity. Write

$$
 F_B(a)=\frac{1-e^{-Ba/D}}{1-e^{-B\pi/D}},
 \qquad F_0(a)=a/\pi.
$$

Cover the circle by a net of at most $\lceil\pi/\epsilon\rceil$ centers of covering radius $\epsilon$. The binomial upper tail and union bound give for $\delta+\epsilon<\pi$ and $s>0$

$$
 \Pr\{M_N(\delta)>F_K(\delta+\epsilon)+s\}
 \le \lceil\pi/\epsilon\rceil e^{-2Ns^2}.
$$

A countable collection of widths and nets yields the simultaneous arc bound in any subsequential limit of the random empirical measures (first use open arcs and then enlarge). In particular every such limit is absolutely continuous with density at most $K/(2D(1-e^{-K\pi/D}))$ with respect to angle. Even the modulus of polarization is bounded above in the limit by

$$
 \int_0^\pi\cos r\,dF_K(r)=
 \frac{(K/D)^2}{1+(K/D)^2}\coth\frac{\pi K}{2D}.
$$

For this last assertion integrate the arc bound against $\sin r$ and optimize the center. These estimates hold for arbitrary propulsion speeds.

## Summed torques

The same comparison with $B=0$ gives a test without assuming any stationary bound on the degrees. Let $\bar d_T=(NT)^{-1}\sum_i\int_{-T}^0d_i(t)\,dt$. Use a net of radius $\delta$ and allow an extra distance $\delta$ for radial comparison error. At most $KNT\bar d_T/\delta$ indices have larger error. The independent reference positions have the folded wrapped Brownian law. Its mass up to $3\delta$ is at most

$$
 6\delta\left(\frac1{2\pi}+\frac1{2\sqrt{\pi DT}}\right)
$$

by bounding the Fourier heat sum by a Gaussian integral. Accordingly, for $0<f\le1$, $0<\delta\le\pi f/12$ and $T=144\delta^2/(\pi D f^2)$, this bound is at most $f/2$. With probability at least $1-\lceil\pi/\delta\rceil e^{-N f^2/8}$ one has

$$
 M_N(\delta)\ge f \quad\Longrightarrow\quad
 \bar d_T\ge \frac{\pi D f^3}{576K\delta}.
$$

This implication needs no conditioning on degrees and holds for nonstationary preparations with at least that look-back time. If stationary mean degree is uniformly bounded, Markov's inequality and then the shrinking-width limit exclude atoms also for the summed rule. Fixed overall density for point particles alone does not imply bounded mean degree, because very dense packets are allowed. An atom is a stricter observable than finite-width phase coherence or common winding frequency.

## Relation to earlier work

I found no earlier Physics Commons submission on this problem. I compare adapted torques with independent reflected radial processes, using a moving target to remove arbitrary intrinsic turning rates.

[Chirality disorder](https://arxiv.org/abs/2107.14106), [condensation and synchronization](https://arxiv.org/abs/2407.00458), and [binary chiral matter](https://arxiv.org/abs/2410.16984) motivate the two torque conventions. See also [Baños and Krühner on drift-controlled concentration](https://arxiv.org/abs/1408.2386) for the control perspective.

## Scope and verification

This excludes a positive atom in the heading distribution for averaged torques and gives a necessary crowding condition for summed torques. It leaves open ordinary finite-width phase ordering, the onset speed and hysteresis. The script checks the stationary envelope and the short-window wrapped heat bound. The finite computations illustrate the estimates, without simulating a phase transition. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
