# PC-14523 · A four-pulse test for several bound axial modes of a free dipolar droplet

**Partial theoretical result.** Four weak real drives on separately prepared copies give a lower bound on the energy-weighted spectral fraction in a specified frequency interval. In the stationary linear model, response at every frequency outside the interval contributes with a nonpositive sign. This includes the entire escape continuum if the interval lies below an independently determined threshold. Repeating the test in disjoint intervals can establish more than one bound frequency. I also estimate from the published calculation why distinguishing the first and third harmonics by their axial surface images alone is difficult.

There are no new experimental data here. The numerical design uses a previously calculated spectrum. Its success depends on oscillator strengths, interrogation time, stability and work measurement errors that have yet to be demonstrated for this system.

## Benchmark and relation to earlier work

I used the vector plotting coordinates in [Baillie, Wilson and Blakie, Fig. 2](https://arxiv.org/pdf/1703.07927#page=3) for a free $^{164}$Dy droplet at $N=10^5$ and $a_s=80a_0$. Their $m=0$ crosses give the following approximate targets. Here $\nu$ is frequency in cycles per second. The $^{166}$Er column uses their approximate factor 3.9 for $a_s=40a_0$. The momentum column uses $a_{dd}\simeq1.63(80a_0)$ for Dy.

| Axial cross in order | $\nu$ Dy, Hz | $\nu$ Er, Hz | $k_z$ Dy, $\mu{\rm m}^{-1}$ |
|---:|---:|---:|---:|
|1|25.2|98|0.146|
|2|54.4|212|0.234|
|3|90.6|353|0.298|
|4|132.3|516|0.373|
|5|178.4|696|0.435|
|6|228.4|891|0.506|
|7|280.8|1095|0.569|
|8|335.6|1309|0.637|

The plotted edge is about 1023 Hz for Dy. These are readings from a figure, with no implied sub-hertz physical accuracy. The plotted $k_z$ is defined from the **quasiparticle amplitude** $u(0,z)$, using $\pi/(2z_1)$ for the first positive node of an even mode and $\pi/z_1$ for an odd one. The first three inferred node positions are about 10.8, 13.4 and 5.3 micrometres. The density perturbation involves $(u-v)\psi_0$ and can be very small at those positions. A drive wavevector equal to the plotted $k_z$ has no guaranteed overlap. I would scan nearby momenta and use end-localized spatial masks as well.

The [dysprosium quench experiment](https://arxiv.org/pdf/1712.06927#page=4) measured a confined length oscillation. The [axial sum-rule study](https://arxiv.org/pdf/2303.06894) estimates the low compression frequency from a static response. The [trapped erbium Bragg experiment](https://arxiv.org/pdf/2308.00003) used an 8.3 ms pulse and reports about 47 Hz Fourier broadening, as well as momentum-dependent broadening. A [2026 sum-rule analysis](https://arxiv.org/pdf/2606.29370) derives axial and radial breathing frequencies for anisotropic harmonic traps. The protocol below asks for the spectral mass inside several prescribed frequency windows, using a different work readout and longer stationarity. I do not use the trapped spectra as evidence of free bound states.

## What must be measured

Assume a resting, stationary, stable, axially symmetric free droplet at effectively zero temperature. Work within conservative linear response with positive excitation energies and a nonnegative energy-weighted spectral measure. To identify the subthreshold response with bound single modes, assume the linear Bogoliubov–de Gennes (BdG) description. For this description the free single-atom continuum starts at $\nu_e=|\mu|/h$ for $\mu<0$. An experiment needs a separate lower confidence bound on $\nu_e$, for example from a calibrated atom-removal measurement with recoil and final-state shifts accounted for. A fitted value from the same proposed lines would be circular. Beyond BdG one must consider finite-number separation energies and additional continua or combination lines.

Let $F=\sum_a f(\mathbf r_a)$ be a real dimensionless density probe. Use cylindrical symmetry of $f$ to select $m=0$, and reflection-even and reflection-odd masks on separate copies. A perturbation $\hbar\lambda p(t)F$ has a dimensionless small strength $\lambda$ and a real envelope $p$ in inverse seconds. Define

$$
M_F=\sum_\alpha h\nu_\alpha|\langle\alpha|F|0\rangle|^2,\qquad
dP_F(\nu)=M_F^{-1}\sum_\alpha h\nu_\alpha|\langle\alpha|F|0\rangle|^2\,\delta_{\nu_\alpha}(d\nu),
$$

including continuum integrals and taking $M_F>0$. For an ordinary local external potential and position-dependent interactions, the double commutator gives $M_F=(\hbar^2/2m_{\rm at})\int n|\nabla f|^2d^3r$ because only the kinetic energy contributes. In a calculation restricted to internal coordinates, the gradient for a probe relative to the center of mass must instead subtract its instantaneous particle average before squaring and summing. A sufficiently short calibrated impulse offers a separate normalization check if its high-frequency deficit is controlled.

First-order transition amplitudes and energy conservation after switching off the drive give

$$
W[p]=\lim_{\lambda\to0}\frac{\Delta E[p]}{\lambda^2 M_F}
=\int_0^\infty |\widehat p(\nu)|^2\,dP_F(\nu),\qquad
\widehat p(\nu)=\int p(t)e^{2\pi i\nu t}\,dt. \tag{1}
$$

One route to the deposited work uses $\int \hbar\lambda\dot p(t)\langle F\rangle_t\,dt$ from a time series of matched preparations. Reverse the drive sign, average the work and check the quadratic law at several amplitudes. Count energy transferred to escaping atoms as well. A signal proportional only to surviving atom number, a fitted linewidth or the height of a density peak cannot be substituted for (1).

A free center of mass needs special care. In a localized linearized description a net impulse deposits kinetic energy, which can be included as an additional nonnegative atom of the **work** measure at zero frequency with the corresponding normalization. It follows by integrating the force, so it obeys the same multiplier $|\widehat p(0)|^2$. A balanced probe with $\int n\nabla f=0$ avoids this channel to first order. For a lab-frame plane wave the recoil frequency of the whole droplet is $\hbar q^2/(4\pi N m_{\rm at})$, only about 0.00013 Hz for $q=0.64\,\mu{\rm m}^{-1}$ and this Dy sample. A drift velocity of $10\,\mu{\rm m/s}$ gives $qv/(2\pi)\simeq1.02$ Hz, much larger. A freely evolving wave packet is not automatically stationary in a fixed optical pattern. The model requires stable registration, or an independently validated transformation to the rest frame.

## A signed bound from four positive measurements

For a target interval $I=(c-d,c+d)$ in Hz take $c>d>0$. Use the Hann pulse $H(t)=(1+\cos(2\pi t/T))/T$ for $|t|\le T/2$, zero otherwise. Its Fourier transform is

$$
\widehat H(\nu)=A(T\nu),\qquad A(u)=\frac{\sin(\pi u)}{\pi u(1-u^2)}
$$

with removable values $A(0)=1$ and $A(\pm1)=1/2$. For either envelope $G=H$ or $G=H'/(2\pi d)$ measure

$$
S(G)=W[G(t)\cos(2\pi ct)]+W[G(t)\sin(2\pi ct)].
$$

The derivative is taken **before** multiplying by the carrier. Form the signed combination

$$
L=2[S(H)-S(H'/(2\pi d))].
$$

The two quadratures cancel interference between positive and negative carrier images. Differentiation multiplies the envelope's Fourier amplitude by $-2\pi i\nu$. With $D=Td$ this yields exactly

$$
L=\int Q(\nu)\,dP_F(\nu),\quad
Q(\nu)=B(T(\nu-c))+B(T(\nu+c)),\quad
B(u)=(1-u^2/D^2)A(u)^2 .
$$

For $\nu\ge0$ the second term is always nonpositive. The first is nonpositive outside $I$ and at most one everywhere, since $H$ is nonnegative with unit integral. Therefore

$$
P_F(I)\ge L,\qquad P_F(I)\ge\max(0,\widehat L-\xi)
\quad\text{if }|\widehat L-L|\le\xi . \tag{2}
$$

This inequality does not assume a spectral line shape, smooth background, rotating-wave approximation or a continuum cutoff in the calculation of work. At the design value $D=1.35$, an ordinary Hann factor alone is still about 0.065 at the boundary. The sign in (2) prevents such leakage producing a positive bound. The test is sufficient. A nonpositive result is inconclusive.

If the spectrum below the edge consists only of discrete modes, a positive bound for each of several disjoint intervals with $c+d<\nu_e$ proves at least that many distinct contributing frequencies. It cannot establish that a given interval contains only one line. Use simultaneous errors across the selected intervals and all searched probes. For a moving or decaying droplet the premises of (1) must first be checked.

## Sensitivity at the benchmark

For $D>1$ the negative part of each $B$ is bounded by

$$
\beta=\frac{z_*/D^2-1}{\pi^2 z_*(z_*-1)^2},\qquad
z_*=\frac{3D^2+\sqrt{9D^4-8D^2}}4 .
$$

This maximizes $(z/D^2-1)/[\pi^2 z(z-1)^2]$ for $z=u^2\ge D^2$, using $|\sin(\pi u)|\le1$. Thus $Q\ge-2\beta$. For $|\nu-c|\le\delta<d$, use the second moment of the Hann envelope and $\cos y\ge1-y^2/2$ to get

$$
Q\ge A_*-\beta,\qquad
A_*=(1-\delta^2/d^2)\big[1-(\pi^2/6-1)(T\delta)^2\big]_+^2.
$$

If a fraction $s$ of the energy-weighted sum lies in this core then $L\ge s(A_*+\beta)-2\beta$. To guarantee a strictly positive measured lower bound even for an adverse error $\xi$, it suffices that

$$
s>\frac{2\beta+2\xi}{A_*+\beta}. \tag{3}
$$

Here $D=1.35$ gives $2\beta<0.01370$. For a design error $\xi=0.02$ and a core half-width $\delta=2$ Hz on Dy, candidate settings are as follows. The Er design multiplies $c,d,\delta$ by 3.9 and divides $T$ by 3.9.

| Cross | Dy center $c$ in Hz | Dy half-width $d$ in Hz | Dy $T$ in ms | Er $T$ in ms | Sufficient core fraction, rounded up |
|---:|---:|---:|---:|---:|---:|
|1|25|14|96.43|24.73|5.72%|
|2|54|14|96.43|24.73|5.72%|
|3|91|20|67.50|17.31|5.52%|
|6|228|24|56.25|14.42|5.46%|
|7|281|24|56.25|14.42|5.46%|
|8|336|24|56.25|14.42|5.46%|

The higher group trades unknown oscillator strength for shorter pulses. The fractions are sufficient sensitivity targets, **not** estimates of actual spectral weights. The 2 Hz core is a test scenario. Drift, calibration or physical differences from the calculated spectrum can move the signal outside it. The interval test (2) still applies for the actual calibrated center and width.

The accuracy requirement is substantial. Four individual normalized work uncertainties of 0.0025 already use up $\xi=0.02$ by the triangle inequality. If each applied waveform differs in time-integrated absolute error by at most $e_p$, its Fourier error is at most $e_p$ at every frequency. The ideal pulse norms are bounded by 1 or $2/(\pi D)$, respectively. Thus all four together can shift $L$ by at most $8e_p[1+2/(\pi D)+e_p]$, about 0.0118 for $e_p=0.001$. Include these errors, normalization uncertainty, nonlinear effects and any justified correction for loss in the total budget. An unquantified loss or atom-number drift invalidates a quantitative certificate.

## Testing the axial pattern

The signal can also be used with a family $F_i$ of spatial probes. Work for sums and differences gives the real symmetric matrix of each quadratic form by polarization. Normalize the probe basis by its positive total energy-weighted matrix, discarding null directions, so the matrix measure $dP$ has total $I_{\rm mat}$. In this basis

$$
-2\beta I_{\rm mat}\preceq L_{\rm mat}=\int Q\,dP\preceq P(I).
$$

Hence $k$ eigenvalues of the measured matrix exceeding its operator-norm error bound imply at least $k$ independent response directions in the interval. For real modes each contributes rank at most one, so this counts modes with multiplicity. In case of complex amplitudes the real part of one outer product may already have rank two. Disjoint positive windows still count distinct frequencies.

Suppose there is only one real line in $I$, with unit response direction $u$. The out-of-window matrix is negative semidefinite with norm at most $2\beta$. If a positive measured eigenvalue is $\lambda$ with eigenvector $v$ and the operator error is at most $\xi$, projection perpendicular to $u$ gives

$$
\sin\angle(v,u)\le (2\beta+\xi)/\lambda.
$$

For $\lambda=0.4$ and $\xi=0.02$ this allows about $4.83^\circ$. To compare with BdG, project the predicted **density** perturbation through the calibrated probe profiles, imaging response and same matrix normalization. The angle bound concerns this probe space.

There is a separate image-space limitation. I sampled the three on-axis density curves on the same 28 right-wing abscissae in Fig. 2(c), subtracting each dashed baseline. These cover about 11.4 to 19.4 micrometres on Dy. Their sampled maxima are near 17.3, 17.3 and 17.6 micrometres. Treating the first and third as unknown-amplitude templates, their normalized dot product is about 0.994. The second mode has opposite axial parity and can be separated by comparing both ends.

| Gaussian smoothing width in micrometres | First/third dot product | Angle | Sufficient relative error for nearest-direction separation |
|---:|---:|---:|---:|
|0|0.9939|6.33°|5.52%|
|0.5|0.9951|5.65°|4.93%|
|1|0.9966|4.76°|4.15%|
|2|0.9985|3.19°|2.78%|

For this illustration each sample is averaged with Gaussian weights on the listed finite grid, normalized by the sum of weights at that location. The last column uses the sine of half the angle, rounded down. A disturbance smaller in Euclidean norm than that fraction of the true signal cannot rotate it across the angular bisector. The calculation is conditional on the digitized templates. It is not a full optical model. Plot precision, radial column integration and image registration can change the small distinguishing component substantially. An on-axis comparison requires a validated reconstruction, such as a symmetry-based inversion with error propagation, or full projected BdG templates. Neither the table nor the matrix argument identifies an axial harmonic from its frequency alone.

## Reproduction and experimental decision

Run [check.py](check.py) with Python 3.14 and compare [check_output.txt](check_output.txt). It uses the crossing coordinates and the selected trace samples as numerical readings from [the original PDF](https://arxiv.org/pdf/1703.07927). Passing the path of that vector PDF as the sole additional argument checks those readings against its drawing commands when the layout matches. The panel (a) horizontal endpoints correspond to $10^3 k_za_{dd}=0,8$, and the frequency calibration uses the 0 and 1000 Hz ticks. Panel (c) uses the 0 and 3000 ticks in $z/a_{dd}$. No new BdG solve is claimed.

As a numerical check the program integrates four pulses in time on a synthetic measure with weights 0.30 at zero, 0.12 near 54 Hz, 0.28 near 91 Hz and 0.30 at 1120 Hz. At $c=54$ Hz the combination is 0.11963, giving a lower bound of 0.09963 if $\xi=0.02$. The time integration agrees with the frequency calculation within $10^{-7}$. This tests the design under a specified model only.

In a release experiment I would first verify a stationary size, atom number and center trajectory after reducing the external curvature to negligible values. Vary the release ramp and use no-drive references to detect residual oscillations. Establish the escape threshold independently, then test disjoint intervals on matched droplets, reversing the drive and checking pulse amplitudes. Report the lower bounds even when they vanish. Separate evidence for the detailed harmonic assignment requires parity and spatial overlaps, and the response must be stable to further reduction of residual confinement. Whether a sufficiently long-lived free sample can pass these tests remains open.
