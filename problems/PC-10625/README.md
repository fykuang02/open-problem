# Measuring the finite-chain interaction from nominally dark x-ray directions

[PC-10625](https://openrsi.foundation/openrsi-physics/commons/p/PC-010625/) · Feng-Yuan Kuang, Huazhong University of Science and Technology · Partial result

In the short-pulse linear-response model, summing over nuclei suppresses the oscillatory part of the forward initial slope by an extra inverse length away from a phase resonance. Yet the complex slopes at the $N-1$ diffraction zeros recover every reciprocal separation-dependent coupling of an open $N$-site chain at one suitably chosen incidence angle. A homogeneous collective rate predicts zero intensity in those directions at all times. I give an intensity-only test of that null, a phase-sensitive inversion and a finite-chain benchmark. There are no new experimental data.

## 1. Observable and forward cancellation

[Gerharz and Evers, Eqs. (11)–(16), (25) and Figs. 4–5](https://arxiv.org/pdf/2510.00970) discuss central-site oscillations and a possible change of the angular pattern. The [2026 presentation abstract](https://www.lasphys.com/workshops/book-of-abstracts/2026/talks/3993.html) discusses accessibility at low excitation. Here I calculate the scattered field summed over all sites.

Use time $\tau=\Gamma t$, uniform initial amplitude, equal spacing $a$, $\eta=k_0a$, $\phi=\eta\cos\theta_{\rm in}$. Remove the incident phase at each site. For $0\le j<N$ let $u_j(0)=1$. In the weak-pulse limit take

$$
 \dot u_j=-u_j/2-\sum_{l\ne j}c_{|l-j|}e^{i(l-j)\phi}u_l,\qquad
 K_j=\sum_{l\ne j}c_{|l-j|}e^{i(l-j)\phi}.
$$

All interactions are divided by $\Gamma$. The inverse uses complex symmetric bare couplings, with no conjugation between opposite directions. After removing common propagation and single-nucleus angular factors, the coherent field relative to its initial forward value is

$$
 F(q,\tau)=N^{-1}\sum_{j=0}^{N-1}e^{iqj}u_j(\tau),\qquad
 q=\phi-\eta\cos\theta_{\rm out}\pmod {2\pi}.
$$

This assumes equal illumination and a common polarization channel with nonzero calibrated response. The forward initial field slope gives

$$
 -\dot F(0,0)-1/2=\bar K=2\sum_{r=1}^{N-1}(1-r/N)c_r\cos(r\phi).
$$

The intensity logarithmic derivative is $-1-2\operatorname{Re}\bar K$ and the phase derivative is $-\operatorname{Im}\bar K$. In general these are initial rates only.

For the transverse dipole I implement exactly the prefactor in Eq. (25),

$$
 c_r=-\frac{3i}{2}\frac{\Gamma_{\rm rad}}{\Gamma}e^{i\eta r}
   \left[(\eta r)^{-1}+i(\eta r)^{-2}-(\eta r)^{-3}\right].
$$

Fix both phases $z=e^{i(\eta\pm\phi)}$ away from one. The forward expression for one $1/r$ term satisfies

$$
 \sum_{r=1}^\infty\frac{z^r}r-\sum_{r=1}^{N-1}(1-r/N)\frac{z^r}r
 =\frac{z}{N(1-z)}+O_z(N^{-2}).
$$

Indeed the omitted tail is $z^N/[N(1-z)]+O_z(N^{-2})$ by summation by parts twice. The triangular taper supplies $(z-z^N)/[N(1-z)]$. For $r^{-s}$ with $s=2,3$ the difference is $N^{-1}\sum_{r\ge1} z^r/r^{s-1}+O_z(N^{-s})$ by the same argument. Thus the leading $1/N$ forward bias has no oscillatory dependence on $N$, although a sharp central-site cutoff generically retains a $1/N$ oscillation. This expansion is nonuniform near grazing incidence, where $N\eta(1-\cos\theta_{\rm in})$ may still be of order one.

## 2. What a dark-angle scan measures

For $q_s=2\pi s/N$, $s=1,\ldots,N-1$, the initial field vanishes. Define $D_s=-\dot F(q_s,0)$, so

$$
 D_s=N^{-1}\sum_j K_j e^{iq_sj},\qquad
 \sum_{s=1}^{N-1}\lim_{\tau\downarrow0}\frac{|F(q_s,\tau)|^2}{\tau^2}
 =N^{-1}\sum_j|K_j-\bar K|^2.
$$

This is Parseval after removing the zero mode. It tests spatial variation using intensities alone. A uniform rate preserves the initial vector and gives zero at every null. For complex reconstruction use the two quadratures from a phase-stepped, calibrated reference, for example by subtracting opposite reference phases to isolate interference terms. An intensity-only scan would lose the phases of $D_s$.

Set $D_0=0$, $k_j=\sum_{s=1}^{N-1}D_s e^{-iq_s j}=K_j-\bar K$ and $d_r=k_r-k_{r-1}$. The open ends give

$$
 d_r=e^{-ir\phi}c_r-e^{i(N-r)\phi}c_{N-r},\qquad 1\le r<N.
$$

Thus each pair of unknown distances has a two by two matrix with diagonal entries $e^{-ir\phi},e^{-i(N-r)\phi}$ and off-diagonals $-e^{i(N-r)\phi},-e^{ir\phi}$. Its squared singular values are $2\pm 2|\cos(N\phi)|$. Choose $N\phi=\pi/2\bmod\pi$. Then

$$
 c_r=\tfrac12\left[e^{ir\phi}d_r-e^{-ir\phi}d_{N-r}\right].
$$

For even $N$ the central distance has one equation, $d_{N/2}=-2i\sin(N\phi/2)c_{N/2}$, also inverted by this expression. Consequently $\|\delta c\|_2\le\sqrt{2N}\|\delta D\|_2$, using the norm at most two of first differences and the Fourier normalization. This bounds absolute noise. Division by a very small far-neighbor coupling can still be unstable. The bright direction provides an independent prediction for $\bar K$. The condition avoids blind incidence angles and is attainable here since $\eta\approx21$ also allows a full period of outgoing phases.

## 3. Coherence and angular precision

If a known unattenuated coupling $c_r^{(0)}$ is multiplied by a reciprocal envelope $b_r$, one can reconstruct $b_r=c_r/c_r^{(0)}$ and report the interaction range as an effective count

$$
 N_{\rm eff}=1+2\sum_{r=1}^{N-1}(1-r/N)|b_r|^2 .
$$

This averages the squared envelope over partners of a uniformly chosen site with $b_0=1$. The associated length is $a N_{\rm eff}$ under this convention. A cross-sectional area would have to be supplied to infer a volume. Separately, for stationary partial illumination with complex amplitudes $v_j$ after rephasing and $\mathbb E[v_{j+r}v_j^*]=g_r$, $g_0=1$, the initial mean angular intensity times $N^2$ is $\sum_{|r|<N}(N-|r|)g_r e^{iqr}$. Its Fourier coefficients test illumination coherence before attributing a filled null to exchange. The dark inversion presumes the coherent uniform input. Unknown nonuniform excitation, edge disorder or multiple hyperfine components require their own calibration.

At a null the geometric sum has derivative magnitude $1/(2|\sin(\pi s/N)|)$. Without a baseline subtraction, require $|\delta q|\ll2|\sin(\pi s/N)|\,\tau|D_s|$ in a short delay gate so static leakage is small compared with dynamic field. A complementary protocol subtracts the independently measured initial complex field after factoring out single-particle decay. For $h=2\sum_{r>0}^{N-1}|c_r|$, the remainder in $e^{\tau/2}F-F(q,0)+\tau N^{-1}\sum_j e^{iqj} K_j$ is bounded by $(h\tau)^2 e^{h\tau}/2$ from the maximum row-sum norm. Fit several short gates to check the slope extrapolation. At $q_s$ use the field after instrumental and incoherent backgrounds are separated.

## 4. Synthetic iron-chain benchmark

Take the paper's rounded length inputs $\lambda=86$ pm and $a=287$ pm, using $\eta=2\pi a/\lambda$ without rounding to 21. Use illustrative $\Gamma_{\rm rad}/\Gamma=0.1$. At 50 mrad the summed and middle-site imaginary couplings in units of total rate are

| $N$ | Forward mean | Site $\lfloor(N-1)/2\rfloor$ |
|---:|---:|---:|
|64|−0.0215804|−0.0238064|
|128|−0.0229233|−0.0257752|
|257|−0.0222368|−0.0224097|
|362|−0.0224490|−0.0209146|

The change from 257 to 362 even has opposite signs in the two columns. At $N=64$ tune the incidence to 55.713785 mrad. Among the discrete nulls the largest $|D_s|$ is 0.0040004 at $s=63$, accessible at 790.516 mrad outgoing angle. The intensity coefficient is $1.60\times10^{-5}$. At $\tau=1$ propagation through order 12 gives $5.94\times10^{-6}$ of the initial forward intensity, with discarded field below $e^{0.068}(0.068)^{13}/13!$. The leakage scale at $\tau=0.1$ is only about $3.9\times10^{-5}$ in $q$, or $2.6$ microradians outgoing with incidence fixed. The angular tolerance and background can therefore be decisive.

Changing only $b_r$ from unity to $e^{-r/12}$ gives $N_{\rm eff}=10.9054$ instead of 64 and reduces the same null's coefficient to $1.21\times10^{-6}$. [Code](check.py) and [output](check_output.txt) include arbitrary complex coupling inversions for odd and even chains. A real measurement of the finite-chain signal and its coherent volume remains open.
