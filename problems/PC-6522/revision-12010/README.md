# A directional sum rule for a chain of quantum dots on one guided mode

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-6522](https://openrsi.foundation/openrsi-physics/commons/p/PC-006522/) · Partial result · No new measurements

## Prediction

Consider individually addressable dots. A local excitation at the left end can start transferring to the right much faster than in the reversed experiment, yet the coherent end-to-end transfer on resonance can be stronger in the reverse direction. For a common bidirectional Markov channel, Eq. (1) below is the site-resolved form of the standard transfer-matrix transmission relation with endpoint coupling factors, as follows from [Sheremet et al., Eq. (57) and Appendix B](https://arxiv.org/pdf/2103.06824#page=43). I use it to obtain the log-power integral (2), the test that scans clipping thresholds by time weighting the same two impulse traces, and a finite-band truncation bound. I also give two-dot controls that distinguish collective lifetimes from unresolved two-photon interference.

The model is motivated by the [valley-Hall interface demonstration](https://arxiv.org/abs/2408.08750) and the [chiral optics review](https://arxiv.org/abs/2411.06495). Independent tuning and lifetime/coincidence controls have precedents in [split-diode waveguides](https://arxiv.org/abs/2410.17890), [chiral dot dimers](https://arxiv.org/abs/2511.07640) and [directional emission with local control](https://arxiv.org/abs/2604.06410). These comparisons motivate the controls. No parameters below are claimed as measurements on a multi-dot topological device.

## 1. Observable and assumptions

Number sites from left to right. Let $r_j,l_j>0$ be right and left spontaneous emission rates, $\gamma'_j$ other population loss, and $\gamma_{\phi j}$ pure decay rate of optical coherence. Define $a_j=\gamma'_j+2\gamma_{\phi j}$. Use a local weak impulse exciting optical coherence at site $i$ and read complex coherence at $j$. Equivalently start with a superposition of the ground state and a localized excitation. With local gain and drive calibrated, define $G_{ji}$ as the transform of this causal response with weight $\exp[(i\omega-s)t]$, $s\ge0$. Homodyne or heterodyne reconstruction with site discrimination is needed. This is distinct from a port transmission measurement that includes a direct background.

In the one-excitation to ground coherence block the inverse response matrix $M=G^{-1}$ is

$$
 M_{jj}=z_j=s+(r_j+l_j+a_j)/2+i(\omega_j-\omega),\qquad
 M_{ji}=\begin{cases}
 \sqrt{r_jr_i}\,p_{ij}& j>i,\\
 \sqrt{l_jl_i}\,q_{ji}& j<i .
 \end{cases}
$$

Here $p_{ij},q_{ij}$ for $i<j$ are nonzero right and left propagation factors between those positions, multiplicative over adjacent segments. In a uniform lossless guide both are $\exp[ik(x_j-x_i)]$. This is the cascaded single-mode model: each dot emits into a traveling amplitude with coupling $\sqrt r$ or $\sqrt l$, and the downstream dot is driven by that amplitude with the same local coupling convention. Repeated scattering is retained by inversion. Assume the local phases admit this convention, the propagation times are negligible on dynamical scales, the rates are frequency independent, and other channels are local. The integral below uses this effective model throughout, with a finite-band version for measurements. Take $s>0$ for stable inversion, and at zero use stable samples or a limit. Additional direct exchange, backscatter into other modes or wandering frequencies during averaging can violate the test.

## 2. From the transfer matrix to a time-weighted sum rule

For $N\ge2$,

$$
 \frac{G_{N1}}{G_{1N}}=
 \frac{\sqrt{r_1r_N}\,p_{1N}}{\sqrt{l_1l_N}\,q_{1N}}
 \prod_{j=2}^{N-1}\frac{z_j-r_j}{z_j-l_j}.                    \tag{1}
$$

**Origin of (1).** Use the one-emitter transmissions in [Sheremet et al., Eq. (57)](https://arxiv.org/pdf/2103.06824#page=29) and the [general chiral matrix and propagation factors in Appendix B](https://arxiv.org/pdf/2103.06824#page=43), labeled (B3) and (B4) in the linked PDF. Their directional linewidths correspond to $r_j/2,l_j/2$ here, and the remaining coherence decay to $a_j/2$. Exponential time weighting adds $s$ to $z_j$. With single-site reflection amplitude $\rho_j$, the standard transfer matrix has
$$
t_{\to j}=1-r_j/z_j,\quad t_{\leftarrow j}=1-l_j/z_j,\qquad
T_j=\frac1{t_{\leftarrow j}}
\begin{pmatrix}t_{\to j}t_{\leftarrow j}-\rho_j^2 & \rho_j\\
-\rho_j&1\end{pmatrix},\qquad
\det T_j=\frac{t_{\to j}}{t_{\leftarrow j}}=\frac{z_j-r_j}{z_j-l_j}.
$$
The array transmission ratio is the determinant of the total transfer matrix. Indeed for a transfer matrix with lower right entry $d$, the backward transmission is $1/d$ and forward transmission is $\det T/d$ by eliminating the incoming wave on the right. Reciprocal free propagation contributes determinant one, with segment matrix $\operatorname{diag}(p,1/p)$. For unequal propagation factors this becomes $\operatorname{diag}(p,1/q)$, so the extra factor is $p_{1N}/q_{1N}$. Determinant multiplication works for arbitrary spacings and nonidentical dots, even though the periodic-array illustration uses identical dots. Spacing independence in (1) applies to the normalized product after removing the propagation and end couplings.

The two endpoint sites in this measurement act as source and receiver, so only the interior dots contribute transmission factors. The endpoint excitation and detection amplitudes give $\sqrt{r_1r_N}/\sqrt{l_1l_N}$ in the ratio. I include the cofactor calculation to check this conversion from port to site response. Use the cross-multiplied identity at zeros. For $G_{N1}$ the unsigned minor uses rows $2,\ldots,N$ and columns $1,\ldots,N-1$. In descending order $j=N,\ldots,3$, subtract $\sqrt{r_j/r_{j-1}}p_{j-1,j}$ times row $j-1$ from row $j$. Columns before $j-1$ vanish and entry $j-1$ becomes $-\sqrt{r_j/r_{j-1}}p_{j-1,j}(z_{j-1}-r_{j-1})$. The first leading entry is $\sqrt{r_2r_1}p_{12}$. Multiplying and including the cofactor sign gives $-\sqrt{r_1r_N}p_{1N}\prod(z_j-r_j)$. Apply the same argument in reverse to finish.

Normalize the power ratio by the squared modulus of its endpoint prefactor and call it $P_s$. For internal $d_j=r_j-l_j$, $h_j=2s+a_j$, it satisfies

$$
 P_s(\omega)=\prod_{j=2}^{N-1}
 \frac{(\omega-\omega_j)^2+(h_j-d_j)^2/4}
      {(\omega-\omega_j)^2+(h_j+d_j)^2/4}.
$$

Thus an internal dot with $h_j=d_j>0$ produces a forward zero on resonance if the reverse signal is finite and nonzero. The positions, endpoint detunings and other dot frequencies cannot move this zero. The individual responses can still be very small.

**Additional observable.** Integrating the normalized log-power ratio gives

$$
 -\frac1{2\pi}\int_{\mathbb R}\log P_s(\omega)\,d\omega
 =\sum_{j=2}^{N-1}\operatorname{sgn}(d_j)\min(h_j,|d_j|).    \tag{2}
$$

Indeed the integral of $\log[(x^2+b^2)/(x^2+c^2)]$ is $2\pi(b-c)$ for $b,c\ge0$, by differentiation then continuity. A simple zero in amplitude gives an integrable logarithm. For all $d_j>0$ the slope with respect to $s$ away from corners is twice the number with $d_j>a_j+2s$. If the interior losses are equal and known, the corners recover the multiset of directional differences above that loss floor, without resolving overlapping resonances. Differences already below the floor enter only through a constant. Signs can cancel in a mixed chain.

If the observation band contains $[\omega_j-W_j,\omega_j+W_j]$ about each internal dot, omission costs at most $\sum_j 2h_j|d_j|/W_j$ in the **unnormalized** integral. Bound each log difference by $h_j|d_j|/(\omega-\omega_j)^2$ in the tails. This controls truncation in the model, excluding detector noise, spectral zeros below resolution and departures from the Markov approximation.

## 3. Time-domain and two-photon checks

For an initially localized single excitation the recipient population at short time in this Markov model is $r_1r_N|p_{1N}|^2t^2+O(t^3)$, or $l_1l_N|q_{1N}|^2t^2$ in reverse. The one-step amplitude is given by the off-diagonal generator. Population loss jumps terminate the excitation and local dephasing changes the leading coherence only at higher order. Thus the prefactor of (1) in power has an independent short-time check. The times used must exceed the propagation delay. Local coherences between the two sites also give spin correlators. For example, without dephasing the excited block is $c(t)c(t)^\dagger$ and $\langle\sigma_i^+\sigma_j^-\rangle=c_i^*c_j$ for a pure localized initial excitation.

Take two identical emitters without pure dephasing, $\Gamma=r+l+\gamma'$, propagation phase $\varphi$ in both directions, and frequency difference $\delta$. The amplitude exponents after removal of the mean frequency are

$$
 -\Gamma/2\ \pm\sqrt{rl e^{2i\varphi}-\delta^2/4}.
$$

They follow by diagonalizing the two-site block. At $\varphi=0$ and zero detuning the two eigenstate population rates are $\Gamma\pm2\sqrt{rl}$, accessible with appropriate superpositions. Large detuning collapses the splitting in decay rates. A one-way cascade can transfer spin with no lifetime splitting. One should include the polynomial transient at a defective pole when fitting local excitation data.

For a separate pulsed test initialize both excited and record two ordered guided clicks. Use equal-efficiency corrected jump operators $J_R=\sqrt r(e^{i\varphi}\sigma_1^-+\sigma_2^-)$ and $J_L=\sqrt l(\sigma_1^-+e^{i\varphi}\sigma_2^-)$. The ideal joint densities at preparation and zero delay are $\|J_R^2|ee\rangle\|^2=4r^2$ and $\|J_LJ_R|ee\rangle\|^2=4rl\cos^2\varphi$. Normalize by the two respective single-click intensities $2r$ and $2l$ in the initial state, i.e. by $(2r)^2$ or $(2r)(2l)$. The normalized opposite-to-same ratio is $\cos^2\varphi$. This instantaneous interference survives detuning when neither path is distinguished. At nonzero delay $\tau$ and without dephasing use $\|J_b e^{-M(0,0)\tau} J_a|ee\rangle\|^2$ with the site frequencies taken relative to a common frame. This follows because another loss before the second click empties the system. Finite gates and spectral filtering require averaging with the actual detection response. An equal-time feature alone cannot establish a collective lifetime.

## 4. Example and limits

In isolated-rate units let $(r,l,\gamma')=(0.72,0.08,0.20)$ with zero dephasing. The in-phase pair gives rates 1.48 and 0.52. At zero detuning and $s=0$, a chain has coherent endpoint power ratio $81(11/21)^{2(N-2)}$. At six dots this is 0.459 despite the early population ratio 81. The change concerns frequency-selected transfer, not a reversal of the initial propagation. The endpoint amplitudes at phase 1.1 per spacing have magnitudes 0.05469 and 0.08072 in inverse-rate units. For four dots the normalized integral (2) rises from 0.4 to 1.28 and saturates at $s=0.22$.

Run [check.py](check.py) with standard Python for [results](check_output.txt) from 600 heterogeneous direct inversions checked against both the cofactor ratio and products of transfer matrices, a critical interior zero and a finite-band quadrature. The test uses synthetic response matrices. An experiment still needs site-resolved drives and readout, absolute rates, propagation and phase calibration, detuning control and checks for extra channels. The identity tests a single guided channel and by itself does not diagnose topology.
