# PC-1215 · A dynamical link field and a quantized photonic pair-loss displacement

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001215/) · Theoretical construction in a two-photon sector, with local electric-field monitoring. No device demonstration or finite-density phase classification.

## Microwave cavity and link model

Use a line of microwave cavities with local levels $0,1,2$ and a two-state circuit element on each bond. Use $X_j,Z_j$ for Pauli matrices of the link from $j$ to $j+1$ and $P_j=(1-X_j)/2$. In a resonant rotating frame take, with real $l,r>0$,

$$
H=\Delta\sum_jP_j+
\sum_j\left[ Z_j|11\rangle_{j,j+1}(l\langle20|+r\langle02|)_{j,j+1}
+\mathrm{h.c.}\right].
$$

The independent local generators $G_j=(-1)^{n_j}X_{j-1}X_j$ commute with $H$: the photon transfer reverses both endpoint parities, compensated by $Z_j$. The gauge link has its own electric energy and dynamics. In particular $[X_j,H]\ne0$ and the electric term rotates $Z_j$ for $\Delta\ne0$. An initially empty electric field with two photons at site zero develops $\langle P_0\rangle=l^2t^2+O(t^3)$ and $\langle P_{-1}\rangle=r^2t^2+O(t^3)$.

Use two kinds of Lindblad jumps,

$$
L_j=\sqrt\Gamma\, Z_j|00\rangle\langle11|_{j,j+1},
\qquad
M_j=\sqrt\mu\, P_j ,
$$

where $\Gamma>0$ and $\mu\ge0$. Both commute with every $G_i$. A pair loss returns the flipped link to its initial electric state in the sector below. The second reservoir monitors the electric excitation separately on **each** link. Only the location of the pair loss needs recording. The optical number is not conserved. Ordinary single-photon loss is outside this model.

One implementation prescription is a digital simulation on truncated resonators. Use a tunable beam splitter $T=a_{j+1}^\dagger a_j+\mathrm{h.c.}$ and conjugate by a cavity parity pulse conditioned on the link's $Z=-1$ state to obtain $Z_jT$. A dispersive controlled number phase of $\pi$ implements this conjugation. Let $S_i$ change the sign of local level 2 only. Average conjugations by $S_j^a S_{j+1}^b$ for $a,b=0,1$, weighted by $(-1)^a/4$ or $(-1)^b/4$. These two signed averages select the $20\leftrightarrow11$ or $02\leftrightarrow11$ transition, respectively, with matrix element $\sqrt2$. The unwanted $21\leftrightarrow12$ transition changes both signs and cancels. Negative steps use the reversed splitter phase. Implement the coefficients by pulse durations and interleave the electric rotation. Every dressed hopping step respects the gauge constraint. With bounded local levels the product formula converges on finite chains as the step decreases.

A reset ancilla on each bond can couple $|11,0_{\rm anc}\rangle$ to $Z_j|00,1_{\rm anc}\rangle$ by a number-selective rotation of angle $\sqrt{\Gamma\,dt}$, then be read and reset. A conditional ancilla rotation by $\sqrt{\mu\,dt}$ on the $P_j$ subspace gives the monitoring jump in the same small-step limit. These operations specify target gates. [Photon-number selective phases](https://arxiv.org/abs/1503.01496) and [cavity beam splitters](https://arxiv.org/abs/2212.11929) provide component precedents. The number-selective resets, leakage suppression and gate fidelities of a combined device are assumptions.

## What is transported

Start with all $X=+1$ and two photons at site zero. Before the loss the invariant subspace is spanned by $D_j$ (two photons at site $j$, all links positive) and $B_j$ (one photon at each end of link $j$, only that link negative). The photon motion creates an electric string segment and erases it on recombination. Both configurations have $G_i=+1$ everywhere. There is no filled band. Use repeats of the local gauge-neutral pair preparation, not a chemical potential or a single-photon Bloch band.

Take the infinite line and Fourier convention $\psi(k)=\sum_j e^{-ikj}\psi_j$. Until the first reservoir event the effective two-level matrix in each momentum is

$$
H_{\rm eff}(k)=
\begin{pmatrix}0&Q(k)^*\\ Q(k)&\Delta-i g/2\end{pmatrix},
\qquad
Q(k)=l+r e^{ik},\qquad g=\Gamma+\mu .
$$

For $l\ne r$ all momenta decay exponentially, uniformly by compactness and the absence of a dark eigenvector. Put $J$ equal to the **negative** index of the eventual pair loss, so the link to the left has displacement $+1$. Then

$$
\mathbb E J=\operatorname{wind} Q=\mathbf1_{r>l}
$$

for all $\Delta$ and all finite local monitoring rates. Moreover, if $\sigma_D^2(g)$ is the variance of the negative index of the **first** event starting from $D_0$, then

$$
\operatorname{Var} J=\sigma_D^2(g)
+\frac{\mu}{\Gamma}\frac{4\min(l^2,r^2)}{g^2}.
$$

Thus site-resolved monitoring has an exactly computable contribution to fluctuations while leaving the mean quantized. The first-event variance itself also depends on $g$. At the transition the decay is not uniform and these assertions are not extended by continuity.

## Proof

Write $Q=h e^{i\varphi}$, $h>0$. From $D_0$ the Fourier amplitude on the lossy component has form $e^{i\varphi(k)}b_D(h,t)$. From $B_0$ it has form $b_B(h,t)$. Both obey $g\int_0^\infty |b|^2dt=1$ for each momentum, by loss of the two-level norm. In the first-event distribution the physical position moment is the integral of $b(k,t)^* i\partial_k b(k,t)$ against $g\,dt\,dk/(2\pi)$, with the phase included. Derivatives of the modulus parameter integrate to zero because they multiply a single-valued function of $h$ by $h'(k)$. The remaining term gives negative winding for the $D$ preparation and zero for the $B$ preparation. This uses the [Rudner–Levitov lossy-walk argument](https://arxiv.org/abs/0807.2048).

At each event, loss and monitoring have the same spatial distribution and occur with probabilities $\Gamma/g$ and $\mu/g$ independently of location and waiting time. A monitoring event restarts the dynamics exactly from $B_j$ at the recorded link, also valid as an unraveling if the record is discarded. After the first event the number of further displacements has a geometric distribution of mean $\mu/\Gamma$ (expected number of monitoring events before loss). Each further displacement has mean zero and the first-event variance from $B_0$. Translation invariance and trajectory renewal therefore prove the mean and reduce the variance calculation to the latter variance.

For this last computation put $d=g/2+i\Delta$. Starting on $B$, the real-coupling equations are $\dot a_h=-ih b_h$, $\dot b_h=-ih a_h-d b_h$. Their integrated overlap is

$$
g\int_0^\infty b_x(t)^* b_y(t)dt
=\frac{g}{g+(x^2-y^2)^2/(x^2d+y^2\bar d)} .
$$

Indeed integrate the derivatives of $a_x^*a_y$, $a_x^*b_y$, $b_x^*a_y$, $b_x^*b_y$ and eliminate the first three overlaps using initial values $a=0,b=1$. Taking one derivative in each parameter and putting $x=y$ gives $g\int|\partial_h b_h|^2dt=8/g^2$. Parseval then gives the zero-mean displacement variance

$$
\frac8{g^2}\int_{-\pi}^{\pi}
\frac{l^2 r^2 \sin^2 k}{l^2+r^2+2lr\cos k}\frac{dk}{2\pi}
=\frac{4\min(l^2,r^2)}{g^2}.
$$

The last equality follows by expanding the reciprocal in the Poisson kernel with ratio $\min(l,r)/\max(l,r)$. Exponential decay off the transition justifies the differentiations. This also proves finite variances for the two preparations since the momentum derivatives of the propagator have at most a polynomial prefactor times an exponential.

## Scope

The photonic [quantum-link proposal](https://arxiv.org/abs/2606.02756) addresses dynamical matter in a different gauge theory. [Circuit-QED lossy walks](https://arxiv.org/abs/1601.01774) treat the winding and qubit dephasing. The present construction embeds the walk into the neutral sector of interacting bosonic cavities and dynamical $\mathbb Z_2$ links, and treats **spatially resolved** link resets through an exact renewal variance. It is a loss-position response in a particular sector. The quantization does not imply a finite-density Hall response, generic protection against number-changing perturbations, or an experimentally established phase.

Run `python -I -B -X utf8 check.py` for [checks](check_output.txt) of the pulse filters, Gauss commutators and independently integrated first-event distributions.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
