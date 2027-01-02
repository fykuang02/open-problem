# A finite-cloud exclusion test for coherent droplets from density valleys

A modulated trapped cloud need not carry coherent one-body weight between its outer droplets. Here is a sufficient condition for excluding that weight at a prescribed level using only **diagonal** equilibrium measurements. It bounds the whole off-diagonal block, including optimized multimode combinations, and can be applied to an image with finite spatial resolution without deconvolution. This is partial progress toward an equilibrium diagram.

[Sohmen et al.](https://arxiv.org/pdf/2101.06975) reported ordering and coherence on different schedules during evaporation and holding. These schedules need not be equilibrium boundaries. [Sánchez-Baena et al.](https://arxiv.org/abs/2209.00335) and [Bombín et al.](https://arxiv.org/abs/2506.03071) studied thermal modulation. [Sánchez-Baena, Bombín and Boronat](https://arxiv.org/abs/2610.23687) consider cylindrical geometry. The inhomogeneous Bogoliubov inequality in [Fischer](https://arxiv.org/abs/cond-mat/0204439) and [its one-dimensional application](https://arxiv.org/abs/cond-mat/0409201) motivate this approach. The observable here is an end-to-end trace norm at fixed particle number without a prescribed condensate mode or broken symmetry.

## Thermal inequality

Take a canonical equilibrium state at $T>0$ of $N$ polarized bosons, ordinary kinetic energy and position-dependent trap and interactions, including anisotropic dipoles. Assume a stable ultraviolet prescription for which the phase-twist quadratic form identity below holds and the Gibbs trace exists. This includes stable regularized position potentials. We do not assume the unregularized dipolar singularity itself gives a well-defined Hamiltonian.

Let $\Gamma$ be the one-body density matrix of trace $N$, $A,B$ two separated spatial regions, $\Pi_A,\Pi_B$ their one-body projections and $N_A,N_B$ their number operators. Write
$$
K=\|\Pi_A\Gamma\Pi_B\|_1,\quad
M=\langle N_A N_B+(N_A+N_B)/2\rangle,\quad
b_T=\frac{\hbar^2}{m k_B T}.
$$
For the **total** equilibrium density $n$ define
$$
C=\inf_{f=1\ {\rm on}\ A,\ f=0\ {\rm on}\ B}
\int n({\bf r})|\nabla f({\bf r})|^2\,d^3r
$$
over bounded real Lipschitz functions. Then
$$
K^2\le \frac{b_T C}{1+b_T C} M .
\tag{1}
$$
The independent positivity bound is $K\le\sqrt{\langle N_A\rangle\langle N_B\rangle}$ by Hilbert–Schmidt Cauchy–Schwarz with $\Gamma^{1/2}$.

To prove (1), dualize the trace norm with any one-body contraction $U$ mapping $B$ to $A$ and zero elsewhere. Take $S=d\Gamma_{\rm op}(U)=\sum_{i=1}^N U_i$, choosing a phase so $\langle S\rangle$ is real. Here $d\Gamma_{\rm op}$ denotes additive second quantization. Set $X=(S+S^\dagger)/2$, $Y=(S-S^\dagger)/(2\mathrm i)$, $Q=\sum_i f({\bf r}_i)$. Then $[Q,Y]=-\mathrm i X$ and
$$
\langle[Q,[H,Q]]\rangle=\frac{\hbar^2}{m}\int n|\nabla f|^2 .
$$
The interaction commutes with multiplication by $f$. The kinetic identity follows by differentiating the energy under $e^{\mathrm i\theta Q}$ twice.

For completeness, in the energy eigenbasis with probabilities $p_j$ the commutator expectation uses $(p_j-p_k)Q_{jk}Y_{kj}$. Apply Cauchy–Schwarz with weight $(p_j-p_k)(E_k-E_j)$, omitting degenerate terms. The other factor is bounded using
$(p_j-p_k)/(E_k-E_j)\le(p_j+p_k)/(2k_B T)$, from $\tanh z\le z$ for positive $z$. Thus
$$
|\langle X\rangle|^2\le\frac{\langle[Q,[H,Q]]\rangle}{k_B T}\langle Y^2\rangle.
$$

In addition, $\langle X^2+Y^2\rangle\le M$. Indeed in $(S^\dagger S+SS^\dagger)/2$ equal-particle terms are bounded by $(N_A+N_B)/2$. Each $U_i^\dagger U_j$ for distinct labels is a contraction from the sector $i\in A,j\in B$ to the swapped sector. Its absolute expectation is bounded by the mean of those two probabilities by Cauchy–Schwarz. Summing ordered pairs gives at most $\langle N_A N_B\rangle$ and the same bound holds with $U$ reversed. Consequently $\langle Y^2\rangle\le M-\langle X\rangle^2$. Substitution, optimization in $f$ and the supremum over $U$ prove (1).

## Turning axial counts into a finite-size boundary

Take patches separated by an axial interval $I$. Write $\lambda(x)=\int n(x,y,z)\,dy\,dz$. The best twist depending only on $x$ has derivative proportional to $1/\lambda$ on $I$, by Cauchy–Schwarz, with constant continuation. Truncating $1/\lambda$ and passing to a limit handles zeros. Thus $C\le 1/R$, $R=\int_I dx/\lambda(x)$. For disjoint valley intervals of widths $w_j$ and expected total counts $m_j$ within $I$, we have $R\ge\sum_j w_j^2/m_j$.

If the camera gives a nonnegative normalized point spread function, choose a detector mask for each valley. Suppose every atom in the true valley contributes at least fraction $p_j>0$ in expectation to that mask, after calibration. The expected measured count $D_j$ then satisfies $D_j\ge p_j m_j$ including light from elsewhere. The masks can overlap because it is the *underlying* intervals that have to be disjoint. Hence use
$$
R_{\rm low}=\sum_j p_j w_j^2/D_j,\qquad
\kappa=\frac{M}{\langle N_A\rangle\langle N_B\rangle},\qquad
g=\frac K{\sqrt{\langle N_A\rangle\langle N_B\rangle}}
\le \min\left(1,\sqrt{\frac{\kappa}{1+R_{\rm low}/b_T}}\right).
\tag{2}
$$

The trace norm also bounds interference with any specified linear matching of the two regions of norm at most one, normalized by the **total patch populations**. Renormalizing by small postselected mode occupations instead changes the test. Endpoint means and their joint moment need separate calibration. In a fixed-$N$ sample the rough bound $M\le N^2/4+N/2$ always works. Experimental use needs simultaneous confidence bounds, with upper bounds on $D_j,\kappa$ and lower bounds on $p_j,T$. A background-subtracted condensate density by itself is insufficient.

For a chosen detection threshold $g_0$ the sector
$$
R_{\rm low}>b_T(\kappa/g_0^2-1)
$$
cannot have $g\ge g_0$. If a density correlation peak at the droplet wavevector is independently established throughout such an interval of equilibrium temperatures, this certifies a modulated interval below that coherence threshold. With $j$ comparable barriers and bounded $\kappa$, the bound on $g$ falls at least as fast as $j^{-1/2}$ for fixed positive temperature and fixed lower contribution per barrier. This scaling does not assume a sharp thermodynamic transition.

## Dysprosium scales and checks

Use the problem's elongated $^{164}$Dy trap, axial direction along the 36 Hz axis with transverse frequencies 88 and 141 Hz and polarization along the tight axis. The trap frequencies and $a_s$ enter the theorem through the equilibrium counts. For $m=164$ atomic mass units and 50 nK, $b_T=0.05916$ square microns. With $\kappa\le1.02$ and three equal one-micron true valleys, fewer than 16.46 atoms on average in **each** valley suffices to exclude $g\ge1/2$.

To test resolution sensitivity take a synthetic density of four Gaussian peaks of 5000 atoms each spaced three microns apart as motivated by the length scale in Sohmen et al. Use centers $-4.5,-1.5,1.5,4.5$ microns and end regions $x<-3.8$, $x>3.8$. Assume $\kappa\le1.02$. The three true intervals are centered halfway between neighbors. Search common widths 0.01 to 1.60 microns in 0.01 steps. For Gaussian camera rms blur $\sigma_b$ enlarge each mask by $0.8\sigma_b$ per side. Integrating the point spread function from a valley endpoint gives the smallest captured fraction. The best resulting upper bounds from (2) at 50 nK are

| Peak rms width in microns | Ideal | 0.10 micron blur | 0.25 micron blur |
|---|---:|---:|---:|
| 0.30 | 0.085 | 0.278 | 0.893 |
| 0.36 | 0.399 | 0.685 | 0.950 |
| 0.45 | 0.830 | 0.924 | 0.978 |

The example is a diagnostic of image quality. Even a pronounced density modulation can be inconclusive. The code also checks the trace norm and its bound by exact diagonalization on a five-site open chain with two sites per endpoint, a central bridge, on-site and inverse-cube density repulsion. There the kinetic double commutator is $\sum_j 2t_j\operatorname{Re}\Gamma_{j,j+1}(f_j-f_{j+1})^2$ for negative hopping matrix elements $-t_j$, giving a series conductance on the two bridge links. This check is independent of a continuum approximation.

The [earlier shard audit](https://github.com/OpenRSI-Foundation/physics-commons/issues/6512) addresses a different computational record. No simulation data from it are used. The illustrative profiles are not claimed to be equilibrium distributions of trapped Dy. Obtaining the actual populations, coherence and modulation boundaries versus $T,N,a_s$, or establishing their coincidence, remains open.

## Research record

[PC-2747](https://openrsi.foundation/openrsi-physics/commons/p/PC-002747/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy diagonalizes a five-site interacting bridge at nine temperature and coupling settings, checking the trace norm, transfer quadratures and optimized kinetic cost. A Gaussian mask calculation tests counting thresholds at different resolutions.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
