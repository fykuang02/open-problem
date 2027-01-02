# What a transverse line can miss after hybridization

## Question and observables

Mizuno and Ikeda (2018, concluding discussion) distinguish finite 3D data from their conjecture about transport after hybridization. Moriel et al. (2019) discuss the scale below which finite-size phonon bands affect attenuation. Take a fixed positive frequency first and grow the sample. In particular a single finite multiplet width is not presumed to be the bulk rate.

There are two separate questions. Can a well-defined crossover of line widths survive? Does this number also separate modes with a finite fraction of their norm on a small core from diffuse ones? I give a test for the second question and show why even exact channel data alone can fail in a larger harmonic class. A core is just one diagnostic of mode character. This test does not implement the full phonon order parameter of Mizuno, Shiba and Ikeda (2017).

## A certificate that applies directly to the packing

Remove rattlers and translations. Let $u_j$ be normalized real positive-frequency eigenmodes of the mass-normalized Hessian, with frequencies $\omega_j$. Partition displacements into cells $c$ of bounded particle count, for example one cell per particle, with the three Cartesian coordinates kept together. In a band $I$ containing $m>0$ simple frequencies define

$$
 b_{cj}=\|\Pi_c u_j\|^2,\quad Q_j=\sum_c b_{cj}^2,\quad
 Q_I=m^{-1}\sum_{j\in I}Q_j .
$$

The sample size times $Q_j$ for single-particle cells gives the inverse participation ratio in the convention reciprocal to the participation fraction. A core of at most $s$ cells carrying mass $h$ implies $Q_j\ge h^2/s$, whereas $\max_c b_{cj}\ge Q_j$. Thus the fraction of modes with such a core is at most $sQ_I/h^2$. At least $(Q_I-h)_+/(1-h)$ have a single cell with mass at least $h$ for $0<h<1$. A band with vanishing $Q_I$ can still contain rare localized modes. Narrow subbands or a different conditioning are needed to target these.

One useful bound uses the **joint** acoustic response. Let $P$ project onto the span of all selected transverse probes, $\mu=\max_c\|\Pi_c P\Pi_c\|$, and $\theta_j=\|P u_j\|^2$. From the residues of the matrix of the compressed resolvent of the square root Hessian, $\theta_j$ is the trace of the corresponding residue in an orthonormal channel basis (with the positive pole convention). Then

$$
 Q_I\le m^{-1}\sum_{j\in I}\min\{1,(\sqrt{\mu\theta_j}+\sqrt{1-\theta_j})^2\}.
$$

Indeed each cell amplitude is at most the indicated sum by splitting the mode using $P$, and $Q_j\le\max_c b_{cj}$. Hence a dilute span with $\mu=o(1)$ and vanishing average missing mass rules out a positive fraction of fixed-mass cores even when its individual lines are broad. The exponent of a line width gives neither quantity.

Here is a two-sided test using local response at nonzero resolution. Write $L_e(x)=e/[\pi(x^2+e^2)]$, and integrate the square of the band-filtered local spectral density,

$$
 T_e=\frac{2\pi e}{m}\sum_c\int_{\mathbb R}
  \left(\sum_{j\in I} b_{cj}L_e(x-\omega_j)\right)^2dx,\qquad
 K_{ij}=\frac{4e^2}{(\omega_i-\omega_j)^2+4e^2}.
$$

The filter is applied before broadening. Then for $R_e=\max_i\sum_{j\ne i}K_{ij}$ and $D_e=m^{-1}\sum_{i\ne j}K_{ij}$, all indices restricted to $I$,

$$
 \max\{T_e/(1+R_e),T_e-D_e,0\}
 \ \le Q_I\le\min\{T_e,1\}.
$$

Indeed $L_e*L_e=L_{2e}$ by Fourier transform. The diagonal part is exactly $Q_I$, and the remaining positive overlaps $\sum_c b_{ci} b_{cj}$ are bounded by both $1$ and $(Q_i+Q_j)/2$. In particular one exceptionally close pair need not spoil the additive estimate. At exact degeneracy the split into individual eigenvectors is arbitrary, so one should retain the sum of residues at that pole and report a subspace measurement instead.

This gives a resolution check with no assumed line shape. For instance if on the low side $T_e-D_e$ has a positive lower limit and on the upper side $T_e\to0$, the two bands differ in core character. Moving the bands toward a proposed boundary tests its location. At fixed $e$ with growing crowding a large $T_e$ alone can be inconclusive. The resolution for this check can be much finer than the one used to fit a sound line.

## Exact obstruction with many visible modes

The following real harmonic examples have simple spectra on the tested window. Every eigenmode in it is half in the measured sector. Their **whole matrix** of response on that sector agrees at every size, and their core boundaries can be assigned independently. They use internal coordinates and generally dense couplings. They are not sphere packings.

Use $N=L^3$ periodic cells with one scalar acoustic displacement and one internal relative displacement per cell. They can be represented by the symmetric and antisymmetric combinations on a pair. Fix the constant acoustic displacement as a translation. Choose a real orthogonal Fourier basis $\phi_k$ on acoustic coordinates, with entries at most $\sqrt{2/N}$ in modulus. Assign nominal frequencies $c|k|$ at small nonzero wave vectors.

Partition a low-frequency interval into narrow bins of nominal frequencies, indexed by $b$. Let $n$ be the number of Fourier states in a given bin. Denote their orthonormal basis by $a_i$ for $0\le i<n$. In that bin form

$$
 v_j=\sum_{i=0}^{n-1} \epsilon_i H_{ij}a_i,\qquad
 H_{ij}=n^{-1/2}(\cos(2\pi ij/n)+\sin(2\pi ij/n)).
$$

The matrix is orthogonal by the finite Fourier sum. Signs $\epsilon_i=\pm1$ can be chosen so that **all** acoustic vectors $v_j$ have maximum squared amplitude $O(\log N/N)$. For independent fair signs each entry has sum of squared coefficients at most $2/N$, so its tail at $t$ is at most $2\exp(-Nt^2/4)$. A union bound over at most $N^2$ entries proves existence.

Give each bin $n$ disjoint internal coordinates, with unit vectors $d_j$. Choose $f_j=d_j$ for a core bin, or choose the columns of another real Hartley matrix in these coordinates for a diffuse bin. In both versions the modes are

$$
 u_{j,\pm}=(v_j\pm f_j)/\sqrt{2}.
$$

Assign distinct positive frequencies within the bin identically in both versions. Complete the unused coordinates identically outside the test window, keeping only the uniform acoustic zero mode. The spectral sum of $\omega^2 u u^T$ is a stable translation-preserving quadratic form. Since the projections of all $u_{j,\pm}$ agree in the two versions, so do the projected Green functions and time responses. The coupling is genuine since opposite signs have different frequencies. Core bins have $Q_j\ge1/4$. Diffuse bins have $Q_j\le O(\log N/N)+1/n\to0$ in every fixed populated bin of positive width in the continuum. The split can be placed at any bin boundary or omitted.

## Giving the common line a prescribed crossover

For concreteness use bins centered at $x$ of total width

$$
 W(x)=\frac{g x^4}{1+(x/x_*)^2}.
$$

Choose $g$ small on a bounded window containing both regimes so $W(x)<x$ and $W'(x)<1$. Match successive endpoints downward from a top center using $x'+W(x')/2=x-W(x)/2$. This has a unique solution below $x$ and the centers accumulate only at zero. At fixed bin, $n\to\infty$ by reciprocal lattice counting.

Give the $2n$ frequencies the midpoint quantiles of density proportional to $[1+16((\omega-x)/W)^2]^{-1}$ within that bin. Put the plus signs in the lower half and the minus signs in the upper half. Within each half use the same order of adjacent pairs $j,n-j$, with self-paired columns $0$ and possibly $n/2$ standing alone. Each acoustic row has weights $H_{ij}^2/2$ per sign. In any adjacent pair these weights sum to $1/n$ since the sine terms of $H_{ij}^2$ cancel. Self-paired columns already have uniform weights. Thus every row has quantile discrepancy at most $1/n$ from the equal-weight empirical law, uniformly over all rows.

Moreover, opposite signs of the **same** $j$ are separated by probability $1/2$ in this density. Its maximum is $2/[W\arctan(2)]$, so their frequency separation is at least $W\arctan(2)/4$. The off-diagonal block of the Hessian from internal to acoustic coordinates in this bin is diagonal in the $f_j,v_j$ bases with entries $(\omega_{j,+}^2-\omega_{j,-}^2)/2$. Its smallest singular value is at least $xW\arctan(2)/8$ since $W<x$. This mixing stays nonzero as size grows at fixed bin.

The bulk full width at half maximum is $W/2$, quartic and then quadratic, at the line centers. This is a spectral width example with a truncated line and a binned dispersion. It does not presume a single exponential in time. Any time-fit prescription also gives identical results between the two examples whenever the fit exists.

## Inference left open

The measured sector in this construction is the cell translation channel. Arbitrary microscopic high-wavevector probes resolving both members of each pair would add information. The example shows that hybridization with a nonvanishing measured fraction can preserve a line crossover while core information varies substantially. It cannot decide whether the finite-range contact geometry at fixed pressure ties the two crossovers together. That would require, for example, controlling the local bounds above in the packing as size increases, or deriving an independent relation between the missing sector and the contact constraints.

## Research record

[PC-15144](https://openrsi.foundation/openrsi-physics/commons/p/PC-015144/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Compares the projected resolvents by dense linear solves, tests quantile discrepancy for odd and even bin sizes, checks the participation bounds with a close frequency pair and independently integrates the broadened density for a small bin.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
