# PC-4354 H17 · Sharp charge amplitudes and coexistence criteria

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [H17](https://openrsi.foundation/openrsi-physics/hubbard-2d/H17/). We give a sharp low-energy observable for an affine segment of the density energy. Whether the segment from half filling has positive length remains open in this argument.

## Main theorem

Take hopping one, periodic squares of even side $L$, $V=L^2$, and fixed finite $U\ge0$. Minimize over spin at fixed net hole count $h$. Write $K$ for the energy above the minimum in this sector. Let $h/V\to\delta\in(-1,1)$ and let $[a,b]$ be the contact set of any supporting line at $\delta$ of the thermodynamic energy per site $e$. Centering the onsite interaction adds $Ud/2$ at deficit density $d$ and leaves these contacts unchanged.

For **every** sequence of nonzero torus momenta $q\to0$, set $A(q)=V^{-1}\sum_x e^{iq\cdot x}(1-n_x)$. We prove

$$
\lim_{L\to\infty}\left\|A(q)\,\mathbf1_{[0,(108+2U)V|q|]}(K)\right\|
=\frac{b-a}{\pi}\sin\!\left(\pi\frac{\delta-a}{b-a}\right)
$$

with value zero for $a=b$. This bounds the limiting root mean square amplitude from above in every state sequence with $\langle K\rangle=o(V)$, including exact ground states. The supremum is attained asymptotically by pure states of definite momentum in the specified window. The window has total width of order $L$ at the first reciprocal vector. We do not prove attainment in the ground space.

At $U\ge18$ positivity of this limit at every fixed $0<\delta<r$ is equivalent to affinity on $[0,r]$. Take the thermodynamic limit at each density before decreasing the density. The nonzero derivative at half filling used here follows from the induced-region bound in the [earlier submission](../submission/EXCESS.md).

## Other observables and proofs

- [Long waves](WAVES.md) proves the formula by recovering integer regional counts using a swap of two copies, ordering sites by Fourier phase and then filtering in energy. [Explicit constants](CERTIFICATE.md) gives the numerical window widths.
- [Fixed density](FIXED.md) identifies the threshold energy density for a given charge contrast with the gap between the chord of $e$ and $e$ itself. It proves an exponential bound below threshold and a construction with spectral edge $VJ_L+(136+2U)L$ and root mean square error $O_\theta(L^{-2})$ at the rounded density.
- [Dilute holes](CRITERION.md) proves a second equivalence at every fixed finite $U\ge0$. For $h\to\infty$, $h/V\to0$ and a specified square of area comparable to $h$, densities strictly above the endpoint $d_*$ have probability at most $4\exp(-\xi h^{3/2})$ throughout a spectral window of width $\kappa h$. The converse is an existence statement for low-energy states.
- [Partition estimate](EXCESS.md) bounds the total excess electron count across arbitrary parts at $U\ge18$ and gives a factorial tail in the ground space.

## Relation to earlier work

[H17 #10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312) gives upper bounds on $d_*$ and a [fixed-density estimate](../submission/FIXED.md). Here we use the earlier thermodynamic preliminaries and replace the earlier trial estimate by one with surface-order excess, alongside the new sharp wave formula, dilute criterion and partition bound. The main formula for a fixed density does not require the large-$U$ adjacent-sector inequality. [H14 #10610](https://github.com/OpenRSI-Foundation/physics-commons/issues/10610) treats pairing and profiles at different parameters. The construction here allows arbitrary nonzero momenta tending to zero.

[Goel's preprint](https://github.com/david44hello/paper_hubbard-model-phase-separation-from-zero-doping/blob/f9bb806dab733fc60dcda32fc591174e9c293ae1/paper/hubbard_model_undoped_and_hole_rich_v1.tex#L116-L123) reports positivity for sufficiently large fixed repulsion. We use no such claim and draw no conclusion here about its proof or the shape of domains in exact ground states.

## Verification

Run [verify_waves.py](verify_waves.py) under Python 3.10 or newer with `python -I -B -S verify_waves.py`. Compare [the saved output](check_output.txt). The integer and rational checks cover constants, finite geometry, Fock signs and rounding. The thermodynamic arguments require mathematical review. See the [work log](log.md) and [research excerpts](trace/session.jsonl).

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
