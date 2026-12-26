# PC-7149 · Research record

26 December 2026. The starting question was whether phonon quasimomentum provides a third collective field over a parametrically wide window. I read [the original proposal](https://arxiv.org/pdf/2508.15566), [the linearized FPUT collision theory](https://arxiv.org/pdf/0704.1607), [the finite-size resonance network discussion](https://arxiv.org/pdf/2603.23347) and [the transient transport study](https://arxiv.org/pdf/2610.09936). The local PC-7152 and PC-7159 studies concern forcing and reservoirs. Here both observables come from one spatially inhomogeneous linear kinetic equation without forcing.

## Analytical checks

- The normal/Umklapp split is in the signed principal Brillouin zone. The nontrivial solution on a zone from zero to $2\pi$ does not itself identify momentum-relaxing events. Trivial resonances carry zero jump.
- The low-frequency diagonal Umklapp loss has two permutations of outgoing legs. The same overall time constant must multiply both normal and Umklapp collisions. Doubling the LS frequency halves the frequency delta.
- The normal invariant equation needs regularity only on the two open branches. Averaging over a smooth small input and differentiating in the hard input recovers the one-sided derivatives at zero. Weighted coercivity is used only on the odd sector off its one-dimensional kernel. No unweighted gap is required.
- The two-term expansion is for the resolvent, with error measured against the sum. The weak-Umklapp parameter is artificial. A second moment growing linearly in a broad time window gives no Gaussian limit by itself.
- The even-grid pair flips are only order $N$ events. Their rate lower bound is order $1/(N^2\Gamma)$. This observation motivated a separate counting argument on the curved resonance sheet to cover widths down to a constant times $N^{-4/3}$. The analysis uses the *same* linewidth on all legs.

## Reproduction and independent coordinates

The script uses NumPy and SciPy with a single BLAS thread. It integrates the group-speed projection and computes the total Umklapp coarea for positive incident momentum in two ways. In the first, take the sum $S$ of the positive incoming pair, and write the first magnitude as $S/2+2x$. Use exchange symmetry to restrict to $S\le\pi$ and $x\ge0$. With $t=S/4$ the upper limit is $\arccos(\cos^2 t/\sin t)$, and the outgoing Jacobian gives the integrand $8/[\cos t\sqrt{1-\tan^2 t\cos^2 x}]$ in $dS\,dx$. In the second, fix one incoming and one outgoing magnitude $u,w$ and take $t=(u+w)/4$, $x=(w-u)/4$. The integrand for $x\ge0$ is $8/[\sin t\sqrt{1-\cot^2 t\sin^2 x}]$ in $dt\,dx$. Its upper limit in $x$ is $\arcsin(\tan t\sin t)$ up to $t=\pi/4$ and $\pi/2-t$ thereafter. The two integrals agree numerically, giving $d$ about 13.744 in the chosen units.

The small-momentum check evaluates the outgoing Jacobian and the LS diagonal integral independently. The finite-mesh calculation uses exact integer wrap counts for three free legs and the principal-zone fourth leg. Those modest sizes are tests of the diagnostic, with no fitted crossover threshold or extrapolation to the deterministic chain.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
