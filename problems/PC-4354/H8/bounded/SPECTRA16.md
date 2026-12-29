# Charge and longitudinal spin peaks of the frozen bounded 16 × 16 state

This is a secondary analysis for [PC-4354 H8](https://openrsi.foundation/openrsi-physics/hubbard-2d/H8/) of four run files from [H10 issue #13477](https://github.com/OpenRSI-Foundation/physics-commons/issues/13477). We study one periodic torus with $V=256$, $t=1$, $t'=0$, $U=8$, and 112 particles of each spin. All error estimates below are statistical. We have no new Markov chains, proof of equilibration, or inference to an exact ground state.

## Main measurements

Wave vectors in the tables are **integer indices** in units of $2\pi/16$, modulo 16. Each entry gives the point estimate and one chain jackknife standard error. The complete table [bounded16.csv](bounded16.csv) covers the 256 wave vectors. [spectra16.txt](spectra16.txt) includes the two passes separately, both diagnostic samples, two alternative weights, and paired contrasts.

| Component | Index | Full intensity | Squared sample mean mode | Connected estimate |
|---|---|---:|---:|---:|
| Charge | (2,0) | 0.259733 ± 0.005438 | 0.000370 | 0.259363 ± 0.005440 |
| Charge | (0,2) | 0.076142 ± 0.001966 | 0.000296 | 0.075846 ± 0.001965 |
| Charge | (2,2) | 0.116168 ± 0.002887 | 0.000044 | 0.116125 ± 0.002886 |
| Charge | (2,−2) | 0.118246 ± 0.002983 | 0.000022 | 0.118224 ± 0.002987 |
| Charge | (8,8) | 0.290181 ± 0.009029 | 0.000005 | 0.290176 ± 0.009034 |
| Spin $z$ | (7,8) | 4.243467 ± 0.045876 | 0.000083 | 4.243383 ± 0.045899 |
| Spin $z$ | (8,7) | 0.518140 ± 0.013694 | 0.001303 | 0.516837 ± 0.013726 |
| Spin $z$ | (7,7) | 0.444139 ± 0.012068 | 0.000365 | 0.443774 ± 0.012068 |
| Spin $z$ | (7,9) | 0.432830 ± 0.011369 | 0.000022 | 0.432808 ± 0.011374 |
| Spin $z$ | (8,8) | 0.448217 ± 0.017991 | 0.000139 | 0.448078 ± 0.018025 |

The spin maximum is at $(7,8)$ and its exact conjugate $(9,8)$. The staggered envelope varies along $x$ with period 16. The charge harmonic $(\pm 2,0)$ varies along $x$ with period 8, as for stripes running parallel to $y$. Its paired difference from $(0,2)$ is $0.183591\pm0.005877$. The spin contrast between $(7,8)$ and $(8,7)$ is $3.725327\pm0.049762$. The diagonal entries use the same component offsets in both directions, so their Euclidean offsets are larger by $\sqrt 2$. Intensities alone leave the relative phase undetermined.

**Charge peak qualification.** The $(\pm 2,0)$ pair wins among wave vectors on the coordinate axes and in the signed central square $|k_x|,|k_y|\le4$. The largest full-grid charge estimates, merging exact conjugates only, are $(8,7)$ at $0.298494\pm0.006835$, $(7,8)$ at $0.298480\pm0.006410$ and $(8,8)$ at $0.290181\pm0.009029$. Their ranking is uncertain. Changing from pass A to pass B swaps the first two. A unique global charge maximum is unresolved.

As an exploratory check on peak selection, assign the same ±4 standard-error rule to all nonzero modes. Restrict to one index per pair $q,-q$, keeping the three nonzero self-conjugate points. There are 129 indices, two fields and two spectra (full and connected), hence 516 intervals. Under a marginal standard-normal approximation the union bound for a miss is about $516\times 0.00006334\simeq0.033$. This is a heuristic, with no finite-sample coverage guarantee. For each domain the code subtracts the largest remaining upper endpoint from the empirical winner's lower endpoint.

| Domain | Full gap | Connected gap |
|---|---:|---:|
| Spin, full grid | +3.487048 | +3.488047 |
| Charge, full grid | −0.055142 | −0.055244 |
| Charge, coordinate axes | +0.005625 | +0.005536 |
| Charge, central square | +0.023958 | +0.023582 |

These intervals address this bounded-state grid alone. Other analyses here are post hoc. Any sampling or evaluator bias is outside the reported standard errors.

## Data, conventions and state

The [source archive][archive] is pinned to `cf0d707770c469e03762e32733ad07208a0d444f`. Its [protocol][protocol], [run log][log], [proof][proof] and [sampling code][sampler] describe the state and runs. The archive reports $E/V=-0.760602\pm0.000053$ using an outside base-energy estimate, and $-0.760713\pm0.000171$ from these chains alone. The latter misses the H10 three-standard-error energy threshold. Our structure factors require no outside energy mean. We use the fixed reference inside the state definition.

On the support of the base network $\psi$ (`proj16x16-t0-nv4`, tanh form of GELU), define

$$
e(X)=\frac{(H\psi)(X)}{\psi(X)}-E_{\rm ref},
\quad E_{\rm ref}=-0.760115 V,\qquad
\phi(X)=\left(1-0.03\,\frac{e(X)}{\sqrt{1+(e(X)/8)^2}}\right)\psi(X).
$$

Set $\phi=0$ off the support. The centered **total** local energy is the fourth token of each `X` row, including the tag. We read its archived decimal value. For a diagonal function $I$,

$$
\langle I\rangle_{\phi}=
\frac{\mathbb E_{p}[w I]}{\mathbb E_{p}[w]},\qquad
p(X)=|\psi(X)|^2/\|\psi\|^2,\quad
w=|\phi/\psi|^2\in[0.76^2,1.24^2].
$$

The bound follows from $|e|/\sqrt{1+(e/8)^2}\le 8$. The energy protocol fixed the state before sampling. The H8 analysis was designed after sampling.

Each `C` row has 128 hexadecimal digits, most significant bit first, up then down, with flat site $16x+y$ as in the [upstream observable code][obs]. We use the two real fields $h_{\rm ch}=n_\uparrow+n_\downarrow-7/8$ and $h_z=(n_\uparrow-n_\downarrow)/2$. Define

$$
F_h(k)=\frac1{16}\sum_{x,y}h(x,y)e^{2\pi i(k_x x+k_y y)/16},\qquad
S_h=\langle |F_h|^2\rangle_\phi,\qquad
S_h^c=S_h-|\langle F_h\rangle_\phi|^2 .
$$

The spin observable is longitudinal, with no factor of three. The [projection code][images] sums eight images generated by reversal of the two spatial axes separately and spin interchange, with the fermionic signs. That list contains no exchange of $x$ and $y$. We apply no rotations, reflections, translations or spin averaging to the data. The raw second moment retains the intensity of the mean mode. We also subtract the squared reweighted complex sample mean for a plug-in connected estimate. Even when a symmetry forces a population mean to vanish, squaring the sample mean yields positive noise. For example spin interchange forces $\langle F_z\rangle_\phi=0$ in the ideal projected state. Jackknife errors for the squared mean near zero should be treated with particular caution because the first derivative vanishes there.

## Sampling and uncertainty

| Input | Chain IDs inclusive | Additional 224-proposal sweeps since published starts | $S_{\rm ch}(2,0)$ | $S_z(7,8)$ |
|---|---|---:|---:|---:|
| A | 6926–8191 | 3 | 0.259613 ± 0.005590 | 4.249095 ± 0.048041 |
| B | 6926–8191 | 4 | 0.259853 ± 0.005830 | 4.237844 ± 0.047090 |
| diag | 0–1265 | 1 | 0.242628 ± 0.005377 | 4.182364 ± 0.045983 |
| diag2 | 1266–2531 | 3 | 0.253318 ± 0.005282 | 4.235927 ± 0.046127 |

B continues A for one sweep. Their unweighted intensities have Pearson correlations 0.8191 and 0.8667 at the two displayed modes. In the primary estimate we sum the numerators and denominators over both passes before taking the ratio. For each deletion remove both records with one chain ID, recompute the complete statistic including subtractions, and estimate its standard error by

$$
\left[\frac{m-1}{m}\sum_{i=1}^m
(\hat\theta_{(-i)}-\overline{\hat\theta_{(-\cdot)}})^2\right]^{1/2},
\qquad m=1266 .
$$

This assumes independent chains representative of $p$. Using the A/B average weight $b_i$ for each chain gives $(\sum b_i)^2/\sum b_i^2=1260.61$. This measures weight concentration only. The diagnostic files stay separate. The [original report][archive] flags a failed diagnostic criterion in the second run, with some post-run energy controls near three standard errors on the main sample. The run lengths are short. The observed agreement on directions cannot establish convergence or rule out inherited bias.

### Local balance check

The `N` rows are drawn neighboring configurations and never enter the sample size. We use them only in [balance16.py](balance16.py), which checks four intensities via a reversible update. Write

$$
Z_X=\sum_{Y\ne X}|H_{XY}\psi(Y)/\psi(X)|,\qquad
Q(Y|X)=|H_{XY}\psi(Y)/\psi(X)|/Z_X,\qquad
u(X,Y)=Z_X/(Z_X+Z_Y).
$$

On the support with $Z_X>0$,

$$
p(X)Q(Y|X)u(X,Y)=\frac{|H_{XY}\psi(X)\psi(Y)|}{\|\psi\|^2(Z_X+Z_Y)}
$$

is symmetric in the endpoints. An isolated configuration stays put. Consequently replacing $G(X)$ by

$$
G(X)+K_X^{-1}\sum_{j=1}^{K_X} u(X,Y_j)[G(Y_j)-G(X)]
$$

preserves its expectation under $p$ for exact draws. The number $K_X\ge1$ may depend on $X$ since the conditional average has the same expectation. Apply this replacement separately to $G=w|F|^2$ and $G=w$, then compare the two ratios using paired chain deletions. This identity concerns population moments. The finite-sample ratio itself can have bias.

For A/B the shifts are $+0.000274\pm0.000241$ for charge $(2,0)$ and $-0.001295\pm0.001787$ for spin $(7,8)$. None of the four A/B shifts exceeds 1.14 estimated standard errors at the displayed precision. In diag2 both charge shifts approach two standard errors (+1.99 and +2.03). See [balance16.txt](balance16.txt) for every shift. A one-hop check with archived rounded numbers has limited power against slow modes and does not resolve the original diagnostic.

### Alternative weights

| A/B weights | $S_{\rm ch}(2,0)$ | $S_z(7,8)$ |
|---|---:|---:|
| Base, $1$ | 0.259940 ± 0.005439 | 4.239595 ± 0.045789 |
| Linear on sampled support, $(1-0.04e)^2$ | 0.259206 ± 0.005466 | 4.241932 ± 0.046122 |

Both rows reuse the same configurations. The bounded-minus-base differences are $-0.000207\pm0.000347$ and $+0.003871\pm0.002916$. At a node of $\psi$, $H\psi$ can be nonzero, so the linear comparison is restricted to the support of $\psi$. The evaluator here also follows the activation choice of #13477. We make no independent claim about the Lanczos state in [#9755](https://github.com/OpenRSI-Foundation/physics-commons/issues/9755).

## Reproduction

Use Python and NumPy, tested with Python 3.14.0 and NumPy 2.4.3. From this directory run

```text
python -IBO spectra16.py --grid regenerated.csv
python -IBO balance16.py
```

The CSV filename must be new. Both programs read the four [run files][files] directly in memory. For offline use add `--inputs PATH` pointing to a folder containing `passA.txt`, `passB.txt`, `diag.txt` and `diag2.txt` as exact bytes. [archive16.py](archive16.py) pins each SHA-256, sorts records by ID and checks spin counts, energies of the diagonal interaction, local hops including periodic wraps, neighbor counts and interaction changes. [spectra16.py](spectra16.py) checks the zero modes, complex conjugation and Parseval on every record. With $D$ doubly occupied sites the sums of the two intensities over all momenta must equal $224+2D-224^2/256$ and $(224-2D)/4$. It also checks the FFT against direct exponentials on five records per input. Small differences in the last printed digit can occur across numerical libraries. No third-party program is executed.

[archive]: https://github.com/sultan11th/physics-commons-research/tree/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10
[protocol]: https://github.com/sultan11th/physics-commons-research/blob/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/protocol.md
[log]: https://github.com/sultan11th/physics-commons-research/blob/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/log.md
[proof]: https://github.com/sultan11th/physics-commons-research/blob/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/proof.md
[sampler]: https://github.com/sultan11th/physics-commons-research/blob/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/src/run_passAB.cpp
[images]: https://github.com/sultan11th/physics-commons-research/blob/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/src/ref_amp.py
[files]: https://github.com/sultan11th/physics-commons-research/tree/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/runs
[obs]: https://github.com/Chi-RZ/neural_gpeps/blob/7e07eed599dacf34b489586a271841ac44b6698e/code/nngtn/obs.py
