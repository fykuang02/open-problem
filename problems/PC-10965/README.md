# PC-10965 · Two-frequency bounds for field-detuned surface spin networks

**Partial result.** A comparison between different frequencies at two fields tests whole families of rate models without fitting a graph or tracking its eigenvectors. Taken literally, the published low-frequency fit curves violate the comparison for fixed-weight detuning alone, for a class of direct processes alone, and on the last field step even for their combination. The last step compares different sweeps. This is a diagnostic on the fitted spectra, subject to experimental cross-checks. It does not identify a microscopic species.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010965/) · [Rower et al., Figs. 2–3 and Table S2](https://arxiv.org/pdf/2301.07804) · [Nava Aquino and de Sousa, Eqs. 8–9](https://arxiv.org/pdf/2302.12316) · [Ray et al., adsorbate simulations](https://arxiv.org/abs/2602.09471).

## A test without simultaneous diagonalization

Take a finite reversible stationary bath with a common equilibrium scalar product and a fixed centered longitudinal flux observable $g$. Write $L_B$ for the positive decay operator, so $C_B(t)=\langle g,e^{-|t|L_B}g\rangle$. This covers independent telegraph modes, symmetric exclusion by spin exchange on a disordered graph, and much larger reversible configuration spaces. Remove the common kernel (elastic noise). In a one-sided convention at $f>0$,

$$
 S_B(f)=4\langle g,(L_B+(2\pi f)^2 L_B^{-1})^{-1}g\rangle.
$$

A common factor of two for the other convention cancels below. For $B_2>B_1>0$ suppose $aL_1\preceq L_2\preceq bL_1$ as quadratic forms with $0<a\le b$. Then

$$
 \frac{1}{b} S_1\!\left(\frac{f}{\sqrt{ab}}\right)
 \ \le\ S_2(f)\ \le\
 \frac{1}{a} S_1\!\left(\frac{f}{\sqrt{ab}}\right).
$$

Indeed inverse order on the common active subspace puts $L_2^{-1}$ between $b^{-1}L_1^{-1}$ and $a^{-1}L_1^{-1}$. Adding the two bounds with weights $1,(2\pi f)^2$ puts the denominator between $a$ and $b$ times the first denominator at the rescaled frequency. Invert again. The same inequalities hold as matrices for multiple pickup channels and under a common disorder average. Integrating over a positive passband $[l,h]$ replaces the two prefactors by $\sqrt{a/b},\sqrt{b/a}$ with both endpoints rescaled. Thus one can test raw band powers, without inferring a zero-frequency intercept.

Each reversible transition contributes a positive edge quadratic form. Any uniform bounds on the edge rate ratios imply the displayed hypothesis. Put $q=B_2/B_1$.

* Incoherent exchange suppressed as $w_e(B)=w_e^0/(1+c_e B^2)$ with arbitrary $c_e\ge0$ gives $(a,b)=(q^{-2},1)$. This assumes field-proportional mismatch with no offset and fixed linewidth.
* A positive sum of a constant and direct terms proportional to $B^2,B^4$ gives $(1,q^4)$. This captures the rate dependence in the cross/direct proposal for the longitudinal channel at fixed temperature.
* Parallel sums of the preceding terms, even on different edges, give $(q^{-2},q^4)$. Conserved modes may differ between mechanisms, provided the combined kernel stays fixed. Positive continuous mixtures obey the same scalar inequality whenever the spectra exist.

The comparison allows mode rotation. For a common multiplier $p_B$ on the flux variance, apply it to $S_B/p_B$. A field-dependent covariance with different directions, changing couplings or clusters, coherent Larmor peaks, cancellations of offset detunings and changes of linewidth require new bounds.

## Applying the test to the published fits

We use the colored part of Table S2, $S=A/(1+(2f/\Gamma)^2)$. Its half width is $\Gamma/2$ in Hz. For fields $(20,50,80,100)$ G the reported pairs $(A,\Gamma)$ are $(97.1,0.438),(239,0.890),(309,1.301),(219.5,0.631)$ in squared micro flux quanta per Hz and inverse seconds. The fitted constant is attributed to readout. No $1/f$ extrapolation at zero field enters this test.

| Model | Fields in G | $f_2,f_1$ in Hz | $S_2(f_2)/S_1(f_1)$ | Permitted interval |
|---|---|---|---:|---:|
| Detuning | 20 to 50 | 0.4, 1 | 29.75 | 1 to 6.25 |
| Detuning | 20 to 80 | 0.4, 1.6 | 125.56 | 1 to 16 |
| Direct | 20 to 50 | 0.18, 0.0288 | 2.152 | 0.0256 to 1 |
| Combined | 20 to 80 | 1, 0.25 | 2.179 | 0.00391 to 16 |
| Combined | 80 to 100 | 1, 0.8 | 0.1616 | 0.4096 to 1.5625 |

These are values of analytic fits, not individual frequency bins. The 20–80 G data in Fig. 3a share a sweep. Allowing an overall weight change, pure detuning would need $p_{80}/p_{20}\gtrsim7.85$ for the central curves. Moving each fitted amplitude and width independently by three quoted errors in the most favorable direction still requires a factor above 7.19. In fact a single scalar cannot repair the fits. Write $r(f)=S_2(f)/S_1(f/\sqrt{ab})$. Every frequency must satisfy $a r(f)\le p_2/p_1\le b r(f)$. At 0.05 Hz the upper bound is below 6.125 even after allowing the same error box. It conflicts with the lower bound above 7.19 at 0.4 Hz.

For the last step keep $a=0.64$. The lower bound requires

$$
 b\ge \frac{A_{80}}{S_{100}(f)}
     -\frac{4f^2}{a\Gamma_{80}^2}.
$$

At 1 Hz this gives $b\ge11.86$ to rounding, versus $1.25^4=2.4414$. Alternatively keeping the combined rates requires $p_{100}/p_{80}\le0.395$ (at most 0.429 even in the same three-error box). A product spin polarization $\operatorname{sech}^2(2.8 B/1600)$ at the paper's approximate thermal scale gives 0.989 for this ratio. For the mixed model the same simultaneous test at 0.1 Hz and 2 Hz requires $p_{100}/p_{80}\ge0.4050$ and $p_{100}/p_{80}\le0.3267$ even allowing the three-error box. This sensitivity test covers only the quoted fit parameter errors. The 100 G trace used a different sweep and slope, and Fig. S5 reports some low-frequency hysteresis. Calibration drift, smoothing, subtraction of the floor and model residuals are outside those boxes. In particular the mixed model passes the listed 20–80 comparison. A repeat at 80 and 100 G in one calibrated sweep would directly address the strongest caveat.

## Which channel would affect echo?

Under the extra assumption that each fitted pole extends to all frequencies, its positive half integral is $V=\pi A\Gamma/4$. The four integrals are 33.40, 167.06, 315.74 and 108.78 in squared micro flux quanta. Integrating only 0.05–5 Hz gives 27.70, 145.72, 274.31 and 93.53. Hence the shift in the fitted slow power survives truncation. It is inconsistent with a *single* pole of fixed weight moving in frequency. Other modes could supply the weight.

For an exponential covariance $V e^{-\pi\Gamma |t|}$ in the one-sided convention, let $u=\pi\Gamma t$. The Ramsey and Hahn phase variances divided by the quasistatic Ramsey variance are

$$
 R(u)=2(u-1+e^{-u})/u^2,\qquad
 E(u)=2(u-3+4e^{-u/2}-e^{-u})/u^2.
$$

Integrate the covariance with modulation $+1$ for Ramsey and opposite half-period signs for echo. Each same-sign half contributes $R(u/2)/4$ and $E(u)=R(u/2)-R(u)$. Thus $E/R=u/6+O(u^2)$. Even the largest fitted width gives only $6.82\times10^{-7}$ or less at one microsecond. The same slow pole extrapolated to 1 MHz gives at most $1.31\times10^{-10}$ in the tabulated PSD units and rises from 20 to 80 G. Under a Gaussian approximation the slow-only Ramsey rate is $2\pi(0.026)\sqrt{V/2}$ per microsecond for the Fig. 2 slope. Double $V$ if the tabulated PSD is two-sided. These are filter estimates, not a fit to beating traces or a non-Gaussian telegraph envelope.

Consequently a fast part of the dynamics must be modeled separately from a lone slow pole to explain appreciable echo noise. Fast internal modes of the same clusters are possible. Spin-locking in Fig. 3b extends only to about 30 G, so echo saturation around 50 G cannot be equated with a measured MHz spectral plateau there. A field-resolved fast spectrum and matched low-frequency sweep remain necessary to choose between cluster reorganization, detuning and other processes.

[Calculation](check.py) · [Output](check_output.txt) · [Research record](log.md). The script checks the matrix inequality on noncommuting positive forms and independently integrates the echo filter.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
