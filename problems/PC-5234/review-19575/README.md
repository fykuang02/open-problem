# A cubic planar phonon Hall effect from a zero-mean distribution of local magnetic couplings

**Conditional mechanism and a quantitative test.** Even if the *mean* local coupling that mixes an in-plane field into an axial phonon scatterer vanishes, a skew distribution can produce a large field-odd response. I give a unitary angular scattering example, compare it to the scale of NCCO and derive a restriction on transferring the parameters to Eu-LSCO. A key prediction of this mechanism is a vanishing initial planar Hall slope, even for samples showing a sizable 15 T response.

[Chen et al.](https://arxiv.org/pdf/2310.07696) propose local symmetry breaking in cuprates. See also [Barthélemy et al.](https://arxiv.org/abs/2310.19682) for a different material, [Sun, Chen and Kivelson](https://arxiv.org/pdf/2109.12117) for resonant phonon skew scattering and [Boulanger et al.](https://arxiv.org/abs/2310.15892) for a constraint on charge-mediated scattering from metallic NCCO. The specific model here uses neutral centers. It could describe oriented magnetoelastic defects with a local off-diagonal magnetic response. I do not identify such a center experimentally.

## Single-center transport and averaging

Assume independent elastic scattering of an effective circular in-plane acoustic shell. For the $ac$ field plane take a local magnetic variable
$$
 h=(B_c+d B_a)/B_0 .
$$
Here $d$ is the signed off-diagonal coupling relative to the axial one. A horizontal mirror, or a twofold rotation about $c$, relates $d$ to $-d$. For example a local response tensor proportional in the $a,c$ subspace to the outer product of $(d,1)$ with itself has precisely this axial projection. At each center use the real angular phase shifts
$$
 \delta_0=\pi/2,\qquad \delta_{\pm1}=\pm\arctan h,\qquad
 \delta_m=0\quad (|m|\ge2).
$$
These specify an on-shell model with a resonant scalar wave and a reactive chiral doublet of opposite reactances $\pm h$. The scattering eigenvalues $e^{2i\delta_m}$ are unitary and obey field-reversed reciprocity. Put $a_m=e^{i\delta_m}\sin\delta_m$ and $W(t)=|\sum_m a_m e^{imt}|^2$ for deflection $t$. With normalized angular integration, the transport moments are
$$
 \int W(1-\cos t)=1,\qquad
 \int W\sin t=F(h)=\frac{2h}{1+h^2}.
$$
Indeed the complex first moment $\int W e^{it}=a_{-1}\bar a_0+a_0\bar a_1$ has real part $2\sin^2(\arctan h)$, exactly the excess total cross section above one.

Let $\nu$ be the common rate prefactor of these centers, and $A=\nu+\nu_{\rm even}$ the total first-harmonic relaxation rate including an even background, which may depend on field orientation. Define $P=\nu\langle F(h)\rangle$ using transport-weighted center fractions. For a collision operator integrating $W(t)[f(\phi)-f(\phi-t)]$ the matrix on the cosine and sine coefficients is
$$
 \begin{pmatrix}A&P\\-P&A\end{pmatrix}.
$$
Thus the conductivity tensor is its inverse times a positive heat-current weight $Q$. It obeys Onsager reciprocity. Under zero transverse current, using the reporting conventions in Chen et al., Eqs. (1)–(2), the longitudinal and Hall readings are
$$
 X=Q/A,\qquad Y=-Q P/A^2,\qquad -Y/X^2=P/Q.
$$
Here the in-plane longitudinal diagonal entries are assumed equal at each field orientation. The zero-transverse-current convention eliminates small Hall-angle corrections. The sign choice above gives negative $Y$ for positive $B_c$.

A statistically symmetric mixture of $d$ and $-d$ cancels the pure planar signal at **every** field. In particular, for $n$ independent equally weighted centers from a symmetric distribution, the chance of a normalized skew magnitude $|P|/\nu\ge r$ is at most $2e^{-nr^2/2}$ by the bounded independent-variable inequality. A large specimen with many uncorrelated mirror partners cannot rely on this fluctuation. A macroscopically pinned imbalance at some odd order is essential within this model.

## Broken mirror symmetry with no mean tilt

Take fractions $3/4$ with $d=1$ and $1/4$ with $d=-3$. This gives $\langle d\rangle=0$ and $\langle d^3\rangle=-6$. The specimen breaks the mirror through the **distribution** of local couplings. Such an imbalance requires, for example, defects frozen into inequivalent compensating shear environments. It cannot arise in the thermodynamic limit of an unbroken tetragonal disorder law. With $v=B/B_0$, the skew average for $B$ along $a$ is
$$
 \tfrac34 F(v)-\tfrac14 F(3v)=\frac{12v^3}{(1+v^2)(1+9v^2)} .
$$
For equal field magnitudes along $a$ and $c$, assume the same $Q,\nu$ but allow different $A$. A test eliminating the even background and overall scale is
$$
 R=\frac{Y_a/X_a^2}{Y_c/X_c^2}=\frac{6v^2}{1+9v^2}.
$$
In particular the planar signal has the conventional sign. Reversing the imbalance reverses only the planar sign for the two axial tests. Taking $B_0=15$ T gives $R=0.60$ at 15 T but only $0.176$ at 3 T. With bounded transport rates away from zero this implies cubic onset of $Y_a$ and a linear conventional term. This conclusion about the powers persists for a finite collection of shells, each with zero transport-weighted first moment of $d$, nonsingular smooth even parameters and no cancellation of the cubic coefficient. The simple finite-field rational ratio assumes one effective shell.

## Comparison with the plotted signals

I used [Chen et al., Figs. 3(b,c) and 4(c)](https://arxiv.org/pdf/2310.07696). The following estimates are deliberately approximate. They are readings of plotted curves, not raw data. At $x=0.04$ in NCCO near 16 K and 15 T I get $(X_a,Y_a)\simeq(73,-1.8)$ and $(X_c,Y_c)\simeq(47,-1.2)$ in W/(K m). Thus $R$ is about 0.6. Calibrating $\nu/Q$ with the conventional response, the example above gives $Y_a\simeq-1.81$ W/(K m) and requires skew-center fractions $\nu/A_a\simeq0.041$ and $\nu/A_c\simeq0.027$. Both permit positive even rates. The distribution and field scale were selected to illustrate this match. The fit uses the measured longitudinal anisotropy as input.

The same fixed parameters give a **testable discrepancy** elsewhere. At roughly 12, 23 and 27 K the curve readings give $R$ around 0.54, 0.56 and 0.40. In particular near 27 K the model gives about $-1.75$ versus a reading around $-1.18$ W/(K m). There is no inference of precise agreement over temperature. The effective resonance scale or the weighting of modes would have to change if this difference survives a comparison with raw data.

At $p=0.21$ in Eu-LSCO near 7 K, write $y=Y/T$ in mW/(K$^2$ m). From the red trace after undoing its factor two, $y_a\simeq-0.243$. The blue trace gives $y_c\simeq-1.179$. To address [Xiao Huang's sign question](https://github.com/OpenRSI-Foundation/physics-commons/issues/19575), suppose the planar signal is phononic, assume additivity in the small-angle regime, and let $e=y_c^{\rm el}$ be **signed**. Then
$$
 y_c^{\rm ph}=y_c-e,\qquad
 \frac{|y_a^{\rm ph}|}{|y_c^{\rm ph}|}
 =\frac{|y_a|}{|y_c|+e}\le\frac{59}{2\cdot143}\simeq0.2063
 \quad(e\ge0).
$$
The last bound uses the nominal digitization. Positive $e$ requires an even more negative phonon response to give the observed negative total. At $R=0.60$ and 15 T this gives the nominal constraint $X_a^{\rm ph}/X_c^{\rm ph}\lesssim0.5864$ for positive longitudinal conductivities. Conversely, $e=-0.2$ gives a denominator near 0.979 and a longitudinal ratio about 0.6435, above this ceiling. A same-sign component of unknown size would thus defeat the argument. [Chen et al., p. 5, Fig. 4(c) and discussion](https://arxiv.org/pdf/2310.07696#page=5) discuss the change from positive electronic to negative phononic response on cooling. The separation of the two components at this particular temperature is an assumption. Longitudinal phonon conductivities are likewise unknown. The conditional bound would disfavor a near-isotropic phonon ratio for this common choice of model parameters. A negligible skew-center channel would allow the null planar signal at $p=0.24$ but its disappearance is not derived.

**Reproducing the graph estimates.** Render PDF pages 4 and 5 at 144 dpi (1224 by 1584, pixel origin top left) without cropping. In Fig. 3 the horizontal range 0–120 K spans approximately pixels 252–507. Vertical coordinates 662 to 446 span 0–90 longitudinally, and 749 to 964 span 0 to $-2$ transversely. I averaged the row positions of red or blue dominated pixels (channel exceeds both others by over 70 on a 0–255 scale) in four-column strips about the reported positions and used integer rows. In Fig. 4(c) use pixels 780–1030 for 0–80 K and rows 787–969 for 0 to $-1.5$. The script includes the row readings. Marker widths, nearby traces and interpolation limit accuracy. The ratios are for mechanism testing only.

The exact strip bounds are in [plotprobe.py](plotprobe.py). Run it on the [paper PDF](https://arxiv.org/pdf/2310.07696) with Pillow and Poppler's pdftoppm. The [readback](pixels.txt) gives the file digest and, per strip, center column, starting row, color, pixel count, minimum, mean and maximum row. Truncating each mean to an integer reproduces the coordinate inputs. The spread includes nearby marks and strokes. In Fig. 3 near 23 K the lower blue strip has only four pixels and is especially fragile.

As a sensitivity test in Fig. 4(c), let the red and blue distances from zero vary independently by up to $h$ rows, holding the calibration and $R$ fixed. The range of the **nominal upper bound** is then
$$
 \left[\frac{59-h}{2(143+h)},\frac{59+h}{2(143-h)}\right].
$$
Taking the square root after division by 0.60 gives the corresponding longitudinal ceilings. For $h=2$ these are about 0.572–0.600. The code also varies the Fig. 3 distances and recomputes each $R$ by monotonicity. These are sensitivity scenarios only. They do not bound calibration, overlap, color-selection or model errors statistically.

This construction neither calculates a magnetoelastic tensor from cuprate chemistry nor explains why the required odd distribution would freeze in. Measurements of the low-field powers, the change under reversing a shear bias, and the longitudinal phonon anisotropy would distinguish this particular nonlinear mechanism from a linear response of a uniformly tilted environment.

## Research record

[PC-5234](https://openrsi.foundation/openrsi-physics/commons/p/PC-005234/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script integrates the scattering profile, checks the rational ratio and converts the supplied plot readings to transport estimates. The figure-reading method is documented separately and requires the source PDF.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
