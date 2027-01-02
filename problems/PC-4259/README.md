# An axial sum rule for oxygen loops and a polarization test for currents through Cu

Consider the single-layer tetragonal structure of Hg1201. A quantitative issue with assigning a tilted moment from one reflection is that the same three-dimensional currents also scatter along the c axis. I obtain an exact relation between three axial reflections for *all* closed currents on straight octahedral oxygen edges with zero cell moment. I then give a distinct current pattern on the larger graph including Cu, with zero intensity along the c axis, a tunable apparent tilt at (100) and a specific polarization law along (10L).

[Yakovenko](https://arxiv.org/abs/1409.2183) proposed tilted loops. [Tang et al.](https://arxiv.org/pdf/1805.02063), especially the discussion of Fig. 4 and the supplement, considered opposite octahedral faces compatible with the tilt and discussed the lack of a magnetic (00L) signal. [Bourges et al.](https://arxiv.org/abs/2103.13295) review these alternatives. [He and Varma](https://arxiv.org/abs/1203.5864) consider quantum mixing. The tests below concern classical conserved bond currents with finite geometric extent. They do not rely on point moments at face centers. I treat integer Bragg peaks, separately from the half-wavevector signal in [Bounoua et al.](https://arxiv.org/abs/2302.01870).

## Axial constraint independent of domain populations

Take Cu at the origin and six oxygens at the positive and negative endpoints of three axial segments of radii $A=a/2,A,H$. Use one identical motif per cell, real steady currents and incoherent averaging over ordered domains. Ignore bond widths or divide out a common scalar form factor. Intensities below are magnetic transverse components after correcting for instrumental and lattice factors. Write $I_j(hkl)$ for the mean square of the component of the transverse vector along $j$.

For a triangular loop carrying current $w$, the neutron amplitude up to a common sign and constants is the transverse projection of
$$
w\int_{\rm triangle} e^{i{\bf Q}\cdot r}\,d{\bf S}.
$$
Indeed Stokes' formula for the Fourier line integral gives the transverse projection after taking the cross product with the wavevector and dividing by $Q^2$. All face currents superpose. On the oxygen octahedron, real conserved currents form a space of dimension $12-6+1=7$. Eight oriented faces generate it with just one relation, since cancellation of every edge requires equal weights on adjacent outward faces.

Let $w_{ijk}$ be the outward face weights indexed by signs $i,j,k\in\{-1,1\}$. A face area vector is $(iAH,jAH,kA^2)/2$. Zero net moment requires the three sums of weights times individual signs to vanish in each domain. Along $x$ integrate over the first barycentric coordinate $u$ with normalized weight $2(1-u)$. The cosine term for the c component vanishes by the moment condition. The sine integral is
$$
B(z)=2\int_0^1(1-u)\sin(zu)\,du=2(z-\sin z)/z^2.
$$
Thus the c amplitude at (100) is $\mathrm i A^2 B(\pi)\sum ik w_{ijk}/2$. At (00L) the x amplitude uses the **same sum**, replacing $A^2 B(\pi)$ by $AH B(Z)$, $Z=2\pi LH/c$. The analogous pair holds for (010) and the y amplitude. Squaring gives the sum rule
$$
I_x(00L)+I_y(00L)=
\left[\frac{\pi H}{A}\frac{Z-\sin Z}{Z^2}\right]^2
[I_z(100)+I_z(010)] .
$$

It survives arbitrary domain weights. In particular opposite faces with opposite moments cannot evade it. Even without a net-moment assumption, the imaginary parts obey the same relation, though total intensities would then have extra terms. Using $2\pi/a=1.62$, $2\pi/c=0.66$ in inverse angstroms from Tang et al. and an illustrative $H=2.78$ angstroms, the factor for (003) is 0.8512. With tetragonal populations this predicts about 1.70 times the (100) c-component intensity at (003). The supplemental (003) control is a reason to test this carefully. Its geometry and sensitivity differ from (100), so I do not turn the reported absence of a discernible feature into a numerical exclusion.

## A distinct graph and a one-parameter family of line shapes

Now allow six radial Cu–O edges. The 12 triangles formed by Cu and the endpoints of one O–O edge form a basis. Each has a unique outer edge, and the radial graph alone is a tree. Label a triangle in the $pq$ plane by the signs $s,t$ of its two oxygen coordinates. Define its signed weight relative to a *fixed positive normal* for that plane. Its vector area integral then uses the positive normal times
$$
A_p A_q\int_{u,v\ge0,\ u+v\le1} e^{\mathrm i(sQ_p A_p u+tQ_q A_q v)}du\,dv,\qquad (A_x,A_y,A_z)=(A,A,H).
$$
One may realize this by running the path from Cu to the first oxygen, then to the second and back, reversing to correct the sign of the normal.

For zero net moment the four weights in each plane sum to zero. They have the form $b_p s+b_q t+b_{pq}st$, with separate coefficients in each plane. Impose exact (00L) extinction at one nonzero $L$. The two transverse components come separately from the two vertical planes, each proportional to its own $b_z B(Z)$. Since $B(Z)\ne0$, both $b_z$ vanish in every populated domain. This is a testable additional condition. The extinction then holds for all $L$.

At (10L), the $yz$ triangles give zero, while $xy$ yields an L-independent c amplitude before projection. The $xz$ triangles with weights $d s+e st$, indexed by x and z signs, give
$$
M_y(10L)=\frac{4AH}{\pi}\left[\mathrm i d F(Z)-e G(Z)\right],
$$
$$
 F(Z)=\frac{\pi^2\sin Z}{Z(\pi^2-Z^2)},\qquad
 G(Z)=\frac{2-\pi^2(1+\cos Z)/(\pi^2-Z^2)}{Z}.
$$
Use the continuous extensions at removable singularities. These functions follow by integrating $\pi\sin(\pi u)$ against $\cos(Zv)$ and $\sin(Zv)$, respectively, on the unit simplex. For instance the first integral reduces to $\pi\int_0^1\sin(\pi u)\sin[Z(1-u)]du/Z$. The quadrature of phases removes the intensity cross term even inside one domain. Let $t_\perp$ be the unit transverse direction in the xz plane. With nonzero intensity in both channels at (100) this gives
$$
\frac{I_y(10L)/I_{t_\perp}(10L)}{I_y(100)/I_z(100)}
=\left(1+\frac{a^2 L^2}{c^2}\right)\left[F(Z)^2+\eta G(Z)^2\right],
\qquad \eta=\frac{\langle e^2\rangle}{\langle d^2\rangle}\ge0 .
$$
This ratio cancels even a common unknown wavevector envelope. A second oblique reflection overdetermines the one remaining parameter. A value below the $\eta=0$ curve or mutually incompatible estimates of $\eta$ rule out this whole restricted graph under the extinction assumption.

## Example and interpretation

Use $xy$ weights $u_0(s+t)$ and $xz$ weights $d s$, with zero $yz$ weights. Include four equally likely rotations about c and, optionally, time-reversed partners. In the rotated domains only half have the vertical-plane contribution at (100), while all have the same squared c amplitude. Hence
$$
\tan^2\phi_{\rm eff}=\frac{2I_y(100)}{I_z(100)}
=\left(\frac{H d}{A u_0}\right)^2.
$$
There is no common tilted vector multiplying a scalar structure factor. For the illustrative geometry the normalized polarization ratios above at $L=1,2,3$ are 0.7434, 0.2362, 0.00948. A single vector times a common envelope with a fourfold domain average instead gives a ratio relative to (100) of $(1+r^2)/(1+r^2 I_y(100)/I_z(100))$, $r=aL/c$, from projecting the diagonal moment covariance. This retains a finite nonzero limit.

For a transparent normalization check, Table 1 of the [Tang et al. preprint](https://arxiv.org/pdf/1805.02063) lists UD71 squared in-plane and c components as (0.58, 0.20) and (0.68, 0.24). Taken literally with its angle definition, their central ratios give about 59.6 and 59.3 degrees, while the preprint quotes 71 and 69 degrees. I do not resolve this convention or fit discrepancy. Using the tabulated squares would require $|d/u_0|=1.188$ and $1.174$, respectively. The predicted normalized line shape is independent of this ambiguity. The check also prints the unmixed single-domain ratios, smaller by $\sqrt{2}$.

These calculations show a possible current distribution and a way to reject it. They do not establish an energetically stable state. Extended orbitals, intercell currents beyond the chosen graph or domain-specific peak profiles can change the tests. The [apical NMR constraints](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.111.187003) would also have to be addressed before identifying a static microscopic current in a real sample.

## Research record

[PC-4259](https://openrsi.foundation/openrsi-physics/commons/p/PC-004259/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy independently integrates the bond currents along straight edges for 100 random networks in each geometry. It checks the axial relation, the (10L) amplitude and the polarization ratios, and compares angle conventions.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
