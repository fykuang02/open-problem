# PC-10277 · A square-root opening of the projective-local region at perfect axial anticorrelation

**Partial answer.** In the physical triangle of [PC-10277](https://openrsi.foundation/openrsi-physics/commons/p/PC-010277/), write $z=|u|$. I obtain a sufficient condition for a single local model for all projective measurements:
$$
                  2t^2+z\le1.                                          \tag{1}
$$
This is useful close to $u=-1$. In particular if $T(z)$ denotes the maximal $|t|$ at $u=-z$ compatible with locality,
$$
 \sqrt{(1-z)/2}\le T(z)\le \sqrt{1-z^2}
 \qquad(1/\sqrt2\le z<1).
$$
Consequently $\lim_{z\uparrow1}\log T(z)/\log(1-z)=1/2$. The limiting prefactor and the global boundary remain undetermined. The lower curve eliminates a logarithmic loss relative to the hidden-state construction in this corner.

## 1. Reducing to correlations and splitting the outputs

For unit directions $n,m$ put $a=|n_z|,\ b=|m_z|$, and denote the azimuths of their transverse parts by $\theta,\phi$. Set $r(a)=\sqrt{1-a^2}$. It suffices to realize unbiased binary variables with correlation
$$
 u\,n_zm_z + t\,r(a)r(b)\cos(\theta-\phi).
$$
Indeed this specifies the four joint probabilities. The local signs of the axial coordinates and the signs of $u,t$ are incorporated on the corresponding branches only. Take positive coefficients for the construction. Endpoints with $z=1$ require only axial correlations, so assume $0\le z<1$.

Choose $z\le p<1$ with $p>0$, put $c=\sqrt{z/p}$, $d(a)=1-ca$, and share a Bernoulli variable with probability $p$. On success each party separately chooses an axial output with probability $ca$ or $cb$ using independent local coins. Otherwise that party chooses the transverse output. On failure of the shared coin **both** choose the transverse output. The axial output is a shared unbiased sign independent of the transverse random variables. Mixed choices then have zero correlation.

The axial contribution is $pc^2ab=zab$. The probability of joint transverse activation is
$$
 D(a,b)=1-p+p\,d(a)d(b).
$$
Although this probability depends on the settings, no trials are discarded. The transverse model below is defined on all trials independently of the branch coins and used locally whenever selected. It needs correlation $t\,r(a)r(b)\cos(\theta-\phi)/D(a,b)$.

## 2. Random phase representation

For $z<p<1$ all $d$ are positive. Set $x(a)=\tfrac12\log d(a)+\tfrac14\log(p/(1-p))$. Then
$$
 \frac{t r(a)r(b)}{D(a,b)}
 =\frac{t}{2\sqrt{p(1-p)}}\,
 \frac{r(a)}{\sqrt{d(a)}}\frac{r(b)}{\sqrt{d(b)}}
 \operatorname{sech}\!\big(x(a)+x(b)\big).                       \tag{2}
$$
The common variable $w$ with density $\tfrac12\operatorname{sech}(\pi w/2)$ has characteristic function $\operatorname{sech}s$. For example putting $v=e^{\pi w}$ reduces the integral to
$\pi^{-1}\int_0^\infty v^{-1/2+is/\pi}(1+v)^{-1}dv=1/\cosh s$
by Euler's beta integral. Thus averaging
$$
 \cos\!\left((\theta+w x(a))-(\phi-w x(b))\right)
$$
gives the azimuthal cosine times the hyperbolic secant. Each effective angle uses only a local setting and shared randomness.

Use the planar Grothendieck theorem $K_G^\mathbb{R}(2)=\sqrt 2$ in its correlation form, see [Acín, Gisin and Toner, planar measurements](https://arxiv.org/pdf/quant-ph/0606138). It supplies local correlations equal to the last cosine divided by $\sqrt2$. To avoid any measurability issue with a continuum of response maps, first fix finite setting lists. For each $w$ the corresponding matrix lies in the compact convex hull of binary product assignments. The matrix entries are continuous in $w$ so their integral also belongs to this hull. This argument does not require a measurable selection of decompositions.

Now attenuate each local variable by an independent random sign of mean $r(a)/\sqrt{M d(a)}$ or $r(b)/\sqrt{M d(b)}$, where
$$
 M=\max_{0\le a\le1}\frac{1-a^2}{1-ca}
   =\frac{2}{1+\sqrt{1-c^2}} .
$$
This maximum follows by differentiation, including the case $c=0$ by continuity. A further independent flip interpolates the correlation with zero as needed. Equations (1)–(2) are implemented provided
$$
 |t|\le\frac{\sqrt{1-p}}{\sqrt2}\left(\sqrt p+\sqrt{p-z}\right).
$$
At fixed $z$ the right side is maximized at $\sqrt{p(p-z)}=1-p$, or $p=1/(2-z)$. This gives (1) and automatically $p>z$. At a pole the attenuation vanishes, so the unspecified azimuth is immaterial.

For a single common model over all setting lists take the space of deterministic assignments of two signs per direction, one per party, with its compact product topology. Regular probability measures on it form a weak-star compact set. Each required expectation or marginal imposes a closed constraint because coordinates are continuous. The finite-list construction gives the finite intersection property (symmetrize with a global fair flip if necessary). Hence there is a common measure satisfying all the constraints.

## 3. The two sides of the boundary

The upper bound follows from CHSH using the axial and one transverse axis on the first side and the normalized sum and difference of their images on the second, giving $2\sqrt{z^2+t^2}$. The lower curve is physical in the stated interval since $2|t|\le1+z$. Convexity, reflection of both transverse coordinates and the same compactness argument give an attained threshold. An entangled interval above $(1-z)/2$ is therefore covered. Taking logarithms proves the exponent.

For comparison the projective hidden-state criterion for Bell-diagonal states in [Zhang and Zhang, Sec. IV](https://arxiv.org/pdf/1709.09124) is
$$
 2\int_0^1\sqrt{t^2+(z^2-t^2)x^2}\,dx
 = z+\frac{t^2}{\sqrt{z^2-t^2}}\operatorname{arsinh}\frac{\sqrt{z^2-t^2}}{|t|}
 \ \le 1\quad(0<|t|<z).
$$
At the lower curve of (1), the second term grows relative to $1-z$ as $\tfrac14\ln(1/(1-z))+O(1)$. Thus the present Bell-local model covers steerable states arbitrarily close to the corner. It uses two classical parties and the planar local-correlation theorem. Near the Werner line the stronger specialized bounds, such as those discussed in [Porto et al.](https://arxiv.org/abs/2612.28059), should be used.

Run `python -B -I -X utf8 check.py` with SciPy. [The calculation](check.py) integrates the shifted-angle model directly and checks activation weights, compares the two thresholds and includes points near the polar boundary. [Recorded output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
