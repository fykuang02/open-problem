# Recovering reconnection rates and winding-sector transfers from fast segments of disclination lines

[Digregorio et al.](https://arxiv.org/pdf/2307.10103) separate contractible from wrapping disclinations, measure curvature and find large differences in the activity dependence of their lengths. [Zushi and Takeuchi](https://arxiv.org/pdf/2110.00442) observe square-root approach dynamics in relaxing nematics. [Ma et al.](https://arxiv.org/pdf/2506.22785) study disclination creation. Here I give a geometry-based rate estimator for **all** local topology changes, including reconnections that preserve the number of lines. I obtain a joint curvature and normal-velocity tail, a weighted version separating winding classes and a balance for the contour lengths. These predictions are conditional on smooth core tracking, with no stochastic model of independent loops.

## Geometric hypotheses

On a periodic cube over a finite time interval let the tracked lines sweep out a compact smooth embedded two-dimensional surface in space-time, with regular slices at the endpoints. Assume time restricted to this surface has only nondegenerate critical points, at distinct times. Use at least four continuous derivatives. This is a hypothesis about the **cores**, to test on continuum simulations before applying the formulas. For example, locally a repeated largest eigenvalue of the nematic tensor with a separated third eigenvalue can be tracked by two equations. In a smooth frame of the separated two-dimensional spectral subspace require the two diagonal entries of the restricted tensor to agree and the off-diagonal entry to vanish. Rank two of their space-time differential gives a smooth surface, even when the spatial differential loses rank. No global orientation is needed.

At a critical point the two-dimensional tangent space projects isometrically into space. In a neighborhood the projected surface is a smooth spatial patch with time function $f$. Write $H$ for its intrinsic Hessian of $f$ in the spatial metric. Its two eigenvalues at the event are $a,b$ in units time/length squared. Opposite signs give a saddle that switches the pairing of four legs. Equal positive or equal negative signs give creation or disappearance of a contractible loop. Here equal signs allow unequal magnitudes. Tangencies, junctions, unresolved cores and nongeneric multiple events are outside these hypotheses.

At regular points denote the geometric normal velocity by $V$, speed by $v$, curvature vector by $\boldsymbol\kappa$ and curvature by $\kappa$. Thus any tracking velocity is first projected perpendicular to the line. In the patch one has exactly
$$
 V=\nabla f/|\nabla f|^2,\qquad
 v=1/|\nabla f|,\qquad
 D=-\boldsymbol\kappa\cdot V/v^2=H(T,T)
$$
for the unit line tangent $T$. The last equality follows by differentiating $f$ twice along the line. In particular the **signed rate of length production per unit length** is $Dv^2$, up to tangential transport. The component of curvature normal to the spatial patch is bounded there.

## A joint tail law

Use the unnormalized line-time measure $d\mu=ds\,dt$, with $ds$ arc length. For every event define
$$
 d(\theta)=a\sin^2\theta+b\cos^2\theta .
$$
For a saddle, let $m(\theta)$ be the winding label of the incident branch selected by the following rule. In principal axes of $H$ take gradient direction $(\cos\theta,\sin\theta)$. Use the post-event pairing if $d(\theta)/(ab)>0$, the pre-event pairing otherwise. The signs of $\cos\theta/a,\sin\theta/b$ locate the branch in the corresponding hyperbola. Propagate that branch around its full periodic curve to determine the winding vector up to sign. For extrema the label is zero. Null angles are immaterial. Marks may also include the limiting full contour length of that branch on that side.

For bounded continuous tests of the scalar arguments and arbitrary tests of the discrete winding label, with $x,y\ge0$ and at least one positive,
$$
\lim_{U\to\infty} U^3\int_{\{v>xU,\ \kappa>yU\}}
 F(D,m)\,d\mu
 =
 \sum_e \frac{1}{3|a_e b_e|}
 \int_0^{2\pi} F(d(\theta),m(\theta))
 \min\{1/x, |d(\theta)|/y\}^3\,d\theta. \tag{1}
$$
A zero threshold drops that constraint and replaces its quotient by infinity. $U$ here is a dimensionless scale after fixing units for both observables. For example, the speed tail coefficient per event at $x=1,y=0$ is $2\pi/(3|ab|)$. At $x=0,y=1$ the curvature coefficient is $2\pi |a|/3$ for a round extremum $a=b$ and $8|a|/9$ for a balanced saddle $a=-b$. Thresholds refer to cumulative tails sampled by length and time, not to histograms weighted uniformly by loop.

**Proof.** Away from critical points compactness bounds both quantities by the regular-level theorem. In the patch take components of $\nabla f$ in a smooth orthonormal frame agreeing with the principal axes at the event. These give coordinates by the inverse function theorem since the Jacobian there is $ab$. Write these components as $r(\cos\theta,\sin\theta)$. The area element is $(|ab|^{-1}+O(r))r\,dr\,d\theta$. By the coarea formula the measure $ds\,dt$ is this area times $r$. We have $v=1/r$, $D=d(\theta)+O(r)$, $\kappa=|d(\theta)|/r+O(1)$ and
$$
 f-f_e=\tfrac12 r^2(\cos^2\theta/a+\sin^2\theta/b)+O(r^3).
$$
Hence the rule for $m$ holds in the limit away from finitely many rays. The remote connections of the legs vary smoothly by regularity there. Near the event one may use Morse coordinates, agreeing with the indicated quadratic form to leading order, to see the local connections and convergence of branch lengths. In particular the length inside a radius $\epsilon$ is $O(\epsilon)$ uniformly by splitting the coordinate hyperbolae into monotone arcs and using a bounded chart derivative. Substitute $r=z/U$. The allowed $z$ are uniformly bounded for large $U$ and their limiting upper endpoint is the minimum in (1). Integrating $z^2$ proves the formula by dominated convergence. For zero curvature threshold the omitted angles where the limiting $d$ vanishes have measure zero.

## Estimating event counts and flow of length

A useful cancellation removes the potentially large bias toward flat saddles. With $H$ evaluated locally on the passing segment, the **number of saddles** is
$$
 \lim_{U\to\infty}\frac{3U^3}{2\pi}
 \int_{v>U}|\det H|\,{\bf1}_{\det H<0}\,d\mu. \tag{2}
$$
The projected chart exists wherever $v$ is sufficiently large. The same proof works with a test of $H$ continuous at each event. Replacing the sign test by positive or negative definiteness counts births or deaths. No ratio of unweighted curvature moments gives this cancellation in general.

There is an additional correction if the target is the number of *incident curves* of each winding type, counting each once on each side. At a saddle the angular measure on either side generally differs. For $a>0>b$, the post-event weight fraction is $p_+=2\arctan\sqrt{|b|/a}/\pi$, and $p_-=1-p_+$. Indeed $d<0$ selects the post-event angles. Opposite rays give two branches with equal angular measure on that side. Use the sign of $D/\det H$ to select the side in (2) and on that side multiply the integrand by
$$
 \frac{2}{p_\pm\,j}\,{\bf1}_{m\in B}\,g(\ell),
$$
where $j=1$ if the curve uses one local branch and $j=2$ if it uses both. Here $\ell$ is its instantaneous full length. The limit gives the sum of $g$ of limiting lengths over distinct incident curves in class $B$ on the chosen side, for continuous $g$ on the attained range. This follows because each branch carries fraction $p_\pm/2$. To identify $j$ one must track connectivity through the event neighborhood. Speed samples alone do not contain that global information.

Writing $S_B(t)=\sum_{m_i\in B} g(\ell_i(t))$, for $C^1$ tests this gives the balance
$$
 S_B(t_1)-S_B(t_0)=
 \int_{t_0}^{t_1}\sum_{m_i\in B}g'(\ell_i)
 \oint_i -\boldsymbol\kappa\cdot V\,ds\,dt+
 J_B^+(g)-J_B^-(g)
 +{\bf1}_{0\in B}g(0)(N_{\rm birth}-N_{\rm death}). \tag{3}
$$
Here $J_B^\pm$ are the corrected saddle sums. Differentiate length on each regular interval and add jumps. The integral is absolutely convergent near each event since $v^2 d\mu=O(1)\,dr\,d\theta$. For $g(\ell)=\ell$ the sum of jumps over all winding classes vanishes because the limiting union of legs is unchanged. The jump of a single sector can include an entire remote arc of length of order the box size.

At steady state take the expectation of (3) over fixed blocks and divide by their duration, assuming integrability. The left side then vanishes. One can estimate each event sum blockwise by the limits above. Interchanging high thresholds with ensemble means requires additional uniform integrability. For example, if over event samples the joint law of $(a,b)$ in units $\tau_a/\ell_a^2$ and the angular marks collapse between activities, the curvature tail coefficient **per event** scales as $\tau_a/\ell_a^2$ and the speed coefficient as $\ell_a^4/\tau_a^2$ before threshold normalization. Here $\ell_a=\sqrt{K/\alpha}$ and $\tau_a$ is an independently specified time scale. This prediction is conditional, since changes in event frequencies and line-time normalization must also be measured. In practice a finite core and frame spacing may leave no observable tail window. The event intensities, the full length law and its activity dependence in Beris–Edwards turbulence remain undetermined.

## Research record

[PC-13856](https://openrsi.foundation/openrsi-physics/commons/p/PC-013856/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy integrates joint tails in spatial and gradient angles on five quadratic patches and checks Hessian normalization, angular branch weights and the round and balanced limits.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
