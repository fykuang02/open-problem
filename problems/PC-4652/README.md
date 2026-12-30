# Signed basin jumps, shear dilatancy and the entropy inferred from jamming density

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4652](https://openrsi.foundation/openrsi-physics/commons/p/PC-004652/).

## A mechanical control for the entropy comparison

Take the *endpoint of decompression* at each imposed simple shear $\gamma$, with shear held fixed during decompression. Let $V_s$ be the sum of sphere volumes, $v=V_j/V_s=1/\phi_j$, and $d$ the dimension. Use isotropic cell rescaling for decompression or its equivalent with a common particle scale. Distinguish $V_j$ from the actual constant volume during shear. Assume that on each smooth endpoint branch the contact constraints are differentiable equalities for fixed sphere diameters after conversion to the rescaled cell. Assume positive compressive equilibrium force weights $f_e$ on those contacts, for example normalized limiting forces as pressure goes to zero. These weights are *not* the vanishing raw endpoint forces.

For branch lengths $\ell_e$ and contact normals $n_e$, let $\Sigma=\sum_e f_e\ell_e n_e n_e^T/V_j$ and $P={\rm tr}\,\Sigma/d$ in a compression-positive convention. The first variation of contact length is
$$
 0=n_e\cdot(u_j-u_i)+\ell_e\left[n_{e,x}n_{e,y}+\frac{1}{d}\frac{d\log v}{d\gamma}\right].
$$
Here $u_i$ denotes the nonaffine displacement per unit strain and the simple shear direction is $x$ with gradient $y$. Weighting and summing kills the nonaffine term by force balance. Thus $v'=-v\Sigma_{xy}/P$. For finitely many jumps on an interval with absolutely continuous pieces, this gives the observable residual
$$
 D(\gamma)=v(\gamma)-v(0)+\int_0^\gamma v(s)\frac{\Sigma_{xy}(s)}{P(s)}\,ds
          =\sum_{0<s\le\gamma}\Delta v_s .
$$
Both the stress ratio and the volume in the integral refer to **decompressed** states. In particular $|\Sigma_{xy}/P|\le d/2$ from positivity. If the ratio is measured with an absolute error $\epsilon$ on smooth pieces, the integral error due to that measurement alone is bounded by $\epsilon\int_0^\gamma v\,ds$. Missing branches or jumps require a different error estimate. A continuous drop in $\phi_j$ on an uninterrupted single family can have $D=0$. Conversely, switches at identical volume are invisible to $D$.

## Signed jumps, steady shear and identifiability

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14015#issuecomment-8208690498) pointed out the danger of assuming positive jumps. Consider positive shear and a compression-positive convention in which resisting shear corresponds to $\Sigma_{xy}/P<0$. If $v$ is stationary in mean while $E[v\Sigma_{xy}/P]$ is strictly negative, the expected net jump on an interval equals the integral of that negative quantity. Even a decreasing $\phi_j$ can coexist with a negative cumulative jump if smooth dilation more than compensates it. [Peyneau and Roux](https://arxiv.org/abs/0802.1502) report finite macroscopic friction at nearly constant solid fraction in quasistatic shearing of frictionless beads. This motivates checking for such compensation. Their steady-shear protocol is not the decompressed endpoint measurement on the fixed-volume annealed ensemble. I infer no jump sign from their data.

### One-time domain model with either sign

For a given parent, partition $N$ particles into $M=N/n_0$ domains. The following coarse assumptions are intended for the initial loss of memory.

- A domain switches once at a quenched random strain threshold. Let $q(\gamma)$ denote the probability of switching by strain $\gamma$, independently measurable via overlap loss. On switching choose uniformly one of $m$ variants. First assume iid domain histories.
- Each switch changes $v$ by $\lambda/M$ where $\lambda$ is a fixed **signed** parameter. The smooth part $b(\gamma)=v(0)-\int_0^\gamma v\Sigma_{xy}/P\,ds$ is common across replicas, with $b+\min(0,\lambda)>0$. The common background and constant jump law are hypotheses to test by measuring endpoint volumes and stresses, without using entropy estimates.
- All label vectors are mechanically admissible and distinct at this resolution. Within-label multiplicity per particle is strain independent. Count only entropy changes due to the labels.

For $K$ switched domains the residual is $D=\lambda K/M$. The predicted mean density is the binomial average of $1/(b+\lambda K/M)$ and tends to $1/(b+\lambda q)$. In the limit $\phi_j$ falls relative to its initial value exactly when $b-v(0)+\lambda q>0$. Nothing requires $\lambda q$ to be positive. For $\lambda\ne0$ one may compare $E[D]/\lambda$ with overlap loss and test $\operatorname{Var}D=\lambda^2 q(1-q)/M$. For $\lambda=0$ the residual cannot diagnose switching at all.

At given $K$ there are $\binom{M}{K}m^K$ labels. Stirling's formula at $K/M\to q$ gives the typical switched-fraction shell complexity increment per particle, equal to the limiting sampled Shannon increment,
$$
 \Delta s(q)=\frac{H_2(q)+q\log m}{n_0},\qquad
 H_2(q)=-q\log q-(1-q)\log(1-q).
$$
Logs are natural. Growth turns over at $q=m/(1+m)$ for either sign. For a common nonzero jump and small $q$, the limiting residual and $\lambda$ have the same sign. Thus the expression is $|D|[1+\log(m|\lambda|/|D|)]/(|\lambda| n_0)+O(q^2)$. For $\lambda=0$ all $K$ share one volume, and a switched-fraction shell cannot be reconstructed as a volume shell.

For $\lambda\ne0$ let $\bar v_s=V_s/N$ and $\nu=V_j/N$ at fixed $\gamma$. Differentiating the shell entropy at fixed $b$ yields
$$
 X^{-1}=\frac{\log[m(1-q)/q]}{n_0\lambda\bar v_s},
 \qquad
 \frac{\operatorname{Var}V_j}{N}
 =n_0(\lambda\bar v_s)^2q(1-q)
 =-\left(\frac{\partial^2 s}{\partial\nu^2}\right)^{-1}
$$
for $0<q<1$. In particular the entropy-versus-volume slope reverses sign under jump reversal. This is a prediction about **endpoint** volumes. Local Voronoi fluctuations in the driven sample require a conversion and checks on correlations and smooth drift. Compare the equilibrium calibration $s_{\rm cal}$ at $1/(b+\lambda q)$ and $1/b$ to quantify how much inferred entropy can be attributed to the jump part alone.

### Opposite jumps on different domains

More generally split the $m$ equiprobable variants into $m_+$ with jump $+\ell/M$ and $m_-=m-m_+$ with jump $-\ell/M$, $\ell>0$. Write $\delta=(m_+-m_-)/m$. The switched-fraction entropy above is unchanged. Directly summing the independent signed indicators gives
$$
 E D=\ell q\delta,\qquad M\operatorname{Var}D=\ell^2(q-q^2\delta^2),\qquad
 q=\big[M\operatorname{Var}D+(E D)^2\big]/\ell^2 .
$$
The limiting density is $1/(b+\ell q\delta)$ if $b>\ell$. In particular at equal variant counts the mean residual vanishes for all $q$ while the variance still predicts overlap loss given a calibrated $\ell$. The fixed-$K$ complexity is then generally **not** a volume-shell complexity. Nor can the one-way model with bounded cumulative residual sustain indefinite stationary flow with nonzero mean $v\Sigma_{xy}/P$. Such a regime would require renewed switches or a failure of the endpoint hypotheses.

## An upper bound surviving correlated switches

Allow arbitrary label correlations and variant biases while retaining one-way switching and a fixed parent. Let $L_i$ denote the full label of domain $i$ and $q$ the mean fraction switched, measured by label changes (equivalently $E[D]/\lambda$ for a single nonzero jump size). For any disjoint pairing $\mathcal P$ of some domains,
$$
 \frac{H(L_1,\dots,L_M)}{N}
 \le \frac{H_2(q)+q\log m}{n_0}
 -\frac{1}{N}\sum_{(i,j)\in\mathcal P} I(L_i;L_j).
$$
Group pairs in the subadditivity inequality, expand each joint entropy into marginal entropies minus mutual information, bound each variant entropy by $\log m$, and use concavity of $H_2$. Even mutual informations of the binary switch indicators give a valid weaker penalty by data processing. For identical laws within independent locked pairs with equal full labels the entropy is halved at the same mean residual, attaining the displayed bound for the natural pairing with uniform variants. This illustrates why sampled entropy need not coincide with the logarithm of the number of mechanically available states.

## Scope and prior work

The jump budget assumes piecewise regular zero-pressure endpoints. The independent-domain law requires measuring the domain statistics in the simulated spheres. It predicts a coarse configurational entropy relative to a parent. Mapping labels to physical basins and matching a local-volume estimator need independent checks.

[Pan et al.](https://arxiv.org/abs/2306.13416) review shear jamming. [The entropy study, Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9159571/) motivates two indirect entropy estimates. The continuous stress relation builds on [Chen et al.](https://arxiv.org/abs/1804.10962). See also [jamming memory](https://doi.org/10.1007/s10035-016-0624-2) and [inhomogeneous replica theory](https://arxiv.org/abs/2508.21639). The added test isolates the jump contribution before comparing the domain count, sampled entropy and volume fluctuations.

The original submission reported no prior solution found at the time of its initial search.

## Check

Run `python -B -X utf8 check.py` with the Python 3 standard library. Compare [saved output](check_output.txt). The program explicitly enumerates domain configurations, checks the entropy curve and volume variance, verifies the correlation penalty for locked pairs and tests the smooth plus jump decomposition on a prescribed trajectory. It enumerates positive, negative, zero and mixed jumps.
