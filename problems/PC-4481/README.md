# A four-replica estimator that isolates the zero-coupling sector of a spin glass

**Partial result for PC-4481.** I give a positive-temperature observable for the disconnected excitation-field density, including its subtraction. Its disorder mean converges as $T\downarrow0$ in each finite volume. For bimodal bonds and independent Gaussian fields, the error per pair is $O((1+N)T)$, uniformly on graphs of $N$ spins with fixed field variance. For Gaussian bonds and a fixed positive uniform field I use local probes and control the error to the probe-smoothed target. The method gives a direct test of $\bar\eta$ under zero-temperature scaling. It does not assume temperature irrelevance, and does not establish it.

[Angelini, Palazzi, Parisi and Rizzo](https://arxiv.org/pdf/2502.21089) (APPR, Eq. 5, SI Eq. S31 and conclusion) separate a **signed excess at exactly zero effective coupling** from a regular sector. They discuss indirect inference via $\eta,\theta$ and the difficulty of obtaining the former sector from thermal correlations. See also the [long-range version](https://arxiv.org/abs/2602.03488). [Xiao Huang's #6108](https://github.com/OpenRSI-Foundation/physics-commons/issues/6108) discussed susceptibility ratios. The [assessment](https://github.com/OpenRSI-Foundation/physics-commons/issues/6108#issuecomment-8056963708) identified the missing independent estimator. I address that point by building a filter from four independent thermal samples at common disorder.

## Observable

With $k_B=1$, write the energy with minus signs for field and exchange. On a finite graph and distinct sites $i,j$ let the constrained ground energies be
$$
 E_{ab}=C-u a-v b-Jab,\qquad a,b=\pm1.
$$
These are the minima with the two spins prescribed. Define $H_i$ by the analogous one-site minimum $C_i-aH_i$ with all other spins free. Up to the field sign convention, the target is the zero-field value of the signed measure
$$
 \mathcal D_{ij}(du,dv)=\Pr((u,v)\in(du,dv),J=0)
 -\Pr(H_i\in du)\Pr(H_j\in dv).
$$
The first term is unnormalized in the coupling event. In particular the second term uses **one-site** fields, not the two-site coefficients at unrestricted $J$.

At positive temperature let $p_{ab}$ be the Gibbs pair probabilities and $p_i^\pm$ the one-site probabilities. Use square brackets for disorder average. Set
$$
 R_{ij}(T)=\frac{144}{T^2}\left[\prod_{a,b}p_{ab}\right],\qquad
 Q_i(T)=\frac{2}{T}[p_i^+p_i^-],\qquad
 D_{ij}^{(T)}=R_{ij}(T)-Q_i(T)Q_j(T).
$$
The product in $R$ is the probability that four labeled replicas visit the four different pair states in one specified order. Equivalently, divide by 24 the probability that $\sum_{r=1}^4 s_i^r,\sum_{r=1}^4 s_j^r,\sum_{r=1}^4 s_i^r s_j^r$ all vanish, by inverting the four pair counts. The subtraction uses independent disorder averages. Using two disjoint disorder samples for the two factors avoids product bias.

First use fixed-magnitude bimodal bonds and iid Gaussian site fields of fixed positive variance, as in one ensemble of APPR. Conditional on all disorder except the two probed fields $h_i,h_j$ of density $g$, we have $u=h_i+U,\ v=h_j+V$ and $J$ independent of those fields. Similarly $H_i=h_i+B_i$ when omitting only $h_i$. Then
$$
 D_{ij}^{(T)} =
 [\mathbf 1_{J=0}g(-U)g(-V)]-[g(-B_i)][g(-B_j)]+O((1+N)T)
 =\mathcal D_{ij}(0,0)+O((1+N)T).
$$
Here the last notation denotes a continuous density. The estimate is for the disorder mean, not a bound on the number of samples needed.

## The filter

Replace minima by restricted free energies $F=-T\log Z$ and denote the resulting coefficients by subscripts $T$. The two omitted fields still enter additively. At $x=(h_i+U_T)/T,\ y=(h_j+V_T)/T,\ c=J_T/T$, the product inside $R$ is
$$
 K_c(x,y)=[2e^c\cosh(x+y)+2e^{-c}\cosh(x-y)]^{-4}.
$$
At $c=0$ this is $\mathrm{sech}^4 x\,\mathrm{sech}^4 y/256$, with integral $1/144$. Also $|\partial_c K_c|\le4K_c$ and
$$
 \iint K_c(x,y)\,dx\,dy\le C e^{-2|c|}.
$$
Indeed use the weighted geometric mean of the two summands with weights $3/4$ on the term with growing exponential and $1/4$ on the other, then change coordinates to $x+y,x-y$. The resulting hyperbolic secant powers 3 and 1 are integrable. Thus the kernel integral is uniformly Lipschitz in $c$ in $L^1$. The single-spin kernel $2p_i^+p_i^-=\mathrm{sech}^2((h_i+B_{i,T})/T)/2$ has unit mass in its scaled argument.

Integrating over the two fields cancels $T^{-2}$. With $M=\|g\|_\infty$ and $L=\|g'\|_\infty$, replacing $J_T$ by $J$ costs at most $C M^2[|J_T-J|]/T$ in the average. On $J\ne0$ the remainder costs at most $C M^2[\mathbf1_{J\ne0}e^{-2|J|/T}]$. On $J=0$ the finite first moment of $144K_0$ bounds the error by $C ML(T+[|U_T-U|+|V_T-V|])$. For $Q_i$ the analogous error is $CL(T+[|B_{i,T}-B_i|])$, and $|Q_i|\le M$.

## Uniform finite-volume estimates

The following two estimates treat both APPR ensembles. Let $m$ bound the number of independent continuous disorder variables of bounded densities $\le B$ (unfixed site fields in the first case, all bonds in the second). In the second case take a connected graph with iid Gaussian exchanges and fixed uniform field $h>0$. Include at least one pinned spin in each constrained calculation.

* For each constrained sector the expectation of $(E-F)/T$ is at most $C BmT$. Indeed $(E-F)/T$ is nonnegative and at most the Gibbs entropy because the mean energy is at least the minimum. For random fields, the vector of unpinned spins specifies the configuration. For random bonds, the edge products specify it given a pinned spin by connectedness. Entropy is bounded by the sum of marginal binary entropies of the corresponding signs. Conditional on other disorder, either the sign is forced or its marginal is logistic with log odds $2(w-w_*)/T$, where $w$ is its own independent disorder variable and $w_*$ does not depend on it. Integrating the binary entropy costs $O(BT)$ since it decays exponentially up to a linear factor in the log odds. The same bound on expected scaled error applies to each coefficient by the signed averages of these free energies. The trivial deterministic bound on the unscaled error is $NT\log 2$.
* For a fixed value of all but one continuous variable, each constrained minimum is the lesser of two affine functions with slopes $\pm1$ (one may be absent). Thus $J$ has at most five affine pieces and every nonzero slope has magnitude at least $1/2$. On these pieces the conditional probability of $0<|J|\le r$ is at most $20Br$. Take a union bound over coordinates. If all slopes vanish at a differentiability point, the remaining constant is an integer multiple of $b/4$ in the bimodal case with bond magnitude $b$, or $h/4$ in the uniform field case. This follows by inserting the four minimizing configurations. Boundaries between distinct affine pieces have zero probability. Omitted probe fields cancel from $J$. Thus, writing $d_0=b/4$ or $h/4$,
$$
 [\mathbf1_{J\ne0}e^{-2|J|/T}]\le 10BmT+e^{-2d_0/T},
$$
by integrating the cumulative bound up to $d_0$ and bounding the tail.

Together these prove the stated per-pair estimate since $m\le N$ in the field-disorder case. They avoid replacing exactly vanishing energies by a presumed regular density near zero.

## Uniform external field with Gaussian bonds

To target $\mathcal D_{ij}$ of the **original** system, add independently sampled local probes to $i,j$ only when measuring $R$, and to $i$ alone when measuring $Q_i$. Use the same normalized smooth, even, compactly supported density $g_\delta(x)=\delta^{-1}g(x/\delta)$ for the probes. The coefficients $U,V,B_i$ are now the original unperturbed fields including $h$. The formula above yields
$$
 D_{ij}^{(T,\delta)}
 =\int g_\delta(u)g_\delta(v)\,\mathcal D_{ij}(du,dv)
 +O\big(\delta^{-2}(mT+e^{-2d_0/T})+\delta^{-3}(1+N)T\big).
$$
Thus for bounded degree and $NT=o(\delta^3)$ one recovers a shrinking-window test. At each fixed size this converges to the density at the origin if continuous there. No such regularity is needed to test the smoothed measure. The probes are conjugate fields sampled as part of the measurement, not a change of bulk ensemble.

## Testing the exponent

For example on bounded-degree boxes of linear size $L_s$ in the random-field ensemble sum over $j$ in a macroscopic shell around $i$. The mean additive error is $O(L_s^{2D}T)$. Under APPR Eq. 7 with a nonzero integrated amplitude in that shell and the corresponding finite-size scaling, the zero-temperature sum at criticality is proportional asymptotically to $L_s^{4-\bar\eta}$. Taking $T=L_s^{-2D-1}$ makes the absolute finite-temperature error vanish even before dividing by a growing signal. The logarithm base 2 of the absolute shell-sum ratio between $2L_s$ and $L_s$ therefore tests $4-\bar\eta$ directly. One can compare with $2+\eta-\theta$ for $\bar\eta$ inferred separately. This is a diagonal low-temperature limit. It makes no assertion at fixed nonzero temperature in infinite volume. The predicted scaling itself, basin competition and the temperature eigenvalue remain open here. The four-state event can be rare, so variance and equilibration can constrain practical measurements.

## Research record

[PC-4481](https://openrsi.foundation/openrsi-physics/commons/p/PC-004481/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script enumerates the replica balance event, verifies the kernel directly by tracing a three-spin chain, and integrates over two Gaussian fields at four temperatures for zero and nonzero ground-state coupling. Finite quadrature illustrates the limit.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
