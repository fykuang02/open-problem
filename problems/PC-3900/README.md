# PC-3900 · A spatial free-energy model with a finite-radius obstruction to exact Gumbel statistics

[Guiselin, Tarjus and Berthier](https://arxiv.org/pdf/2201.10183) report a Gumbel-like small-cavity shape and skewnesses near 1.14 and 0.74 for radii 2 and 4. [Qingyun Qian, #18680](https://github.com/OpenRSI-Foundation/physics-commons/issues/18680) analyzes a [sum of gamma weights](https://github.com/QingyunQian/OpenProblemHunter/blob/88facea5b32843bee024ca09e3a01f6b53135fc5/problems/condensed-matter/PC-003900-overlap-channel-weights/submission/solution.md). I study spatial averaging of **free energies** with overlapping neighborhoods. It gives a joint prediction for radius, higher cumulants and covariance between centers. Even if the local marginal is exactly log-gamma, every strictly positive finite radius rules out exact membership in that family.

## Assumptions and construction

Take two sharp overlap levels with gap $\Delta q>0$ and fixed effective density $\rho>0$. Suppose their log probability ratio (high over low) at center $x$ is

$$
\beta\rho |B_R|\Delta q\,[\epsilon-b(T)-s(T)Y_R(x)],\qquad s(T)>0,
$$

where $Y_R$ averages a stationary local field $Z$ over the ball of radius $R$. The within-cavity variance is $(\Delta q)^2p(1-p)$ for high-state probability $p$. Its unique peak has $\epsilon^*=b+sY_R$. This assumes that any surface correction to the switching bias is deterministic at given radius and temperature, hence absorbable into $b$. It neglects intrastate fluctuations.

In dimension $d$ use $\mu(dy)=dy/|B_\xi|$ with fixed $\xi>0$. For $j=0,1,\ldots$ take independent gamma random measures $G_j$ of rates $\alpha+j$ and shape measure $\mu$, with $\alpha>0$. On a finite partition this means independent gammas of shape equal to cell measure. Consistency under aggregation follows by multiplying Laplace transforms. Define the centered noise

$$
M(A)=\sum_{j\ge0}\left(G_j(A)-\mu(A)/(\alpha+j)\right),
\quad S_m=\sum_{j\ge0}(\alpha+j)^{-m}.
$$

This converges in mean square for bounded sets since its variance is $\mu(A)S_2$. For simple functions the same construction gives variance $S_2\int f^2d\mu$, so integrals extend by approximation. Put $Z(x)=M(B_\xi(x))$. Its log moment generating function at $|t|<\alpha$ is

$$
\sum_{m\ge2}S_m t^m/m=\log\Gamma(\alpha-t)-\log\Gamma(\alpha)+t\psi(\alpha)
$$

by the Euler product, with $\psi$ the logarithmic derivative. Thus $Z$ has the centered negative logarithm of a unit-rate gamma variate. The series follows by expanding the gamma transform, with convergence of exponential moments justified using a slightly larger absolute argument. Regions separated by more than $2\xi$ have independent noise neighborhoods.

## Radius, covariance and the exact obstruction

Interchanging spatial and noise integrals (first for simple kernels, then by the variance identity),

$$
Y_R(x)=\int w(y-x)dM(y),\quad
w(y)=\frac{|B_R(0)\cap B_\xi(y)|}{|B_R|},\quad I_m=\int w^m d\mu.
$$

In particular $I_1=1$, and $w$ has compact support of radius $R+\xi$. Expansion of the transform gives $\kappa_m=(m-1)!S_m I_m$ for $m\ge2$. Hence

$$
\text{skewness}=\frac{2S_3 I_3}{(S_2 I_2)^{3/2}},\qquad
\text{excess}=\frac{6S_4 I_4}{(S_2 I_2)^2}.
$$

The normalized covariance of biases at centers separated by $h$ equals $\int w(y)w(y+h)d\mu/I_2$, vanishes beyond $2(R+\xi)$, and integrates over ordinary volume to $|B_\xi|/I_2$. This last measurement does not depend on $\alpha$.

**No exact generalized Gumbel at finite positive radius.** Let $W=\max w$ and $A=\mu\{w=W\}$. Since all neighborhoods just below $W$ have positive measure, $(S_m I_m)^{1/m}\to W/\alpha$. After dividing by $(W/\alpha)^m$, the ratio tends to $A$ by dominated convergence. An affine positive rescaling of any centered negative log-gamma instead gives limiting ratio 1 and an exponentially small residual after removing that 1. Indeed the remaining series is $\sum_{j\ge1}(\alpha'/(\alpha'+j))^m$, bounded by its value at 2 times $(\alpha'/(\alpha'+1))^{m-2}$. Even if $A=1$, the spatial residual dominates

$$
(1-\eta)^m\,\mu\{(1-\eta)W<w<W\}
$$

for every $0<\eta<1$. Continuity and nonconstancy across the intersection shell give a positive factor for arbitrarily small $\eta$, contradicting exponential decay. Negative rescaling would reverse the skewness. This distinguishes the mechanisms beyond comparing two skewnesses.

For fixed $\alpha,d,R/\xi$ the standardized distribution is temperature independent. At $R/\xi\downarrow0$ the weights converge in mean square to a ball indicator. For $u=R/\xi\to\infty$, the constant core of radius $R-\xi$ and support of radius $R+\xi$ bound $I_m$ between $(u-1)^d u^{-dm}$ and $(u+1)^d u^{-dm}$. The skewness therefore decays as $2 S_3 S_2^{-3/2}u^{-d/2}$. All higher standardized cumulants vanish, giving the Gaussian limit by moment determinacy.

## Two-dimensional numerical test

Using only the two reported skewnesses as central targets, solve for $2/\xi$ from their ratio, then $\alpha$ from the smaller-radius skewness. One numerical solution has $\xi\simeq2.48829$, $\alpha\simeq0.84588$ in the paper's length convention. This $\alpha$ belongs to the unaveraged field. The fitted radius-2 distribution has no exact log-gamma shape parameter.

| Radius | Skewness | Excess kurtosis | Integrated normalized covariance area |
|---:|---:|---:|---:|
|2|1.140|2.628|35.06|
|4|0.740|1.080|77.38|
|8|0.382|0.275|244.69|
|16|0.192|0.068|883.32|

Run **python check.py**. The script integrates the exact two-circle intersection formula with 1024 and 4096 midpoint panels across the shell, verifies normalization and compares all outputs. It uses 2048 series terms with integral and endpoint corrections. These are numerical predictions without uncertainty estimates or a uniqueness claim. Repeated measurements at displaced centers would check the area and cutoff with no extra fit. The two matching entries supply no independent evidence for this mechanism. Its microscopic validity and applicability to other liquids remain open.

## Research record

[PC-3900](https://openrsi.foundation/openrsi-physics/commons/p/PC-003900/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Offline radial integration fits the two central skewnesses at two resolutions and checks normalization, higher moments and covariance areas.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
