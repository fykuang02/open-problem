# Strong local alignment can suppress, then enhance, the rotation of a mobile cluster

I study a specified field-free interaction in the rigid, equal-drag setting of [Ginot et al.](https://www.nature.com/articles/s41467-017-02625-7). One can get **opposite changes** of translation and rotation even though the directions remain marginally isotropic. In the slow-exchange limit I obtain the asymptotic size of the first rotation-variance reversal, including its coefficient for an open square.

This is a model prediction for an aligning raft exchanging members. Its construction is conditional on a compact cluster of fixed size. It does not derive the cluster shape or a magnetic or phoretic torque from material parameters. In particular the [windmilling of active quadrupoles](https://arxiv.org/abs/2509.26369) is a different interaction.

## Model and result

Let $N=m^2$, $m\ge2$. Sites are the centered open square grid of spacing $a$. Take stiff bonds maintaining this shape during motion. In a frame attached to the raft a site copies the whole unit heading of each nearest neighbor at rate one per directed edge, and is replaced at rate $\mu>0$ by a new swimmer of uniform heading on the 3D sphere. Use independent Poisson clocks. No aligning direction is imposed. Headings are carried by the raft between updates. This represents rapid pair alignment at random contact times with decorrelation by member exchange. Its equilibrium of headings means the unique stationary distribution, with no assumption of detailed balance. Copying and replacement change propulsion only, with no impulsive force or torque. Equal free speed $v_0$ and translational drag, negligible intrinsic spin drag and no external torques give
$$
 V=\frac{v_0}N\sum_i p_i^\parallel,\quad
 \Omega=\frac{v_0}I\sum_i (Jr_i)\cdot p_i^\parallel,\quad
 I=\sum_i|r_i|^2=a^2N(N-1)/6.
$$
Here $J$ is a quarter turn and $\parallel$ denotes projection onto the plane. Use body-frame components, or start with independent uniform azimuth so laboratory components have the same statistics. Normalize the variances of one component and of rotation by their independent-heading values $v_0^2/(3N)$ and $v_0^2/(3I)$, respectively, calling the ratios $T,R$.

* $T>1$ for every allowed size and finite $\mu$. For $N=4$, $R<1$ for every such rate.
* For fixed $\mu$ as $N\to\infty$, both ratios approach the same constant $>1$, and the variance-normalized components and rotation converge jointly to independent standard normals. Thus the **powers and limiting shapes survive** despite the changed amplitudes.
* For $N\to\infty$ and $\mu N\to0$,
$$
 T\sim\frac{N}{1+\mu N\log N/(4\pi)},\qquad
 R\sim\frac{\mu N^2}{10[1+\mu N\log N/(4\pi)]}.
 \tag{1}
$$
In particular the first square size with $R\ge1$ is asymptotic to $\sqrt{10/\mu}$ as $\mu\downarrow0$. For $\mu N^2\to0$ the translational component converges to a uniform variable on $[-v_0,v_0]$, and the rotation has an atom tending to mass one at zero. Its variance then comes from rare events.

The rate unit is the copying rate of a single ordered bond. For example, at $\mu=0.02$, $R$ is about 0.843 at 25 sites and 3.705 at 64. These finite values come from the exact moment equations below. Equation (1) concerns a joint limit.

## Coalescence and two different probes of it

The graphical construction follows the noisy voter model, see [Pymar and Rivera](https://arxiv.org/pdf/2112.01478) for the binary density and torus results. Follow copying arrows backward from each site until a replacement, coalescing upon meeting. This terminates almost surely and couples any initial states. Conditional on the partition by common ancestors each block has its own independent uniform heading. Thus the covariance of Cartesian components $\alpha,\beta$ at sites $i,j$ is $\delta_{\alpha\beta}Q_{ij}/3$, where $Q$ is the matrix of probabilities of coalescence before either replacement. With $x,y$ the coordinate columns of $r$,
$$
 T=\mathbf1^T Q\mathbf1/N,\qquad R=(x^TQ x+y^TQ y)/I.
$$
Each off-diagonal probability is positive. Define $L$ to be the positive graph Laplacian, $P_t=e^{-tL}$ and $H=\mu+L$. First-step conditioning off the diagonal gives
$$
 HQ+QH=2\operatorname{diag}(h),\quad
 h_i=\mu+\sum_{j\sim i}(1-Q_{ij}),\qquad Q_{ii}=1.
$$
Solving by integration,
$$
 Q=2\int_0^\infty e^{-2\mu t}P_t\operatorname{diag}(h)P_t\,dt,\qquad
 Bh=\mathbf1,\quad B_{ij}=2\int_0^\infty e^{-2\mu t}P_t(i,j)^2dt.
$$
$B$ is a compression to diagonal pairs of the positive operator $2(H\otimes1+1\otimes H)^{-1}$, where $1$ here denotes identity. Thus $B\ge(\mu+8)^{-1}$, its row sums are $G_i=(H^{-1})_{ii}$, and $T=\bar h/\mu$ with bar meaning a site average. For the four-cycle $G_i=(1/\mu+2/(\mu+2)+1/(\mu+4))/4$ is constant, so $Q=H^{-1}/G_i$ and $R=1/[(\mu+2)G_i]<1$ by strict convexity.

## Fixed exchange

On the infinite grid translation symmetry gives $Q_{ij}=H^{-1}_{ij}/G_\infty$ by the same killed-walk equation with constant diagonal data. Uniqueness among bounded functions follows by stopping at meeting or killing. Here
$$
 G_\infty=\int_{[-\pi,\pi]^2}\frac{d^2q}{(2\pi)^2(\mu+4-2\cos q_x-2\cos q_y)}.
$$
Row sums are $1/(\mu G_\infty)>1$. In the finite square the number of jumps by a lineage before death has an exponential tail bounded by $(4/(4+\mu))^k$ at $k$ jumps. Hence pair probabilities decay exponentially in graph distance and converge to bulk values away from the edge by coupling until the first visit to the boundary. The normalized coordinate weights $x/(am),y/(am)$ vary by $O(1/m)$ per step and have nonzero limiting mean square. Truncation to fixed pair range followed by taking the bulk limit and then increasing the range proves the common limit for $T,R$.

For a joint central limit theorem, take any fixed linear combination of the two component sums and the rotation sum with the normalized coordinate weights. Its variance divided by $N$ tends to a positive constant for a nonzero combination, by the variance limits and reflection symmetry. Truncate each ancestry after $C\log N$ jumps using independent fresh headings if needed. For large enough $C$ the probability of any truncation is $o(N^{-2})$. Keep disjoint blocks of side $\lfloor m^{1/3}\rfloor$ separated by corridors of width $3C\log N$ and discard boundary remainders. The missing $o(N)$ terms have variance $o(N)$ by exponential summability. Truncation also changes the sum by $o(\sqrt N)$ in mean square norm. Kept block sums now use disjoint clocks, are centered, independent and bounded by $O(m^{2/3})=o(\sqrt N)$. The independent-array central limit theorem gives the claim.

## Slow exchange on the open square

Work with the normalized site inner product and corresponding norm. Assume $0<\mu N\le1$. We will need two estimates
$$
 G_i=\frac1{\mu N}+g+D_i,\quad g=\frac{\log N}{4\pi},\quad
 \|D\|_2=O(1),
 \qquad \|Bf-g f\|_2=O_f(1)
 \tag{2}
$$
where $f$ is any fixed nonconstant normalized discrete cosine mode.

For details, the path basis at $j=1,\ldots,m$ consists of $1$ and $\sqrt2\cos(\pi r(j-1/2)/m)$ for $1\le r<m$. Take products $\psi_{rs}$, with eigenvalue $\lambda_{rs}=4\sin^2(\pi r/(2m))+4\sin^2(\pi s/(2m))$. Put $c_{rs}=1/[N(\mu+\lambda_{rs})]$. The sum of $c_{rs}$ except $(0,0)$ is $g+O(1)$, by replacing each term by $1/[\pi^2(r^2+s^2)]$ with error $O(1/N+(r^2+s^2)^{-2})$ and integrating over the first quadrant. The lattice-to-integral error is bounded by summing the gradient over unit cells away from zero. Expand $G_i=\sum c_{rs}\psi_{rs}(i)^2$. The nonconstant pieces of the squared modes are doubled-frequency cosines or their products. Each frequency has bounded alias multiplicity after reflection. The pure-axis coefficients are bounded by $C/r$ or $C/s$ from summing the other index, and the mixed ones by $C/(r^2+s^2)$ before folding. Orthogonality and square summability prove the first estimate.

For the second estimate use modes indexed by $a,b$ and the exact expansion
$$
 Bf=\sum_{a,b}\frac{2\psi_a\psi_b\langle\psi_a\psi_b,f\rangle}{N(2\mu+\lambda_a+\lambda_b)}.
$$
For fixed nonconstant mode $f$, products contributing for each $a$ have boundedly many $b$ with $|a-b|\le C_f$ by the product formula including reflections. The pair of two zero modes contributes nothing. Terms with $a=0$ are bounded. For $a\ne0$ replace the coefficient fraction (without mode factors) by $c_a$. The cost is uniformly bounded after summation since $|\lambda_a-\lambda_b|\le C_f(1+|a|)/N$ and the resulting errors at large $|a|$ are $O_f(|a|^{-3})$. Completeness sums the new terms to $(G_i-1/(\mu N)) f_i$. This proves (2).

Write $h=\bar h+\eta$, $\bar\eta=0$. Taking the inner product of $Bh=1$ with $\eta$ gives $\|\eta\|_2\le9\bar h\|D\|_2$. Averaging and using the first estimate in (2),
$$
 \bar h=[1/(\mu N)+g+O(1)]^{-1}.
$$
Taking the inner product with any fixed nonconstant mode and using the second estimate shows $\langle h,f\rangle=O_f(\bar h/g)$. Therefore the probability weights $h_i/(N\bar h)$ on the rescaled square converge weakly to uniform area measure by cosine polynomial approximation. Keeping the nonconstant part of (2) is crucial because the uniform eigenvalue can dominate every other scale.

For the coordinate $X=x/(am)$ set
$$
 F_i=2\int_0^\infty e^{-2\mu N s}(P_{Ns} X)_i^2ds.
$$
When $\mu N\to0$ these functions converge uniformly at the grid midpoints to the analogous reflecting heat integral of $X(u)=u-1/2$ on the unit interval. Indeed for fixed $s>0$ the cosine series converges uniformly by the bound $\exp(-4r^2s)$ and convergence of each coefficient. At small times use contraction, at large times the summable exponential bound without the zero mode. The spatial mean of the limit is $\langle X,(-\partial_u^2)^{-1}X\rangle=1/120$, obtained by integrating $[u(1-u)/2]^2$ on $[0,1]$. The same holds in the other direction. The integral for $Q$ then gives $X^T QX\sim N^2\bar h/120$ and $R\sim N\bar h/10$. This proves (1).

For each fixed square, coalescence gives $R\to0$ as $\mu\downarrow0$. For growing sizes up to any fixed multiple of $\mu^{-1/2}$, (1) gives $R\sim\mu N^2/10$. These sequential limits sandwich the first crossing between the nearest square sizes around $(1\pm\epsilon)\sqrt{10/\mu}$ for each fixed $\epsilon>0$, without a monotonicity assumption. Finally the expected number of adjacent edges with distinct ancestors equals $N(\bar h-\mu)/2$, tending to zero if $\mu N^2\to0$. Connectivity gives unanimity with probability tending to one, proving both distributional claims.

## Research record

[PC-8488](https://openrsi.foundation/openrsi-physics/commons/p/PC-008488/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The script solves the square-grid equations spectrally, cross-checks against direct jump recursions at four and nine sites, and checks the four-cycle formula for five rates. The outputs are variance ratios.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
