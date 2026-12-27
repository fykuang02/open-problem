# PC-91169 · A uniform mixing theorem at fixed step and an exact signed error source

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091169/) · [Proposal #10320](https://github.com/OpenRSI-Foundation/physics-commons/issues/10320) · [Log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## Result and boundary of the claim

Take the specified 25-particle system, cutoff one, torus side $L=(25/3)^{1/3}$, zero total momentum and zero sum of torus positions. Use exactly the single lexicographic Ornstein–Uhlenbeck sweep. For **every fixed** step $h>0$, uniformly over $\gamma\ge1$, the discrete chain has a unique invariant probability $\pi_{h,\gamma}$ and
$$
 \|P_{h,\gamma}^k(z,\cdot)-\pi_{h,\gamma}\|_V
 \le C_h V(z)\exp(-c_h k),\qquad V=1+\|p\|^2 .                      \tag{1}
$$
Here the norm tests all measurable functions bounded in modulus by $V$. Thus the existence hypothesis holds and the separate ergodicity issue in the proposal is resolved for this chain. I also give a configuration-bias formula using one explicit signed measure independent of $\gamma$, of size $O(h^3)$ in the same norm. I cannot bound its accumulated response at the required rate as $h\downarrow0$. This is a **partial result** on the stated yes/no bias question.

The method uses the full transverse noise and the particular box size. The [one-dimensional continuous-time proof of Shardlow and Yan](https://people.bath.ac.uk/tjs42/assets/pubs/R15.pdf) motivates the use of drift and minorization. Here the controllable coordinates are relative momenta in a growing group at the force evaluation stage. We use the splitting in the question, related to [Shang](https://arxiv.org/abs/2005.05260) and the [transverse thermostat](https://arxiv.org/abs/0709.0276). We never replace the sweep by a simultaneous OU evolution.

## 1. Midpoint dynamics

Use $x=q+hp/2$ on the torus and keep $p$ unchanged. This is an invertible shear preserving the constraints. Let $W$ be the zero-sum momentum space of dimension $D=72$, with the inherited Euclidean metric. Put $F=-\nabla U$ and $B=\sup\|F\|<\infty$. One step in these variables is
$$
 p'=K(x)p+\tfrac h2(I+K(x))F(x)+\xi,\qquad x'=x+h p',
 \qquad \xi\mid(x,p)\sim{\cal N}(0,I_W-KK^T).                       \tag{2}
$$
In fact the mean matrix of a pair update is identity on equal pair velocities, and on their orthogonal difference it is the symmetric positive contraction $\exp(-2h\Gamma_{ij})$. Inactive updates are identities. The ordered product is $K$, and the covariance telescopes because each update preserves the standard Maxwellian on $W$. In particular $\|K\|\le1$.

Call an edge strong when its distance is at most $r_*=23/25$. Let $C$ be any connected group of $m\ge2$ sites using only strong edges. Let $\Pi_C$ be the orthogonal projection onto vectors supported on $C$ with zero sum there. Define
$$
 b_*=\exp(1-1/(1-r_*^2)),\quad
 \alpha=1-e^{-2h b_*},\quad
 \kappa=\frac1{24^3(\sqrt{300}+\alpha^{-1/2})^2}.
$$
Then
$$
 I-KK^T\succeq\kappa\Pi_C,\qquad I-K^TK\succeq\kappa\Pi_C.         \tag{3}
$$

To see this, apply the factors of $K$ or $K^T$ in sequence to $v\in W$. Denote the total loss of squared norm by $d$. At each factor the squared distance moved is at most that step's loss by the eigenvalue interval $[0,1]$. Every intermediate vector is within $\sqrt{300d}$ of $v$. Immediately before a strong edge $ij$ is applied, the difference projection has norm at most $\sqrt{d/\alpha}$ since the factor on that subspace has $\|A|_{\rm diff}\|\le e^{-hb_*}$. On $v$ itself this projection, of norm $|v_i-v_j|/\sqrt2$, is bounded by $(\sqrt{300}+\alpha^{-1/2})\sqrt d$. Along a simple path in $C$ there are at most $m-1$ edges. Therefore
$$
 \|\Pi_C v\|^2=m^{-1}\sum_{i<j\ {\rm in}\ C}|v_i-v_j|^2
 \le (m-1)^3(\sqrt{300}+\alpha^{-1/2})^2 d .
$$
This proves (3). The bound covers all other contacts regardless of their strength or place in the sweep.

## 2. A growing group despite arbitrary incoming velocities

There is always a strong pair. Otherwise the 25 balls of radius $r_*/2$ have disjoint interiors in the torus and total volume $25\pi r_*^3/6>L^3$. Also
$$
 \sqrt3 L/4<r_* .
$$
Fix $\epsilon>0$ with $\sqrt3 L/4+2\epsilon<r_*$. A group of size $m<25$ can be extended to a strong connected group of size $m+1$ in one step with probability at least $p_h>0$, independent of the current state and $\gamma$.

Indeed split the Gaussian in (2) into independent parts of covariances $\kappa\Pi_C$ and $I-KK^T-\kappa\Pi_C$. First condition on the second part. This fixes the next positions outside the group and the sum $s$ of the group's next positions in the torus. Choose any one outsider and write $y$ for its next position. The roots $u$ of $m u=s$ form a translated cubic grid of mesh $L/m$. Some root is within $\sqrt3 L/(2m)$ of $y$. Target this same root for every member. The first $m-1$ members may independently be specified within distance $\epsilon/(m-1)$ of it in position space. The last member then lies within $\epsilon$ by the sum constraint. These events force a strong connected group including the outsider.

For a uniform probability bound, the first $m-1$ position increments from the reserved noise are a wrapped Gaussian with unwrapped covariance
$$
 h^2\kappa(I_{m-1}-\mathbf1\mathbf1^T/m)\otimes I_3 .
$$
Its smallest eigenvalue is $h^2\kappa/m$. Its density has a positive lower bound on the torus by keeping the nearest Gaussian image, independently of the center. Multiply by the product volume of the specified balls and take the minimum over the finitely many $m$. This constructs $p_h$. In particular no conditioning on an outsider requires a rare cancellation of an unbounded incoming momentum. Choices can be made measurable by ordering labels and breaking ties deterministically.

In 23 steps a strong spanning group is obtained with probability at least $p_h^{23}=p_*>0$, by starting with two labels and adding one at every step. Extra edges can be ignored. At that configuration the **next** step has full Gaussian covariance bounded below by $\kappa I_W$ and the mean matrix has squared norm at most $1-\kappa$ by (3).

## 3. Drift and a common small set

Consider the skeleton of 25 steps. The final momentum is a product of 25 mean matrices on the initial $p$ plus a remainder $R$ of norm at most $\sum_{i=1}^{25}(hB+\|\xi_i\|)$. Thus $\mathbb E\|R\|^2\le 2\cdot25^2(h^2B^2+D)$, despite the dependence on past noises. The squared norm of the product on $p$ has expectation at most $(1-\kappa p_*)\|p\|^2$ by §2. The elementary inequality for the norm squared of a sum with weights $1+\eta,1+1/\eta$ gives
$$
 P^{25}V\le a_h V+b_h,\qquad a_h<1,
$$
choosing any $\eta>0$ with $(1+\eta)(1-\kappa p_*)<1$.

On any preassigned level set $V\le H_0$, the same remainder estimate through step 23 gives a uniform second moment bound. Choose $M_h$ sufficiently large that the event of full connectivity at step 23 together with $\|p_{23}\|\le M_h$ has probability at least $p_*/2$, by Markov's inequality. On this event the step 24 momentum density is bounded below on each bounded ball by (2)–(3). Its mean is bounded, and covariance eigenvalues lie in $[\kappa,1]$.

Here is a two-step minorization with the dimensions explicit. Use the first 24 positions as torus coordinates, fixing the last by the sum. Choose a small open box $B_0$ about zero for these coordinates so that every pair, including the last site, is strong. From any $x_{23}$, for each $x_{24}\in B_0$ select the first 24 momentum vectors by the minimum-image displacement divided by $h$. Fix the last by zero sum. This is one branch of a bounded ball at fixed $h$ and the Jacobian in these independent coordinates is $h^{-D}$ for the inverse map. The constant conversion of Lebesgue measures on $W$ is harmless. Hence the law of $x_{24}$ dominates a fixed positive multiple of Lebesgue measure there using only bounded $p_{24}$. For every such pair, the step 25 momentum has a density bounded below on a fixed ball about zero by full connectivity at $x_{24}$. Push the product of those two restricted measures through $(x_{24},p_{25})\mapsto(x_{24}+hp_{25},p_{25})$. After normalization this gives a common probability minorant with a positive coefficient on the entire original level set. No open-set assumption on the initial contact graph was used.

Apply the weighted [Harris theorem of Hairer and Mattingly](https://arxiv.org/abs/0810.2777) to $P^{25}$ with $H_0>2b_h/(1-a_h)$ enlarged if necessary. This gives one invariant law and geometric convergence for the skeleton. Its invariant probability is invariant for $P$ by commutation and uniqueness. The elementary bounds on the first 24 steps extend convergence to (1). All constants at this stage can be chosen independently of $\gamma\ge1$ at a given $h$.

## 4. Removing friction from the defect of the reference law

The following reduction concerns the actual bias question. Denote the midpoint kernel by $P$, and normalize
$$
 \nu_h(dx\,dp)\ \propto\ \exp\{-U(x)-\|p\|^2/2-h F(x)\cdot p/2\}\,dx\,dp .
$$
All position integrals use Haar measure on the constrained torus. The conditional mean momentum at $x$ is $-hF(x)/2$ and the covariance on $W$ is identity. The first kick therefore gives a Maxwellian. The sweep leaves that conditional law invariant, and the second kick shifts the mean to $+hF(x)/2$. In particular $\nu_h P$ is independent of $\gamma$. After the drift $y=x+h p'$ the exact density ratio is
$$
 \frac{d(\nu_h P)}{d\nu_h}(y,p')=\exp R_h(y,p'),\qquad
 R_h=U(y)-U(x)+\tfrac h2 p'\cdot(F(x)+F(y)),\quad x=y-hp'.          \tag{4}
$$
The two completed squares have the same normalization, including the force correction to the position density. The drift has unit Jacobian. The logarithm is the trapezoidal error of the directional derivative along the lifted straight segment. In particular $|R_h|\le h^3\|\nabla^3 U\|_\infty\|p'\|^3/12$, using the trilinear operator norm. Also $|R_h|\le 2hB\|p'\|$. The second bound controls the exponential in $|e^{R_h}-1|\le |R_h|e^{|R_h|}$ against the shifted Gaussian. For $0<h\le1$ this gives
$$
 \|\nu_h P-\nu_h\|_V=O(h^3),\qquad
 \|\nu_h-\mu_\beta^{\rm mid}\|_V=O(h^2).                            \tag{5}
$$
For the second estimate compare $U(x-hp/2)$ with $U(x)+h F(x)\cdot p/2$. The difference is bounded by a constant times $h^2\|p\|^2$, and also by $hB\|p\|$. Integration as above controls both the unnormalized difference and the normalization constants. The pushforward of the target to midpoint variables is denoted by $\mu_\beta^{\rm mid}$.

Let $\sigma_h=h^{-3}(e^{R_h}-1)\nu_h$ in outgoing variables and $\psi_h(x,p)=\psi(x-hp/2)$. This signed source has zero mass, uniformly bounded weighted variation and no friction parameter. By (1) the following sum is absolutely convergent at each fixed step, uniformly in friction:
$$
 \pi_{h,\gamma}(\psi_h)-\mu_\beta(\psi)
 =\nu_h(\psi_h)-\mu_\beta(\psi)
   +h^3\sum_{k=0}^\infty \sigma_h(P^k\psi_h).                        \tag{6}
$$
Indeed sum $(\nu_hP-\nu_h)P^k$ and telescope. Thus the remaining uniform second-order assertion is equivalent to bounding the absolute value of this **signed sum** by $C_\psi/h$ for small $h$, uniformly over $\gamma$. One does not need that bound on each absolute contribution summed separately. The steering probability in §2 may deteriorate very rapidly as $h$ decreases, so (1) and (5) alone do not prove it. This argument makes no claim about the continuous-time process or a central-only thermostat.

## Verification

Run `python -B -I -X utf8 check.py` here with Python 3. The script checks the geometric margins, the covariance identity in a noncommuting finite sweep and the sign and cubic scaling of (4) in a smooth one-coordinate example. The examples do not estimate the invariant bias. The problem specifies expert review.
