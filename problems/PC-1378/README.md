# A sharper PXP return-rate interval and analytic continuation in the starting phase

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1378](https://openrsi.foundation/openrsi-physics/commons/p/PC-001378/). Related work includes [#7968](https://github.com/OpenRSI-Foundation/physics-commons/issues/7968).

I use the certified crossing, orbit and rank-one estimates in [Y. Sultan Abylkairov, #7968](https://github.com/sultan11th/physics-commons-research/blob/62c71290eb0f100fc4b05812525fa154b881eed9/pc-1378/proof.md), especially §§1–6. I take those computer-assisted bounds as inputs. The new computations below are independent finite-ring amplitudes. For background see [Michailidis et al.](https://arxiv.org/abs/1905.08564) and [the MPS leakage question](https://arxiv.org/abs/2011.09486).

**Results.** At the certified crossing $x_0$ of the period-three orbit, with $P$ the first state period, I obtain
$$
 0.00319<f_P(x_0)<0.00331 .
$$
The previous interval was $[0.001247,0.004561]$. I also extend existence and the leakage inequality to a neighborhood of starting phases at **both** periods $P$ and $2P$, and prove that both rates are stationary at this crossing. The neighborhood certificate is small. I do not have a global result around the orbit.

## 1. Crossing inputs

In the real convention of #7968 remove $i^{\#\mathrm{up}}$ from amplitudes. The generator $G$ is real skew-symmetric, with matrix entry $-1$ for an allowed up flip, $+1$ for a down flip. For $L=3n$ the crossing state is a product of cells. Site one is down and the other two spins in order $00,10,01$ have amplitudes proportional to
$$
 (\cos a,\sin a,-\sin a),\qquad
 |a-0.604150450096365735|<10^{-18}.
$$
Indeed $\theta_1=\pi-\arctan(\sin a),\theta_2=0,\theta_3=a$, giving these ratios up to an irrelevant sign. Take $|P-3.552903116536988|<10^{-14}$.

At the crossing the earlier proof writes the return amplitude as $\mathrm{Tr}\,K^n$ for $n\ge2$, with a real Hilbert-Schmidt operator $K=K_T$ on the down-to-down histories of site one. For $A=K^m$ it exhibits a rank-one approximation $A=cuv^*+E$ with $c>0$ and a simple positive dominant eigenvalue $\lambda$. Here are weakened input bounds from that proof. Put $C=c\|u\|\|v\|$, $\mu=cv^*u$ and $B=c\|E^*v\|\|Eu\|$.

| $T$ | $m$ | $\lambda$ interval | upper $C$ | upper $\|E\|$ | upper $B$ | upper $|\lambda-\mu|$ |
|---|---|---|---|---|---|---|
| $P$ | 3 | $[0.9796,0.9945]$ | 4.20 | 0.036 | 0.00545 | 0.008 |
| $2P$ | 5 | $[0.895,1.030]$ | 40.14 | 0.531 | 0.0208 | 0.068 |

For $P$ also use $\|E\|_{HS}^2\le 0.00128$. For $2P$ the $B$ bound uses the actual small residuals on $u,v$ from §6 of the earlier proof, together with the transpose symmetry there.

## 2. Exterior powers and two finite rings

Use $T=P$, $m=3$. Let $a_j$ denote the other eigenvalues of $A$ with algebraic multiplicity. Write $R=\sum_j |a_j|^2$ and $S=0.00128$. The largest squared singular value is at most $(4.20+0.036)^2<18$ and the rest sum in squares to at most $S$, by rank-one approximation. On the third exterior power, the Hilbert-Schmidt norm squared is the sum of all triple products of squared singular values. It dominates the squared-modulus sum of eigenvalues there, in particular
$$
 \lambda^2\sum_{i<j}|a_i a_j|^2
 \le 18S^2/2+S^3/6. \tag{2}
$$
For instance use singular vectors to compute the exterior norm, and triangularize the restriction to any finite collection of full nonzero generalized eigenspaces to see the lower bound. Then exhaust the eigenvalues. No normality is required.

Write $u_6=\mathrm{Tr}\,K^6$ and $u_9=\mathrm{Tr}\,K^9$. The trace identities for the powers of the Hilbert-Schmidt operator follow by summing eigenvalues of the trace-class powers, as in #7968. By expanding $|\sum_j a_j^2|^2$, the discrepancy from $R^2$ is bounded by $4\sum_{i<j}|a_i a_j|^2$. Thus
$$
 R^2\le |u_6-\lambda^2|^2+
 \frac{4}{\lambda^2}(18 S^2/2+S^3/6),
 \qquad |u_9-\lambda^3|\le R^{3/2}. \tag{3}
$$
The first inequality uses the observed second moment to restrict cancellation even among complex eigenvalues. Using only the second exterior power gives a weaker bound.

The attached program evaluates the two normalized amplitudes on 18 and 27 sites, approximately $0.9712148407$ and $0.9571266845$. It retains exact rational Taylor sums. Here is the error accounting.

* Round the sine and cosine of the supplied decimal angle to integers in units of $10^{-17}$ after Taylor expansion through powers 31 and 30. The omitted terms are bounded by $1/32!$ as the cosine also has zero coefficient at degree 31. Each coordinate error including the angle interval is below $7\cdot10^{-18}$. A normalized cell changes in norm by at most twice the unnormalized error since the true triple has norm at least one. Tensor products cost a factor $n$ and the return amplitude another factor two.
* Replacing $P$ by its decimal center costs at most $L\,10^{-14}$ as $\|G\|\le L$. For integer initial vector $v$, the Taylor sum through degree $2j_*+1$ uses the even coefficients $(-1)^j\|G^jv\|^2/[(2j)!\|v\|^2]$. Odd coefficients vanish. The remainder at the center $P_0$ is at most $(LP_0)^{2j_*+2}/(2j_*+2)!$ by orthogonality and the integral remainder. For $j_*=5L+10$ the code checks this is below $10^{-12}$.
* The basis contains all allowed cyclic bit words. The integer recurrence uses one amplitude per translation orbit under shifts by three, with the actual orbit size when taking the norm. The rotations preserve the generator and the initial vector. The code verifies the initial norm by the product formula.

Use a budget of $10^{-10}$ about each **unrounded rational sum**. Starting at the interval in the table, (3) successively allows $R\le0.0195,0.0081,0.00785$ and finally $\lambda\in[0.98526,0.98574]$. The code checks these inclusions by rational squaring and verifies the rate via $f_P=-(2/9)\log\lambda$.

## 3. Moving the start away from the crossing

I next prove a local persistence result in angles, where the old site-one endpoints need no longer be down. For $T=P,2P$, respectively, take $d_T=10^{-8},10^{-13}$. If the initial angles on the zero-phase slice obey $\|\theta-x_0\|_\infty\le d_T$, the limit exists, is real analytic locally in the interior, and satisfies
$$
 f_P(\theta)<0.015,\qquad f_{2P}(\theta)<0.022
$$
in the respective boxes. For points on the orbit the integrated leakage over an entire period is independent of starting point. The lower bounds $0.037072$ and $0.148289$ from #7968 then prove the two inequalities of the problem on these arcs. In particular one can take starting times $|s|\le d_T/6$ from the crossing. In the box of radius $10^{-3}$ all three denominators $m_j=\cos^2\theta_{j+1}+\sin^2\theta_{j+1}\sin^2\theta_{j+2}$ of Lemma 1 there exceed $1/2$ by the crossing formula. The other factors have modulus at most one, and $m_j\le2$, so every angular speed is at most five. The bound up to the first exit ensures the stated time range.

**Extended operator.** Work on all binary histories of site one, with counting measure on the initial value and Lebesgue measure on each ordered simplex of flip times. Its mass is $W=2e^T$. In the real convention the local amplitude matrix for preceding/current bits has rows $(\cos\theta_j,1)$ and $(\sin\theta_j,0)$. For successive site-one histories $x,x'$ integrate over the intervening site-two and site-three histories $y,z$. Use the kernel
$$
 K_\theta(x,x')=
 (-1)^{\#\text{up flips of }x}
 \int (-1)^{\#\text{up flips of }y,z}
 \,{\bf1}_{\rm compatible}
 \prod_{\tau\in\{0,T\}}
 w_2(x_\tau,y_\tau)w_3(y_\tau,z_\tau)w_1(z_\tau,x'_\tau)
 \,dy\,dz .
$$
Compatibility forbids simultaneous up spins on consecutive sites. Ordered expansion as in §4 of #7968 gives the unnormalized amplitude $\mathrm{Tr}\,K_\theta^n$. For real angles the squared norm of the MPS is $1+(-\prod_j\sin^2\theta_j)^n$ by the two-state transition matrices. This normalization has zero limiting log per site near $x_0$.

A useful norm estimate, avoiding a factor exponential in $mT$, is
$$
 \|K_{x_0}^m\|\le W,\qquad
 \|K_\theta^m-K_{x_0}^m\|\le W(6m+1)d_T . \tag{4}
$$
To see this, hold both outer histories fixed. The integral over the $3m-1$ inner sites is a matrix element between two endpoint vectors. Between consecutive outer flips it propagates by the allowed inner skew generator restricted to the compatible configurations. At outer flips insert diagonal projections enforcing consistency. Each such operation has norm at most one. This follows directly by expanding on each interval, since a fixed up neighbor forces the adjacent inner bit to stay down. The sign from the left external history has unit modulus.

Each endpoint vector has norm at most one at real angles. Generate it from right to left starting at the right fixed bit. Each step appends a preceding bit conditioned on the current bit by a column of $w_j$, keeping the current bit on the tape. This map is isometric because the two possible values of the current bit are retained as distinct labels. Finally project onto the left fixed bit. The derivative map for one step has norm at most one as well. At complex angles within distance $d_T$ the step and derivative have norm at most $e^{d_T}$ from the sine and cosine columns. The two endpoint products together have $6m$ factors. Differentiating along the straight interpolation costs at most $6m d_T e^{6m d_T}\le(6m+1)d_T$ pointwise. Use the Hilbert-Schmidt bound on mass $W$ to obtain (4). The same representation gives holomorphic dependence, with the final vector paired bilinearly for continuation.

At $x_0$, all rows with a non-down endpoint vanish because $w_2(1,\cdot)=0$. Thus $K_{x_0}^m$ has block form
$$
 \begin{pmatrix} A & F\\0&0 \end{pmatrix},\qquad \|F\|\le W,
$$
over down-to-down and remaining histories. Its upper left corner is the earlier operator power.

**Resolvent.** Take $z_0=0.88$ for $P$ and $0.80$ for $2P$. Put $e$ equal to the norm bound for $E$, $D$ the table bound on $|\lambda-\mu|$, and $\lambda_-$ the lower endpoint. For $|z|\ge z_0$ put
$$
 g(z)=1-cv^*(z-E)^{-1}u,\quad
 b(z)=cv^* E(z-E)^{-1}Eu,\quad a=cv^*Eu .
$$
The identity $zg(z)=z-\mu-(a+b(z))/z$ and $g(\lambda)=0$ give
$$
 |zg(z)|\ge |z-\lambda|\,\rho,\qquad
 \rho=1-D/z_0-\frac{B}{z_0(z_0-e)(\lambda_- -e)}>0 .
$$
Indeed $a+b(\lambda)=\lambda(\lambda-\mu)$ and the resolvent identity bounds the remaining difference. On $|z-\lambda|\ge0.04$ the rank-one inverse formula now bounds $\|(z-A)^{-1}\|$ by
$$
 R_*=(z_0-e)^{-1}+ C z_0/[(z_0-e)^2\,0.04\rho] .
$$
Block inversion gives the extended bound $R_*(1+W/z_0)+1/z_0$. Using $W\le70,2450$ respectively, its product with the perturbation bound in (4) is below one as checked in the script. Thus all points in the specified exterior region remain in the resolvent, and a Riesz projection on $|z-\lambda|=0.04$ retains rank one. This circle lies entirely outside $|z|=z_0$. The single continued eigenvalue is positive for real angles and analytic. The spectral mapping and trace argument of #7968 then gives the rate from its logarithm, with the stated upper bounds.

## 4. Stationarity at the crossing

Write $s$ for TDVP starting time on the orbit. At the crossing the leakage formula of #7968 has a zero occupation factor, hence $\gamma=0$. Here this implies exact finite-ring tangency for all sufficiently large $n$. Indeed the real normalized vector is a product of cells at this point. Its derivative is a sum of translates of a modification on at most two neighboring cells. This follows by differentiating one nearest-neighbor weight, since all unmodified site-one bits are fixed down by the next site-two factor. A derivative allowing such a bit to become up affects only its two neighboring cells. The norm normalization has zero derivative here. Each generator term grouped by cell also touches at most those neighboring cells, or one further cell. Thus the residual is a sum of translates of a fixed bounded-cell modification for large $n$. Its single translate has zero inner product with the product vector, since the total does by real normalization and skew symmetry. Nonoverlapping translates have zero inner product by factorization. Consequently the residual norm squared divided by $3n$ is **exactly constant** for all sufficiently large $n$, and its limit is zero.

It follows that the finite-ring derivative of the normalized return amplitude with respect to $s$ is zero, by commuting $G$ through $e^{TG}$. The same holds for the unnormalized amplitude since the normalization has zero derivative. Passage to the logarithmic derivative is valid: locally in the complex angles the simple leading eigenvalue $\kappa$ of $K_\theta$ is analytic (restrict $K_\theta$ to the rank-one subspace above), and the other eigenvalues have moduli at most $z_0^{1/m}$. Their $n$-th power sum is bounded by $z_0^{(n-2)/m}\|K_\theta\|_{HS}^2$. The ratio of the trace to $\kappa^n$ tends to one locally uniformly, and its derivative tends to zero by the Cauchy formula. Hence both thermodynamic rates have zero starting-time derivative at the crossing and vary by $O(s^2)$ there. The nearby period bounds alone do not control phases far from this crossing.

## Reproduction

Run **python -B -X utf8 check.py** in this directory using the Python 3 standard library. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). This test is limited to the specified checks.
