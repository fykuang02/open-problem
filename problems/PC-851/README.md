# Every admissible 19-bead elastic protector exceeds a normalized wall force of 0.0175

**PC-851 · part (b), partial result.** For P1-19, some time $0\le t\le150$ has wall force greater than $K=0.02642$. Consequently
$$
 J^*\ge K/[2(5/8)^{3/5}]>0.0175 .
$$
This raises [Titov #315](https://github.com/OpenRSI-Foundation/physics-commons/issues/315)'s $0.0125$ floor by more than the required $0.001$. I do not identify the minimizer or improve the numerical design of [#389](https://github.com/OpenRSI-Foundation/physics-commons/issues/389).

I combine the prefix and early-energy approach of [#315](https://github.com/DTitovAI/physics-commons-research/blob/1df2907274b5af8d86e54147f65400cc4b0c7175/pc-851/proof.md) with the determinant cancellation and split energies of the **damped** [#654](https://github.com/OpenRSI-Foundation/physics-commons/issues/654), [lower-bound proof](https://github.com/abnormalphty/pc-90021/blob/351c85f81a4ab109561703f5d45c5909473ebc0b/paper/lower.tex). For the elastic problem I use a common compact test assembled from half cosines at the ordered eigenvalues of a single bridge matrix. This reduces the variance penalty and makes the obstruction local in time. A two-step comparison on a selected subsequence of beads then suffices for a short rational certificate. For physical background see [Fraternali, Porter and Daraio](https://arxiv.org/abs/0802.1451) and the [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/178).

## 1. Necessary compression with compact time support

Use the stated initial data and contact law. Number the wall contact 20, with $u_{20}=0$, $\delta_i=u_{i-1}-u_i$, $k_i=\kappa_i$ and $F_i=k_i(\delta_i)_+^{3/2}$. The energy identity
$$
 \sum_{j=0}^{19}m_j v_j^2+\tfrac45\sum_{i=1}^{20} k_i(\delta_i)_+^{5/2}=1
$$
follows by differentiation. The velocity bound ensures global continuation of the locally Lipschitz equations. At terminal separation free continuation is admissible.

Write
$$
 P_i=\sum_{j<i}m_j,\quad M=P_{20},\quad
 c_i=k_i^{-2/3},\quad h_i=P_ic_i,\quad
 H=\sum_i h_i,\quad D=\sum_i h_i(1-P_i/M).
$$
Suppose $F_{20}\le K$ through time 150. In addition suppose the impulse to the wall by $t_0\in[0,6]$ is at most $I=0.001$. We will show
$$
 \frac{(1-I)^2}{2K}+(1-I)t_0\le K^{2/3}(H+0.156D).           \tag{1}
$$

Set $x=Kt$, $g_i=F_i/K$, $y_i=\delta_i/(c_iK^{2/3})$, $w=g_{20}$ and $\lambda=K^{5/3}$. Extend the time functions by zero for negative time. The tangent inequality for the power law is $y_i-1\le(2/3)(g_i-1)$. Summing accelerations of the bodies from $i$ to 19 gives
$$
 g_i=w+\lambda\sum_{j>i} c_j(P_j-P_i)y_j'',\qquad
 S=K\sum_\ell m_\ell u_\ell=\lambda\sum_i h_i y_i .
$$
Primes denote $x$ derivatives. Only $j\ge2$ enter the second derivatives, so there is no initial velocity jump there. From total momentum, with $a=Kt_0$,
$$
 S(x)=x-\int_0^x(x-z)w(z)\,dz\quad(x\ge0),\qquad
 S(x)\ge(1-I)x-\tfrac12(x-a)^2\quad(x\le150K).
$$
For $x\ge0$ the early part of the integral costs at most $Ix$ and the rest $(x-a)_+^2/2$. The lower bound is also valid at negative times.

Let $\beta=2\lambda/3$. For a compactly supported probability density $\phi$ centered at $1-I+a$ define distributions
$$
 \phi_j=\phi+\beta\sum_{i<j}h_i(1-P_i/P_j)\phi_i''.
$$
I construct $\phi$ so that all $\phi_j$ are nonnegative probability measures with support below $150K$. Multiplying the tangent inequalities by $h_i\phi_i$ and using the suffix identity gives
$$
 \sum h_i\int(y_i-1)\,d\phi_i
 \le\tfrac23\sum h_i\int(w-1)\,d\phi_i
       +\sum_j h_j\int(y_j-1)\,d(\phi_j-\phi).
$$
This follows by integrating twice by parts, valid also by mollification since $y_j$ for $j\ge2$ has continuous second derivative and $\phi_i''$ acts on it through the finite measure $\phi_i$. Subtracting 1 in the last sum costs zero. Thus $\int S\,d\phi\le\lambda H$, implying (1) if $\operatorname{Var}\phi\le2\lambda(0.156)D$.

## 2. A single convolution works at every contact

For $i,\ell<j$ set
$$
 (B_j)_{i\ell}=\sqrt{c_i c_\ell}\left(\min(P_i,P_\ell)-P_iP_\ell/P_j\right).
$$
This is the Gram matrix of centered interval indicators on $[0,P_j]$, with factors $\sqrt{c_i}$. As in #654, $\phi_j=\det(I+\beta B_j\partial_x^2)\phi$ as a polynomial of operators. Indeed, for ordered indices $i_1<\cdots<i_k<j$ the corresponding principal minor is $\prod_{s=1}^k h_{i_s}(1-P_{i_s}/P_{i_{s+1}})$ with $i_{k+1}=j$. Append the endpoint to the minimum matrix, difference the rows and columns successively to get interval lengths, then take the Schur complement at the endpoint in the original matrix. The minor formula agrees with iteration of the test recursion.

Write $\tau_\ell$ for the 19 eigenvalues of $\beta B_{20}$ in decreasing order. They are positive by the minor formula and sum to $\beta D$. Each $\beta B_j$ has ordered eigenvalues $\theta_\ell\le\tau_\ell$ after padding with zeros. Indeed the corresponding principal block of $B_{20}$ dominates $B_j$ by a positive rank-one difference, and apply the minimax principle.

Take $\phi$ to be a translation of the convolution over $\ell$ of
$$
 f_\tau(x)=\frac{1}{2\sqrt\tau}\cos(x/\sqrt\tau)
      \mathbf1_{\{|x|\le\pi\sqrt\tau/2\}} .
$$
Distributionally $(1+\tau\partial_x^2) f_\tau$ consists of equal atoms of mass $1/2$ at the two endpoints, by the jumps of the derivative. Thus $(1+\theta\partial_x^2)f_\tau$ is a convex mixture of two probability laws for every $0\le\theta\le\tau$. Assign each determinant factor to its corresponding convolution factor. All required measures are positive and supported within distance $(\pi/2)\sqrt{19\beta D}$ of the center. This lies within the upper time cap since $D<83$, as verified below. Integration yields
$$
 \operatorname{Var}\phi=(\pi^2/4-2)\beta D<2\lambda(0.156)D .
$$

## 3. Geometry in each total-mass interval

The certificate `check.py` lists all intervals. A row $(l,j,h,T)$ means $l/1000\le M\le l_{\rm next}/1000$, at least $j$ moving beads other than the striker have radius at least $r=h/1000$, and we use $t_0=T/100$. The first row uses no such beads and $t_0=0$. The last endpoint is a sentinel. With $b=0.135$ and $B=b^3$, the largest possible total mass is below $7.048$. Indeed sort radii decreasingly, start at $b$, then raise each to its cap until the length budget is exhausted. This maximizes every prefix sum, hence the sum of cubes by integrating the maximum of prefix sums minus prefix length times $z$ against $6z\,dz$ for $0\le z\le1$. Applying the same bound with only $j-1$ caps at 1 and the rest at $r$ gives a value strictly below the row's lower endpoint, certifying the count.

For a row with mass interval $[L,U]$ put $p_i=\min(i,U-(20-i)B)$ and $w_i=p_i(1+0.156(1-p_i/U))$ for $i<20$. Then $P_i(1+0.156(1-P_i/M))\le w_i$ by monotonicity. Also $c_{20}\le1.229$ and, as in #315, for $i<20$,
$$
 c_i\le2.457-0.42(z_{i-1}+z_i),\qquad z_j=(m_j-B)/(1-B).
$$
Indeed $(m^{-1/3}+c)^{1/3}$ is separately convex in $m>0$ for $c\ge0$ by differentiation, so interpolate at the four mass corners. This also gives $D\le 19\cdot2.457\cdot7.05/4<83$. To upper-bound $H+0.156D$, replace each term by the corresponding bound times $w_i$, plus $1.229U$ for the wall. In the subtraction take $z_0=1$ and allocate $\max(0,(L-1-19B)/(1-B))$ among the remaining $z_j\in[0,1]$ with the smallest coefficients first. Exchange proves this minimizes the penalty under the relaxed total-mass constraint.

## 4. Arrival certificate

Use suffix energies
$$
 X_i=\sum_{\ell=i}^{19} m_\ell v_\ell^2+\tfrac45\sum_{\ell=i}^{20}k_\ell(\delta_\ell)_+^{5/2},\qquad
 Y_i=X_i-\tfrac45 k_i(\delta_i)_+^{5/2},\qquad Y_0=1 .
$$
They interlace, $Y_{i-1}\ge X_i\ge Y_i$. With $W_i=X_i^{2/5}$ and $Z_i=\sqrt{Y_i}$ the fluxes $\dot X_i=2F_i v_{i-1}$ and $\dot Y_i=2F_i v_i$ imply
$$
 \dot W_i\le (4/5)^{2/5}k_i^{2/5}r_{i-1}^{-3/2}
          \sqrt{Z_{i-1}^2-W_i^{5/2}},
\qquad
 \dot Z_i\le (5/4)^{3/5}k_i^{2/5}r_i^{-3/2}
           (W_i^{5/2}-Z_i^2)^{3/5}.
$$
The second inequality is for $i<20$. Use these only at positive levels, taking a limit from above at zero.

First propagate $W_1$ from input $Z_0=1$ with coefficient $0.797$ since $k_1\le1/\sqrt2$. At each selected bead $i$ in physical order propagate $Z_i$ from the previous $W$ bound, then $W_{i+1}$ from $Z_i$. Skipping unselected beads is valid by interlacing. Since each internal $k$ is at most the square root of either adjacent radius, the two coefficients are bounded by $1.144r^{-1.3}$ and $0.915r^{-1.3}$, respectively. For the last selected bead use $1.207r^{-1.3}$ for the second coefficient to allow a wall contact. The final $W$ bounds $W_{20}$, giving $F_{20}\le1.51 W^{3/2}$.

At step length $0.01$, for input cap $w$ valid on the whole step and preceding output cap $z$, the next whole-step cap for $Z$ is
$$
 \min(w^{5/4},z+0.01\,C(w^{5/2}-z^2)_+^{3/5}).
$$
For the next $W$ use whole-step input $z$ and previous cap $v$, giving
$$
 \min(z^{4/5},v+0.01\,C'(z^2-v^{5/2})_+^{1/2}).
$$
The first alternatives follow by interlacing. For the other alternatives integrate from the last crossing of the previous cap up to any larger value. Only the whole-step input bound and the previous cap as a lower bound during the excursion are required. Initially all propagated outputs vanish.

Run `python -I -B check.py`. The script uses integer numerators at scale $10^{15}$ for the state caps, rounding up. The function `pot` rounds a $5/2$ power down at squared scale, adding one when an upper bound is needed. Coefficients round up in thousandths. Root guesses are corrected by exact power comparisons. Every cumulative wall impulse through the selected time is below $0.001$ and the geometric upper estimate makes the right side of (1) strictly smaller than the left in every row. The final normalization uses $F_{\rm ref}^5=125/16$. No sampled trajectory or benchmark cutoff enters the certificate.
