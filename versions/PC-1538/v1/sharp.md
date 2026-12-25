# Sharpness in the direction perpendicular to a lattice axis

In the notation of [the main theorem](theorem.md) put $C(j,n)=\langle\sigma_0\sigma_{(j,n)}\rangle$ in the common periodic limit. The vector $(-l,2l)$ is perpendicular to the horizontal lattice axis and has graph distance $2l$. We prove
$$
 \boxed{\displaystyle
 \lim_{l\to\infty} C(-l,2l)^{1/(2l)}=q_*:=e^{-a_\beta}.}         \tag{18}
$$
These correlations are positive. Hence the exponent in (14) cannot be increased even by allowing a larger constant. This proves equality of the off-axis and twist rates for the isotropic antiferromagnetic parameters in [the conjecture after Kanazawa's Theorem 6](https://arxiv.org/pdf/0808.3442#page=30). We use the row spacing as distance unit in the exponent. We do not address all anisotropic couplings in that conjecture.

A spectral radius alone would be insufficient. We prove that the limiting single-spin spectral measure reaches the edge of the odd spectrum. The key facts are a separation of the one-mode and many-mode contributions near that edge, analyticity in transverse momentum, and a lower exponential rate along a lattice axis.

## 1. Momentum in the odd sector

Use $T,S,F,C_N,B_i,b_z,q_z$ from [the cylinder calculation](theorem.md). For each fixed sufficiently large $N$ and $0\le d<N$ consider $\operatorname{Tr} T^M S^d$ and $\operatorname{Tr} F T^M S^d$. In the first trace the row after $M$ steps has spins $r_{j+d}$ if the bottom row is $r_j$. The periods are $(N,0),(-d,M)$. The second trace adds the spin reversal seam. For every sufficiently large $M$ these tori have the same homology sign rule as in [the skew-period calculation](periodic.md). The three nonzero winding classes have equal sign, so changing the period basis does not matter. The mode grid obeys
$$
 z^N=(-1)^i,\qquad w^M=(-1)^j z^d .
$$
For the determinant factors of the main proof,
$$
 \prod_w(1+b_z w)=1-(-1)^j(-b_z)^M z^d .
$$
The factors for conjugate $z$ are conjugates and the real modes have positive factors since $q_z<1$. Thus the product over $z$ is positive and gives precisely the positive square root needed for the Pfaffian, with the prefactor $B_i^M$. Subtracting the two traces as in (16) yields
$$
 \operatorname{Tr}_{\rm odd} T^M S^d
   =\sum_{\substack{I\subset\{z:z^N=1\}\\ |I|\ {\rm odd}}}
      \left(C_NB_0\prod_{z\in I}(-b_z)\right)^M
      \left(\prod_{z\in I} z\right)^d.                            \tag{19}
$$
Taking the discrete Fourier transform in $d$ determines the power sums of the $T$ eigenvalues in every translation eigenspace. Equality of these power sums for all sufficiently large integer $M$ determines the nonzero eigenvalues with multiplicities, by a Vandermonde system on their distinct nonzero values. Consequently each nonzero joint eigenpair in the odd sector has
$$
 S\text{ eigenvalue }z_I=\prod_{z\in I}z,\qquad
 |\lambda_I|/\lambda_N=(B_0/B_1)\prod_{z\in I}q_z.               \tag{20}
$$
Zero modes will cause no problem.

## 2. The joint spin spectral measure

Use a simultaneous orthonormal eigenbasis of $T,S,F$. Put a probability measure $\mu_N$ on $\mathbb T\times[0,1]$ using the squared coefficients of $D_0 v_N$ in this basis as weights, the first coordinate $z$ the eigenvalue of $S$, and the second $y=|\lambda|/\lambda_N$. All the weight is odd. Pass to a weakly convergent subsequence as $N\to\infty$ and denote the limit by $\mu$. By (20), $B_0/B_1\to1$ and continuity of $q_z$, its support lies in
$$
 \{(z,q_z): |z|=1\}\ \cup\ \{(z,y):0\le y\le q_*^3\}.             \tag{21}
$$
Indeed odd sets of size greater than one have at least three modes.

Since $T^*=TS$, the operator $T^2S=T^*T$ has eigenvalues $|\lambda|^2$. Also $D_j=S^{-j}D_0 S^j$ and $S v_N=v_N$. The cylinder limit and the common periodic limit therefore give
$$
 C(j-l,2l)=\int z^{-j} y^{2l}\,d\mu(z,y),\qquad
 |C(0,n)|\le\int y^n\,d\mu(z,y)\quad(n\ge1).                    \tag{22}
$$
The second estimate follows by taking absolute values in the spectral decomposition before passing to the limit. In particular the left side of (18) tends to the essential supremum of $y$ under $\mu$ by the elementary limit of probability norms. Lattice symmetry gives $C(0,n)=C(n,0)$, and the [axial determinant proof](axis.md) gives
$$
 \limsup_{n\to\infty}|C(n,0)|^{1/n}=p,\qquad p=-x=\tanh(\beta/2).
$$
Here $p>q_*^3$. In fact
$$
 m=\frac{1-p}{1+p}\sqrt{\frac{1+p+p^2}{p}}
   >\frac{1-p}{2\sqrt p}=\sinh\!\left(\tfrac12\log(1/p)\right)
$$
and $a_\beta\ge\operatorname{arsinh}m$, even if the minimizer in (15) is at the endpoint. Thus $p>q_*^2$. By (22) the spectral measure must put positive mass above $q_*^3$. In particular the moments $C(-l,2l)$ are strictly positive.

## 3. A one-mode weight cannot vanish on an open arc

For real $\theta$ set
$$
 G_l(\theta)=\sum_{j\in\mathbb Z} C(j-l,2l)e^{ij\theta}.
$$
By (14) the coefficients are bounded by $e^{-a_\beta\max(2l,|j|+l)}$. Thus these functions are analytic and uniformly bounded on every closed substrip of $|\operatorname{Im}\theta|<a_\beta$. By (22) and uniqueness of Fourier coefficients of finite measures, the $z$ marginal of $y^{2l}\mu$ has density $G_l(\theta)$ relative to $d\theta/(2\pi)$. In particular the marginal at $l=0$ is absolutely continuous and bounded.

Write $q(\theta)=q_{e^{i\theta}}$ and $U=\{\theta:q(\theta)>q_*^3\}$. By (21), on $U$ the part of the measure with $y>q_*^3$ is supported on the graph $y=q(\theta)$. Its projection has some density $A(\theta)$ with $0\le A\le G_0$. For almost every real $\theta\in U$,
$$
 0\le G_l(\theta)-A(\theta)q(\theta)^{2l}
       \le G_0(\theta) q_*^{6l}.                               \tag{23}
$$

The density $A$ has a real analytic representative on each component of $U$. Here are details of the continuation argument. Around each interior real point take a compact interval in $U$ on which $q\ge q_1>q_*^3$. The function $q$ has a nonzero analytic continuation to a neighborhood, using $R^2=2+2\cos\theta$ and the positive real branches in the formula for $L$. Define $H_l=G_l/q^{2l}$ there. By (23) the differences $H_{l+1}-H_l$ are bounded by $C e^{-\delta l}$ on the real interval for some $\delta>0$, first almost everywhere and then everywhere by continuity. In a small complex disk centered at the point with real diameter contained in the interval, they are bounded by $C e^{K l}$ for finite $K>0$. The two bounds imply geometric convergence of the series of differences on a smaller disk. Indeed in each half-disk the log modulus is bounded above by
$$
 \log C+l[-\delta+(K+\delta)\omega],
$$
where $\omega$ is harmonic measure of the circular arc with boundary values one there and zero along the open diameter. This follows from the subharmonic maximum principle. In the upper unit half-disk one can use $\omega=(2/\pi)\arg((1+z)/(1-z))$ and reflect for the lower half. Corner points may be excluded by adding arbitrarily small positive harmonic barriers diverging there. Thus $\omega$ is uniformly small near the midpoint. The analytic limit agrees with $A$ almost everywhere by (23).

Finally every connected component of $U$ contains a point of global maximum of $q$. On $0\le\theta\le\pi$ the variable $R=2\cos(\theta/2)$ decreases from two to zero, and $q$ has a single maximum there by the minimization in (15). The negative half is its reflection. If the essential supremum of $y$ were strictly below $q_*$, then $A$ would vanish on a neighborhood of each such maximum. Analyticity would make it vanish throughout $U$. This contradicts the positive mass above $q_*^3$. Hence the essential supremum is $q_*$ and (18) follows.
