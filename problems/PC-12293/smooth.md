# A smooth fixed domain without a logarithmic remainder

This is a counterexample for the ordinary site digitization with free edges. The lattice origin, free boundary rule and domain are fixed throughout. The obstruction is present with the **exact lattice volume** subtracted. We first prove the obstruction without any critical-point theorem. In [surface.md](surface.md) we show that a first-order surface term really does exist in important cases, including the critical nearest-neighbor model.

## 1. What the counterexample rules out

For a bounded open set $\Omega$ write $D_n=n\Omega\cap\mathbb Z^2$, $a=1/n$, and use every spin interaction contained in $D_n$, once. A pattern count of radius $r$ is
$$
 C_P(D)=\#\{z\in\mathbb Z^2:(D-z)\cap B_r=P\},
 \qquad \varnothing\ne P\subseteq B_r=[-r,r]^2\cap\mathbb Z^2.
$$
We allow the full pattern too. Every sum of a translation-invariant weight on such windows, vanishing on the empty window, is a linear combination of these counts. They include volume, inner and outer boundary site counts, broken-bond perimeter, and counts of steps and corners.

**Claim.** There is a bounded simply connected $C^\infty$ domain with a smooth embedded Jordan boundary such that the following holds simultaneously for all fixed translation-invariant finite-range nonnegative even spin-product couplings with strictly positive horizontal and vertical nearest-neighbor couplings. Their inverse-temperature factor is included in the couplings. For every finite $r$ and every choice of real coefficients, put
$$
 T_n=c_2n^2+c_1n+c_{\log}\log n+c_0+\sum_P c_P C_P(D_n).
$$
Then for every $0<\alpha<1$,
$$
 \limsup_{n\to\infty} n^{-\alpha}
       |\log Z(D_n)-T_n|=\infty .                               \tag{S1}
$$
The domain can instead be given any prescribed finite number of disjoint smooth holes. In particular the construction applies to a plane annulus of Euler characteristic zero as well.

The class includes the nearest-neighbor model and the genuinely nonplanar model with an arbitrarily small positive pair coupling on **both** diagonals of every plaquette, at their respective critical temperatures. For the latter model the crossings cannot be dismissed as a choice of drawing. The number of edges of large squares is asymptotic to four times the number of vertices, exceeding the simple planar bound. A positive finite transition temperature follows, for instance, from high-temperature uniqueness and comparison with the ordered nearest-neighbor model at low temperature.

Take the volume coefficient to be the actual bulk pressure. Allow any fixed continuum surface functional of the domain divided by $a$, including an integral of an orientation-dependent tension, by choosing $c_1$. Alternatively use fixed weights on the actual discrete boundary patterns. Equation (S1) excludes the requested logarithmic asymptotic after all these subtractions, even taken together. For the expression with continuum area in Giuliani's (5.1) one can instead use $c_2$. The coefficients may depend on the interaction and the **completed** domain. We do not allow them to be fitted anew at each mesh. A rule subtracting nonlocal corrections depending on the entire digitized domain at each scale would be a different problem.

## 2. A strict local interaction detectable at arbitrary fixed distances

Fix an integer $k\ge2$. For now all nonempty even shapes have max-diameter at most $k$, all couplings lie in $[0,k]$ and both nearest-neighbor couplings are at least $1/k$. There are finitely many shape parameters, with no need to impose square symmetry.

Take a horizontal free edge with occupied rows at and below $y=-1$, locally. Add a pair of neighboring sites $(x,0),(x+1,0)$, called a tab. Make $m$ **pairs** of tabs. In each pair let the left coordinates be $x,x+D$ for $D=6k+10$. Leave more than $2k+2$ sites between different pairs. The base rows $y=-1,-2$ below each pair are present. No other changes are needed. Name all left tabs group A and all right tabs group B.

There are four domains according to whether each of A and B is added in its entirety. Write $F_{ij}$ for the log partition functions with $i,j\in\{0,1\}$. Then
$$
 F_{11}-F_{10}-F_{01}+F_{00}\ \ge\ c_k m,\qquad c_k>0 .         \tag{S2}
$$
The constant is independent of everything outside the indicated configurations. Every count of radius at most $k$ has **zero** mixed difference because no window sees both groups.

Here is a proof of (S2). Work on the largest graph and include the extra sites as independent free spins when their interactions are absent. This only adds terms affine in $i,j$. Scale every coupling involving A by $t$ and every coupling involving B by $u$, for $0\le t,u\le1$. No coupling involves both. Thus the mixed partial derivative of the log partition function is a sum of covariances of spin products with nonnegative prefactors.

For clarity, in this ferromagnetic model all such covariances are nonnegative. For two independent copies $\sigma,\tau$ put $\omega_i=\sigma_i\tau_i$ and write subscripts that are sets for products. Conditionally on $\omega$, the law of $\sigma$ has couplings $K_C(1+\omega_C)\ge0$, with $K_C$ the current coupling. All its spin-product means are nonnegative by expanding $e^{K\sigma_C}=\cosh K(1+\tanh K\,\sigma_C)$. Moreover
$$
 \operatorname{Cov}(\sigma_e,\sigma_f)
 =\tfrac12\,\mathbb E\!\left[
   (1-\omega_e)(1-\omega_f)\mathbb E(\sigma_e\sigma_f\mid\omega)
                         \right]\ge0 .                          \tag{S3}
$$
This also proves monotonicity of every spin-product mean under increasing any nonnegative coupling, by differentiation.

For $t,u\in[1/2,1]$ select the horizontal top bonds $e,f$ of a matched pair. Of the four endpoints in horizontal order, assign the inner two type $\omega=-1$ and the outer two type $\omega=+1$. Join the inner two by a nearest-neighbor path via row $-1$. Join the outer two by descending at their own columns and traversing row $-2$. The paths are disjoint. Fix the corresponding type throughout each path. This event has probability bounded below in terms of $k$ alone. In fact a spin in either copy has both conditional probabilities at least $(1+e^{2H_k})^{-1}$ where $H_k$ bounds the total absolute coupling incident to one site, and one can prescribe both spin values at every path site. One may take $H_k=k\,2^{(2k+1)^2}$.

On this event $\omega_e=\omega_f=-1$ and all path bonds have conditional coupling at least $1/k$. Keep just those bonds in the conditional spin law. By monotonicity, the conditional mean of the product of the four endpoints is at least its value on the two independent chains, bounded below by $\tanh(1/k)^{2D+6}$ (the total path length is $2D+6$). Hence (S3) gives a positive uniform lower bound for this pair. Summing over the $m$ matched pairs, using the two unscaled bond coefficients at least $1/k$ and integrating over the square $[1/2,1]^2$ proves (S2).

## 3. Simultaneous control of a family of meshes

We now construct the domain, allowing its surface coefficients to be chosen arbitrarily afterwards. Start with a smooth bounded domain whose top edge contains $0\le x\le1$ at $y=0$ with a fixed open strip below it. A concrete choice is a large disk whose upper boundary is made flat near this interval by a smooth cutoff. Use the usual step obtained from $e^{-1/t}$ for $t>0$, extended by zero for $t\le0$, divided by its sum with the reflected function at $1-t$, to interpolate between the flat line and the original circular graph away from the segment. Take a disk tangent to the line and use the upper interpolation only where the disk's lower boundary is well below the strip. This gives a simple smooth curve, piecewise real analytic apart from finitely many joining points. If desired, take out disjoint small closed disks strictly in the interior, away from the strip.

Choose disjoint intervals $I_k=(2^{-k},2^{-k}+2^{-k-2})$ on the flat edge. At stage $k$ work only inside $I_k$. All previous selected meshes are protected. Choose an arbitrarily large integer $N$, larger than all earlier ones, and take
$$
 M=\lceil(\log N)^2\rceil,\qquad
 n_i=N+i,\quad 1\le i\le M,\qquad
 m=\lfloor N^{1-1/k}\rfloor .
$$
For each $n_i$, plan the $m$ pairs of tabs on its mesh. In physical units their four columns per pair are integer multiples of $1/n_i$, all within $I_k$. Require **none** of these columns to belong to any other mesh in the stage or to a protected mesh. To see feasibility, two current grids have at most $\gcd(n_i,n_j)+1\le M+1$ coincident columns in $[0,1]$. The earlier protected grids contribute at most a fixed finite number, independent of this $N$. A forbidden column excludes at most four choices for a pair start. The number of candidates is at least $|I_k|N-O_k(1+M^2)$ where constants may depend on earlier stages. Greedy spacing removes only $O_k(1)$ candidates per chosen pair. Since $m=o(N)$ at fixed $k$, the required choices exist.

Each of the selected columns can be turned on by a positive bump centered there, and otherwise left alone. In detail, for half-width $w$ use
$$
 e^{-1/w}\,\psi((x-x_0)/w),\qquad
 \psi(s)=\begin{cases} e^{1-1/(1-s^2)},&|s|<1,\\0,&|s|\ge1.\end{cases}
$$
Choose widths so small that the supports are disjoint, lie in $I_k$, have widths at most $2^{-k}$, avoid all other sample columns of all selected and protected grids, and give heights less than $1/(2(N+M))$. All these exclusions are finite at this stage. Since the domain is open, a selected site of the top row is absent at height zero of the graph and present when the bump is turned on. No other lattice site changes on that mesh. In particular the four graph choices for each mesh can be made **independently**. Two adjacent added sites can arise from two disjoint positive bumps.

For each mesh there are four choices. Fix the model parameters and the coefficients in $T_n$, allowing radius $k$. For each mesh, by (S2) at least one choice gives
$$
 |\log Z(D_n)-T_n|\ge c_k m/4.                                  \tag{S4}
$$
To make this simultaneous over parameters, bound the absolute values of the coefficients by $k$ at this stage, and include the entire compact set of shape couplings specified in Section 2. Use a net in these finitely many parameters of mesh $N^{-3}$ in sup norm, within the allowed ranges. Its size is at most $C_k N^{C_k}$. For each choice of graph, the expression inside the absolute value in (S4) is $C_k N^2$-Lipschitz in those parameters. Every pattern count is bounded by $C_k N^2$ and the derivative in each shape coupling is a sum of expectations of products of modulus one, with at most $C_k N^2$ translates.

Choose each of the $M$ four-way decisions independently and uniformly for this existence argument. The probability that some net point fails (S4) on every mesh is at most
$$
 C_k N^{C_k}(3/4)^M<1
$$
for sufficiently large $N$. Fix a successful set of decisions. By the Lipschitz bound every allowed parameter vector gives an error of at least $c_k m/8$ on at least one of the selected meshes. We may and do take $N$ so large that this is at least $(N+M)^{1-2/k}$. Protect these meshes at every subsequent stage. The construction uses finite choices, and any successful assignment may be used.

## 4. The limiting domain

The sum of the chosen bumps defines one fixed graph. Derivatives of order $j$ on each support are bounded by $C_j w^{-j}e^{-1/w}$. The supports are disjoint and the bounds tend to zero at the sole accumulation point. Extending each derivative by zero there gives smoothness of every order, for example by repeated use of the mean value theorem. The graph introduces no holes and the strip below it remains inside the domain. The widths can always be decreased to make the change arbitrarily small in any prescribed finite number of smooth norms.

Each fixed interaction, finite observation radius and coefficient vector lies in every sufficiently late stage's parameter class. For a smaller radius its pattern functional is represented at larger radii by summing over extensions of each nonempty pattern. This introduces no growth of individual coefficients. Thus the completed domain has, at unbounded $n$, errors at least $n^{1-2/k}$ with $k\to\infty$, proving (S1).

The conclusion concerns general smooth domains, including boundaries with arbitrarily small features. It does not decide the logarithmic term for a disk, for analytic boundaries, for averaged lattice positions, or for a prescribed additional nonlocal subtraction. The proof uses no preprint statement about the critical trajectory. The critical point enters only in the application, since (S1) itself holds throughout the indicated ferromagnetic class.
