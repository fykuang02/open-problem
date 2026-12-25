# Exact velocity identity and propagation of two spin factors

Use the hopping-one Hubbard Hamiltonian, product trace $\omega$ and current of [the upper bound](upper.md), with $\chi=1/8$, $D=i[H,\cdot]$. We study
$$
        t\to\infty,\qquad \lambda=U\sqrt t\to0 .
$$
This allows $|U|t$ to become arbitrarily large. Below $p$ is a fixed real Fourier argument unless stated otherwise. A velocity variable has probability law
$$
             d\nu(v)=\frac{\mathbf1_{|v|<2}}{\pi\sqrt{4-v^2}}\,dv .
                                                                    \tag{V1}
$$
We will prove strong propagation at momentum $p/t$ of one and two factors with this velocity law. The two-factor statement includes transport across zero separation. This last feature is needed to compute the first loss of current memory.

## 1. Fibers and spin bilinears

Use the anchored word coordinates of (U2) at momentum $q$, so a local density $X$ has transform $X(q)=\sum_b e^{-iqb}X_b$, where $X_b$ is the coefficient vector for words starting at site $b$ after translation back to the origin. For real $q$,
$$
       (X(q),Y(q))=\sum_b e^{iqb}\omega(X^\dagger\theta_bY).
$$
An inner product is linear in its second argument. Thus $X(q)$ corresponds formally to the operator sum $\sum_b e^{iqb}\theta_b X$. Use ordinary Fourier transformation for the full trace space. Its complement of constants is the direct integral of these shape spaces.

For clarity, take site letters to be ordered subsets of four Majoranas (two real generators per spin species), with unit phases if desired. They are orthonormal at infinite temperature. Degree counts Majoranas. The generator $D(q)$ is skew-adjoint after closure on finite words for real $q$. In fact a local even term must touch the word and raises degree by at most two. Absolute matrix column and row sums on degree at most $m$ are bounded by $C(1+|U|)(m+1)$ by the fixed range and the adjoint relation. Repetition gives a dense set of analytic vectors, yielding the closure by the analytic vector theorem. On local words the exponential agrees with the physical action, first for small times by the commutator series, then by composition in the direct integral and pointwise continuity from the boundary expansion in the proof of (U2). The only terms shifting the left anchor are the hopping bond crossing the first site and its reverse. Their block norms are bounded by a constant, since a single bond commutator has bounded norm in the trace space, and shifts have length one. No nonzero commutator removes the whole acting bond by trace cyclicity on it. Consequently
$$
       \|D(q)-D(q')\|\le C|q-q'|
                                                                    \tag{V2}
$$
for real momenta, with the same domain. The bounded differences extend analytically to complex momenta by the two phases, with $\|D(q)-D(\Re q)\|\le C|\Im q|e^{|\Im q|}$. At complex $p$ in a fixed compact set, $G_t=tD(p/t)$ therefore generates a group bounded by $e^{C|\Im p|\,|a|}$ at real parameter $a$ for large $t$. This analytic extension follows also by the bounded perturbation series.

Let $s=2S_0^+$ with $S^+=S^1+iS^2$, and $e_b=S_0^b/\sqrt\chi$ for Cartesian components. All have norm one. Write
$$
 K=\operatorname{ad}_{\mathcal J^3},\qquad
        \operatorname{ad}_A X=[A,X],\quad
        \mathcal J^3=\sum_x j_x^3 .
$$
A local finite-range bilinear in the positive spin channel has a Laurent polynomial symbol $f(k)$ in the sum of $c^\dagger_{k+q/2,\uparrow}c_{k-q/2,\downarrow}$, multiplied by two. Our convention is $c_x=\int e^{ikx}c_k\,dk/(2\pi)$ in the formal Fourier notation. The inner product is the integral of the product of symbols with the first conjugated. This is just the tracial pairing $\omega((c_i^\dagger c_j)^\dagger c_m^\dagger c_n)_c=\delta_{im}\delta_{jn}/4$ with indices including spin, followed by Parseval. One may use finite periodic sums and then Laurent orthogonality. At momentum $q$ the symbol of $s$ is one, and on this channel
$$
            K(q)=2\sin k\cos(q/2),\qquad
            D_{U=0}(q)=4i\sin k\sin(q/2).                         \tag{V3}
$$
Indeed the kinetic energy is $-2\cos k$ and the current symbol is $2\sin k\,\sigma^3/2$. The interaction commutes with the local spin. We get the **exact** source identity
$$
            G_t s=i p_t K(p/t)s,\qquad p_t=2t\tan(p/(2t)).          \tag{V4}
$$
All these polynomial identities extend to small complex $q$ by continuation in the anchored representation. In particular at $q=0$ the positive-channel vectors generated from $s$ are polynomials in $v=2\sin k$ with law (V1). On the three normalized spin bilinears with symbols $f(v)$, a total spin commutator acts on the spin label alone, and a uniform spin-current commutator acts by the same matrix times $v$. This follows by multiplying one-particle matrices. The current vector $\mathcal J^a$ itself is the constant Cartesian spin slot multiplied by $\sqrt\chi\,v$. The scalar channel is orthogonal to these slots.

## 2. The cutoff commutator

Choose a real smooth function $\phi$ equal to one on $[0,1]$ and zero on $[2,\infty)$. Let $C_{ij}=\mathbf S_i\times\mathbf S_j$ and
$$
 Z_t=\sum_{i<j}\phi((j-i)/t) C_{ij}^3,\qquad
 A_t=K+\lambda C_t,\qquad C_t=t^{-1/2}\operatorname{ad}_{Z_t}.
$$
All commutators act in the fiber under discussion. With $f_r=\phi(r/t)$ let $d_{r+1}=d_{-r}=f_r-f_{r+1}$ for $r\ge1$ and $d_0=d_1=0$. By (U4) and summing differences of the weights,
$$
 [G_t,A_t]=\lambda B_t,\qquad
 B_t=\sqrt t\,\operatorname{ad}_{\sum_{x,y}d_{y-x}
                          (\mathbf j_x\times\mathbf S_y)^3}.       \tag{V5}
$$
Indeed $D Z_t$ has the same-bond term $\sum A_x^3$ of (U4), which cancels the interaction derivative of $\mathcal J^3$ after multiplication by $U$. The kinetic derivative of the current sums to zero. Every other term comes from a spectator outside the bond. Its weight is the indicated difference, with the cross product changing sign for the opposite endpoint. The on-site interaction commutes with the entire spin area. This derivation first uses finite-range translation-invariant derivations on local words and the Jacobi identity. No global operator with an unbounded spatial kernel has been applied.

We record **uniform microscopic degree estimates**. On degree $m$ and at $q=p/t$ for $p$ in a compact complex set,
$$
       \|K(q)\|\le C(m+1),\qquad
       \|C_t(q)\|+\|B_t(q)\|\le C(m+1)^2 .                         \tag{V6}
$$
The first preserves degree. The last two change it by $\pm2$ only, since each acting monomial in their defining sums is quartic and a commutator of even Majorana degree is nonzero only for an odd number of shared Majoranas. For degree increase exactly one Majorana is shared. For each input the sum of squared coefficients of transitions, counted before combining, is at most $C(m+1)$ by choosing this index and summing the squared displacement weights. Each is $O(t^{-1/2})$ on $O(t)$ displacements. For each output there are at most $C(m+2)^3$ choices of the three new Majoranas, and the removed fourth then has boundedly many possibilities. In fact the quartic interaction is two local bilinears, each on one site or a nearest-neighbor bond. The incomplete bilinear must be completed within distance one of its surviving member. These counts hold after anchoring, since all choices determine the input up to translation. The anchor phases and their inverses are bounded by $e^{C|\Im p|}$ as every shift has length at most $2t+3$. Cauchy–Schwarz over the choices at each output gives the asserted bounds. Use adjoints at conjugate momentum for the decreasing block. The quadratic estimate follows by the single-site choice and finite-range hopping. In particular the constants do not depend on a microscopic diameter of the input.

## 3. A graph approximation at weak interaction

Put $X_{m,t}=A_t^m s$ in the fiber at $p/t$. It is obtained from the same local density at every momentum by iterated commutation, and at fixed $m$ has degree at most $2m+2$ and support of length $O_m(t)$. Set $Y_{m,t}=G_t X_{m,t}$. On these finite words the exact recursion is
$$
 \begin{aligned}
 X_{0,t}=s,\quad &Y_{0,t}=ip_t K s,\\
 X_{m+1,t}=A_t X_{m,t},\quad
 &Y_{m+1,t}=A_tY_{m,t}+\lambda B_t X_{m,t}.                        \tag{V7}
 \end{aligned}
$$
Thus for each fixed $m$, as $t\to\infty,\lambda\to0$,
$$
       X_{m,t}\to v^m s,\qquad Y_{m,t}\to ip v^{m+1}s               \tag{V8}
$$
in anchored shape norm, locally uniformly in real $p$. This uses (V6) and the finite-range action of $K$ at fixed degree, so there is no large factor $t$ multiplying an uncontrolled norm error. Rotation gives every Cartesian slot by linear combinations of these lifts, including a neutral slot. In the negative spin channel one can equivalently use the negative of $A_t$. One can project onto the desired spin charge because dynamics commutes with rotations, including the rotation about axis three.

Here and below the following simple implication of graph approximation is used. Suppose a limiting skew-adjoint generator has a core such that for any finite list in it one has microscopic lifts of the vectors and generator images with converging Gram matrices, including test vectors in the limiting space. Then their unitary evolutions admit the corresponding approximations on every bounded time interval. For an explicit proof take a trajectory from the generator domain and approximate it by a polygonal path whose vertices are core vectors. Before approximating the vertices use the uniform continuity of the derivative and of the generator image along the trajectory. Then approximate the finitely many vertices in graph norm, to error small compared to the mesh size. The initial discrepancy and integrated norm of the equation residual can be made arbitrarily small. Lift this finite path. Norm convergence of the path data gives the same residual bound in the microscopic problem, and Duhamel bounds the error by the initial discrepancy plus that integral. Approximation of arbitrary initial data follows by unitarity. This proves the implication for either time direction. In (V8) polynomials are a core for bounded multiplication by $ipv$. Hence the free group on a single slot multiplies by $e^{ipav}$ at scaled time $a$.

## 4. Two factors at a fixed total momentum

We justify the tensor product, including crossing of the two centers. We use two distinct spin charges, either $+,0$ or $+,-$. For a compactly supported smooth momentum function $h$ and two centered even local densities $X,Y$, form the vector
$$
  \mathcal B_t(h;X,Y)=
   \sum_{x,r}e^{ipx/t}b_t(r)(\theta_x X)(\theta_{x+r} Y),
   \qquad b_t(r)=t^{-1/2}\int e^{ikr/t}h(k)\frac{dk}{2\pi},           \tag{V9}
$$
subtracting the constant trace of each product. This notation means the fiber at $p/t$. Anchor the first center at zero before folding the shapes. The center offset sum converges absolutely for fixed $t$. Real $p$ suffices.

For inputs of degree at most $m$ supported in $[-Ct,Ct]$ there is a bound independent of $t$ for all sufficiently large $t$,
$$
 \|\mathcal B_t(h;X,Y)\|\le C_{m,C}\left(\|h F\|_{L^2}
                                    +\|h F\|_{L^1}\right),\quad
 F(k)=\|X((p-k)/t)\|\|Y(k/t)\| .                                  \tag{V10}
$$
Use $dk/(2\pi)$. Indeed at fixed offset $d$ between the two actual left anchors of words, the coefficient for the two shapes $P,Q$ is
$$
       t^{-1/2}\int e^{ikd/t}h(k)
                  X((p-k)/t)_P Y(k/t)_Q\,\frac{dk}{2\pi}.
$$
The square sum over all $d,P,Q$ before multiplying the words gives the squared first term by Parseval with no aliasing at large $t$. On disjoint supports the product has bounded multiplicity since the output can be partitioned into a pair of shapes in at most $2^{2m}$ ways. To handle intersections, fix a common site, for example the first, its indices in the two lists and the finite letter pattern. Reanchor both words there, preserving their coefficient norms at fixed momentum. The phase at this offset splits into a product of a phase on each word. Relative to the common site and up to signs, the output coefficient is bounded by
$$
                 \sum_Z |x(A,B,Z)|\,|y(D,B,Z)|.
$$
Here $A,D$ are the two exclusive lists, $B$ are common surviving sites, and $Z$ are common sites removed by multiplication. Cauchy–Schwarz over $Z$ followed by summing squares over $A,D,B$ bounds the norm by the product of the two input norms. The output occupies an interval of length $O_C(t)$ relative to the common site. Folding by translations thus costs at most $C'\sqrt t$, compensated by the outside factor $t^{-1/2}$. This proves the second term of (V10). The constant output is removed. For shapes of bounded support independent of $t$ this entire intersection estimate tends to zero.

For finite microscopic shapes fixed independently of $t$, smooth spatial profiles of the relative coordinate $r/t$ represent limiting pair amplitudes in
$$
                    L^2(dr\,d\nu(v)d\nu(w)).
$$
Here $r$ in the continuum measure denotes the signed position of the second slot relative to the first, and $v,w$ are their velocity variables. This assertion for polynomials in the velocities follows by Riemann sums. Away from contact by more than a fixed number of sites the two shapes are recovered uniquely as clusters, with their roles distinguished by charge. For this pairing choose an orthonormal basis of definite spin charge within each one-site Majorana degree. This is possible since spin rotation about the third axis preserves that degree. Terms of bounded separation cost $O(t^{-1/2})$ in norm. One may first take actual finite representatives of each anchored one-slot vector. Bounded microscopic shifts of the representatives do not change the Riemann limit. Smooth compact profiles can be replaced by bounded piecewise smooth compact profiles by deleting small neighborhoods of their jumps, or by Schwartz profiles by truncation. In particular (V9) gives the inverse Fourier transform of $h$ as relative profile for fixed inputs. A family is said to represent an amplitude when the limiting norm error against finite lists of these lifts can be made arbitrarily small with the same approximation of the amplitude. The Gram matrices of represented families converge. Estimate (V10) proves this property also for products whose input fibers converge as in (V8). Indeed subtract the fixed microscopic representatives in the two factors successively in (V10), using (V8) on the compact frequency interval. A factor linear in its macroscopic momentum in (V8) can also be transferred into the weight $h$ in the displayed offset formula.

The generator applied to (V9) differentiates each input, by the product rule on the full lattice. The statement holds on the closed domain by truncating the Schwartz offset sum at fixed $t$. Using (V7)–(V10) with polynomial spin-slot lifts and their derivatives gives graph convergence to multiplication by
$$
          i(p-k)v+ikw
$$
in the relative Fourier variable. Smooth compactly supported frequency functions times velocity polynomials form a core by truncation of $k$ and polynomial approximation. There is no exclusion of the contact surface in this core. By the graph argument, microscopic propagation at $\lambda\to0$ takes every represented pair family to the free two-slot group with generator
$$
           G_2=ipv+(w-v)\partial_r,\qquad
     (e^{aG_2}b)(r,v,w)=e^{ipav}b(r+(w-v)a,v,w).                  \tag{V11}
$$
For different choices of normalized Cartesian or circular components with the stated charges, the corresponding linear combinations follow by spin rotations. This completes the propagation proof.
