# Long times in the dilute collision gas

This appendix treats the Poisson gas in its own space and time coordinates. We prove that its spin Drude weight vanishes and the normalized response collapses to a point on the ballistic scale. If the gas is obtained as a limit of a chain, this result applies in the iterated order with the gas limit taken first. No estimate here interchanges that limit with the long-time limit.

## 1. The stationary gas and response

Use unit intensity Poisson points on the real line with independent marks $k$ uniform on $[0,2\pi)$. Each point has a spin $S^a=\sigma^a/2$ and moves with velocity $v(k)=-2\sin k$. Spins are attached to the straight lines, with the normalized product trace on their matrices. When a left line 1 overtakes a right line 2, the two-line gate is
$$
      G=P\left[-\Pi_T-
           \frac{1+zw-2w}{1+zw-2z}\Pi_S\right],
            \qquad z=e^{ik_1},\quad w=e^{ik_2}.                    \tag{G1}
$$
Here $P$ is ordinary spin exchange and $\Pi_T,\Pi_S$ are the triplet and singlet projectors. Triple crossings and ambiguous gate parameters occur with probability zero. Almost surely the dynamics of any observable in a bounded spacetime region uses only finitely many lines and crossings, by the speed bound two.

Let $\tau$ denote the conditional spin trace, and $\omega$ its Poisson average. Write $\mathbb E_0$ for expectation with an additional line 0 at the origin of independent uniform mark. In the initial spin frame define
$$
     \nu_T=\chi^{-1}\mathbb E_0\sum_i
          \tau(S_0^3 S_i^3(T))\,\delta_{x_i(T)},\qquad \chi=1/4.    \tag{G2}
$$
Here $S_i^3(T)$ is conjugated back through the circuit. This normalization gives the difference of the final spin expectations with initial spin 0 up versus down and the others unpolarized. The signed measure is supported on $[-2T,2T]$ by finite speed and has total mass one by conservation of spin. Both facts can be seen by restricting first to a large finite initial interval. Exterior spins outside the forward cone have zero pairing, and all the remaining pairings stabilize by the backward cones. Its total variation is finite for each $T$ by the finite expected number of lines in that region.

We show
$$
  \lim_{T\to\infty}\int e^{i p x/T}\,d\nu_T(x)=1
       \quad(p\in\mathbb R),\qquad
      0\le\int x^2\,d\nu_T(x)=o(T^2).                             \tag{G3}
$$
Convergence of the rescaled response to $\delta_0$ also holds against every smooth compactly supported function. Along the way we identify the zero-frequency projection of the spin current. We do not assert positivity of the individual response coefficients.

## 2. The ordered spin area and large rapidities

Write $u(k)=\tfrac12\cot(k/2)$. Up to the overall minus sign, (G1) is
$$
        R_{ij}(d)=\frac{P_{ij}-id}{1-id},\qquad d=u_i-u_j ,
$$
as follows from $(z-w)/((1-z)(1-w))=i(u_1-u_2)$. On a finite set of lines define
$$
 Z=\sum_{x_i<x_j}(\mathbf S_i\times\mathbf S_j)^3,\qquad
 Y=Z+\sum_i u_i S_i^3 .                                            \tag{G4}
$$
The order is the spatial order at the observation time. $Y$ is preserved exactly. Indeed with $B=(\mathbf S_i\times\mathbf S_j)^3=i(S_i^3-S_j^3)P_{ij}/2$ and $A=u_i S_i^3+u_j S_j^3$, one has
$$
             (A-B)(P_{ij}-id)=(P_{ij}-id)(A+B),
$$
since $\{B,P_{ij}\}=0$ and $[A,P_{ij}]=-2id B$. Terms with any third line are unchanged since the crossing is of neighbors and the pair total spin is preserved.

One must control the difference of the rapidity terms in (G4). The rapidity itself has density $2/(\pi(1+4u^2))$ and no finite second moment. We prove the following estimate conditional on a finite initial interval containing $m$ lines, even with their initial positions fixed. With $\|\cdot\|_{2,\tau}$ the spin norm and expectation over the independent marks, for $\Lambda\ge1$,
$$
 \mathbb E\left\|\sum_{i=1}^m u_i(S_i^3(T)-S_i^3)\right\|_{2,\tau}
       \le C\left(\sqrt{m\Lambda}+m^{3/2}/\Lambda\right).           \tag{G5}
$$
All $m$ lines here evolve only with each other. The bound is independent of $T$.

To prove (G5), the following elementary reordering is useful. Given any word of adjacent interchanges starting in the initial spatial order, assign each exchange the matrix $R_{ij}(u_i-u_j)$ using the current left and right labels. The resulting unitary on the fixed labels depends only on the final order. Two opposite exchanges cancel by $R_{ij}(d)R_{ji}(-d)=1$, disjoint ones commute, and the adjacent braid holds because
$$
 R_{12}(a)R_{13}(a+b)R_{23}(b)
       =R_{23}(b)R_{13}(a+b)R_{12}(a).
$$
For the last equality expand the numerators. The triple products of transpositions agree, and the two-transposition terms agree using $P_{12}P_{13}=P_{13}P_{23}=P_{23}P_{12}$ and the reverse equalities. These are the defining relations for adjacent transpositions of a finite symmetric group. In particular one may first move a chosen label $i$ all the way to the left, then permute the remaining labels to their final order, and finally put $i$ into its final position. This artificial word can have more crossings than the physical word.

In each of the two sweeps involving $i$, its partners are distinct. The normalized partial trace of the conjugated $S_i^3$ over a fresh partner gives $d^2/(1+d^2)$ times $S_i^3$. This follows by expanding the conjugation, since the exchanged spin has zero partial trace and the cross terms cancel. Taking the partner traces in reverse circuit order thus gives a product of these factors. If $V$ denotes a single sweep,
$$
  \|V^\dagger S_i^3 V-S_i^3\|_{2,\tau}^2
    =2\chi\left(1-\prod_{j\ {\rm in\ sweep}}
         \frac{(u_i-u_j)^2}{1+(u_i-u_j)^2}\right)
    \le 2\chi\sum_{j\ne i}\frac1{1+(u_i-u_j)^2}.
$$
The intermediate permutation commutes with $S_i^3$. By the triangle inequality the change through the full circuit is bounded by twice the square root of the last upper bound. This is deterministic for any final order, so there is no conditioning on a velocity-dependent crossing event. Conditional on $u_i=u$, the mean squared change is bounded by $C m/(1+u^2)$. Indeed the convolution of the two inverse-quadratic bounds is at most $C/(1+u^2)$ by splitting according to $|u_j|\ge |u|/2$ or $|u-u_j|\ge |u|/2$.

For $|u_i|>\Lambda$ use this estimate and Cauchy-Schwarz at fixed $u_i$, followed by the triangle inequality and the rapidity density. This gives $C m^{3/2}/\Lambda$. For $|u_i|\le\Lambda$, use orthogonality of the initial spins and, separately, of all the final spins, since the entire circuit is unitary. The two resulting norms have expectation at most $C\sqrt{m\Lambda}$. This proves (G5).

## 3. A unitary propagation lemma for the gas

Use spatial cells $[j,j+1)$ for $j\in\mathbb Z$. The one-cell Hilbert space consists of square integrable matrix-valued functions of the marked cell configuration with the conditional trace inner product integrated over the configuration law. Order the lines by position within a cell to identify the matrix factors. This is a separable space with distinguished vector the identity. The full Hilbert space is the product over cells with this reference vector, equivalently the completion of finite-cell observables in $\omega(X^\dagger X)$. Local bounded functions of the configuration with matrix values are dense, by cutting off counts and norms. Disjoint cells are independent with product trace.

Write $U_t$ for the Heisenberg map, evaluating an observable on the time-$t$ configuration and conjugating its spin matrices back to the initial frame. The product trace and Poisson law are preserved, the latter because the marked displacement $x\mapsto x+t v(k)$ preserves $dx\,dk/(2\pi)$. Reversal uses the inverse gates, hence $U_t$ is a unitary group commuting with spatial translations. It preserves products and all finite trace moments. It has exact propagation radius $2|t|$ in space. Strong continuity on the Hilbert space follows first on bounded finite-cell functions continuous on each fixed count sector in the interior away from collisions and cell boundaries. In a bounded neighborhood there are almost surely no crossings or changes of cell for all sufficiently small times, so dominated convergence applies. Such functions are dense.

In the complement of constants, choose an orthonormal one-cell basis with the identity first and use ordered finite words. As in a discrete product state, collect coefficients by their first nonconstant cell $j$ and recenter each word there, giving a sequence $X_j$ in a shape Hilbert space $\mathcal K$. Put
$$
   \widehat X(q)=\sum_j e^{-iqj}X_j,\qquad
   \langle\widehat X(q),\widehat Y(q)\rangle
      =\sum_j e^{iqj}\omega(X^\dagger\theta_jY).                    \tag{G6}
$$
Here $\theta_j$ translates cells to the right. The identity holds on centered finite-cell observables by matching words. For bounded $t$ the fiber $U_t(q)$ is a finite Laurent polynomial in $e^{iq}$ with bounded operator coefficients. Indeed the first nonconstant cell can shift to the left by at most $\lceil 2|t|\rceil$, by forward locality, and to the right by at most the same amount by adjoint locality. Translation covariance gives constant blocks for each shift, of norm at most one. Thus the fibers are unitary and satisfy the group law for every $q$, since the direct integral identities extend by continuity. They are strongly continuous in $t$ for fixed $q$ by strong continuity of the finitely many blocks on compact time intervals.

Let $s^a$ denote the total component $a$ of spin in cell zero, identified with its shape vector. It has norm $\sqrt\chi$. For real $q$ let
$$
        s_q^a=\sum_{x_i\in[0,1)} e^{iqx_i} S_i^a,\qquad
        J_q^a=\sum_{x_i\in[0,1)} v(k_i)e^{iqx_i}S_i^a.
$$
These are also one-cell shape vectors, with $s_0^a=s^a$. In fiber $q$ one has
$$
     U_t(q)s_q^a-s_q^a=iq\int_0^t U_y(q)J_q^a\,dy .                \tag{G7}
$$
To check this, the formal translation sum of $s_q^a$ with coefficients $e^{iqj}$ weights each spin at physical position $x$ by $e^{iqx}$. Between crossings its time derivative is $iq$ times the corresponding velocity sum. At a crossing the weights agree and the spin sum of the two lines is preserved. Cell crossings do not change the physical weight. To make the calculation finite one can pair against any centered finite-cell observable. For times in a fixed compact interval only a finite neighborhood contributes, by finite speed and independence. Truncate the set of initial lines beyond a larger neighborhood. Lines outside the causal range have zero pairing by centering of the spin trace there, and all required Poisson count moments are finite. Differentiate the resulting finite sum on its free segments and integrate. This gives the identity against a dense set of anchored shape vectors by (G6).

Take $U(q)=U_1(q)$, let $\mathcal P$ be the orthogonal projection onto $\mathcal C=\ker(U(0)-1)$, and set
$$
          V=\frac1i\mathcal P U'(0)\mathcal P\big|_{\mathcal C}.
$$
It is bounded self-adjoint by differentiation of unitarity. By (G7), $s^a\in\mathcal C$ and
$$
         V s^a=\mathcal P\int_0^1 U_y(0)J_0^a\,dy.                 \tag{G8}
$$
Indeed the $q$ derivative of the initial shape vector contributes $(U(0)-1)(s_q^a)'|_{q=0}$ which is killed by the projection. The mean $\langle s^a,V s^a\rangle$ vanishes, by conservation of $s^a$ in the zero fiber and $\int v(k)\,dk/(2\pi)=0$.

For $b\in\mathcal C$ and every real $p$,
$$
                  U(p/N)^N b\longrightarrow e^{ipV} b .           \tag{G9}
$$
Indeed insert the intermediate vectors $b_j=e^{ipjV/N}b$ and telescope. The difference at step $j$ is
$$
  U(p/N)b_j-b_{j+1}
       = N^{-1}p\, (U'(0)-iV)b_j+O_{p,b}(N^{-2}).
$$
In the telescoping sum the remainders vanish by unitarity. The continuous path $(U'(0)-iV)e^{ipyV}b$, $0\le y\le1$, takes values in $\mathcal C^\perp=\overline{\operatorname{Ran}(1-U(0))}$. Approximate it uniformly by a finite step function with values $(1-U(0))h$. For each such interval replace $1-U(0)$ by $1-U(p/N)$ at cost $O(1/N)$ in the normalized sum, then the geometric sum telescopes to two endpoints divided by $N$. This proves (G9).

Spin rotations commute with all the fiber operators. Thus for a single probability measure $\mu$ supported on $[-\|V\|,\|V\|]$,
$$
     \langle s^a,dE_V(w)s^b\rangle
          =\chi\,\delta_{ab}\,d\mu(w),\qquad \int w\,d\mu(w)=0.    \tag{G10}
$$
Here $E_V$ is the spectral resolution of $V$.

## 4. The area on the ballistic scale

For real smooth functions $f,g$ supported in $[-A,A]$, define
$$
 F_N^a(f)=\frac1{\sqrt N}\sum_j f(j/N)\theta_j s^a,\qquad
 B_N=F_N^1(f) F_N^2(g).
$$
Choose an integer $R>A+5+\|V\|$, take the initial interval $[-RN,RN)$, and let $Z_N$ denote the ordered area (G4) of the lines initially in that interval. We claim
$$
               \lim_N\omega\!\left(\frac{Z_N}N
                                      (U_N B_N-B_N)\right)=0.      \tag{G11}
$$
The evolved product is exactly computed in the finite sample of those initial lines. The final cells used by the product and their backward cones lie strictly inside the truncation by the speed bound. Crossings affecting those cones therefore agree with the full dynamics. Inside the conditional spin trace, replace the initial area by the conjugated final area of the **same set of labels**, using (G4). The cost after division by $N$ tends to zero. Indeed conditional on $m$ lines both the initial and evolved products have spin norm at most $C_{f,g}m/N$, since a sum of $m$ one-site spins with bounded coefficients has fourth trace norm $O(\sqrt m)$ by expansion. By (G5) with $\Lambda=N^{2/3}$ the cost is at most
$$
        C_{f,g}\mathbb E\left[\frac{m}{N^2}
              \left(\sqrt{m\Lambda}+m^{3/2}/\Lambda\right)\right]
               =O_{f,g,R}(N^{-1/6}).
$$
Here $m$ is Poisson of mean $2RN$. The remaining trace can be evaluated entirely at the final time, removing conjugations. Any area pair with a line outside the final probe cells gives zero by the spin trace. The law of the marked configuration on those final cells is exactly the stationary law because all their possible initial locations are included. Hence this last expectation equals $\omega(Z_N B_N/N)$, proving (G11).

We explain the passage from (G9) to the limit of the product in (G11). For a smooth compactly supported shape profile $b(x)$ with values in the span of a finite list of centered anchored words, put
$$
        [b]_N=N^{-1/2}\sum_j\theta_j b(j/N).
$$
We can take word factors with finite fourth moments, since bounded centered one-cell functions span a dense subspace. By (G9),
$$
 \begin{aligned}
  B_f^a(x)&=\int f(x+w)\,dE_V(w)s^a,\\
  \lim_N\|U_N F_N^a(f)-[b]_N\|_{2,\omega}
          &=\|B_f^a-b\|_{L^2(\mathbb R,\mathcal K)} .             \tag{G12}
 \end{aligned}
$$
For details, the isometric embedding of an observable into Fourier profiles is $\mathbf 1_{[-\pi N,\pi N)}(p)N^{-1/2}\widehat X(p/N)$, with measure $dp/(2\pi)$. The embedded $[b]_N$ converge to $\int e^{-ipx}b(x)\,dx$ in $L^2$ by Riemann sums on bounded $p$ intervals and convergence of total squared norms by orthogonality of anchors. This applies to the initial spin profiles as well. Multiply the latter by $U(p/N)^N$, using unitarity to discard the initial approximation error and (G9) with dominated convergence on the limiting Fourier profile. This gives (G12).

For two test profiles write $b_a(x)=\langle s^a,b(x)\rangle$, $c_a(y)=\langle s^a,c(y)\rangle$. The area pairing satisfies
$$
 \begin{aligned}
 \lim_N \omega\big((Z_N/N)[b]_N[c]_N\big)
    &=\mathfrak A_R(b,c),\\
 \mathfrak A_R(b,c)
    &=\int_{[-R,R]^2}\operatorname{sgn}(y-x)
             (b_1(x)c_2(y)-b_2(x)c_1(y))\,dx\,dy.                  \tag{G13}
 \end{aligned}
$$
First, pairs in the same cell have total norm $O_R(\sqrt N)$ by independence and centering of the cell areas, each of finite variance. All other pairs in $Z_N$ give precisely the area of the cell sums $s_j$. In the expansion with two test words and two cell spins, a factor isolated from all others by disjoint supports gives zero. Fully connected terms have only $O(N)$ choices of locations for each fixed pair of words, and have prefactor $N^{-2}$. In the two-component case each spin must pair with one word, and this pairing requires a one-cell word at that spin's position by orthogonality. The two possible matchings give (G13) by Riemann sums. Same-cell pairs can be dropped by Cauchy-Schwarz since the fourth norms of the test sums are bounded. Indeed in their fourth moments the same counting gives at most two connected components, and $O(N^2)$ terms before normalization.

Also $\sup_N\|Z_N/N\|_{4,\omega}<\infty$. Conditional on $m$ lines each nonzero term in the fourth moment of the area uses at most four distinct lines since no spin index may occur once. This gives a bound $C(1+m)^4$ before normalization. The initial and evolved $F_N^a(f)$ have bounded fourth norms by the same argument for linear sums and trace preservation. To substitute the evolved fields in (G13), first replace the first field by $[b]_N$. By trace Hölder the error is at most its $L^2$ approximation error times the fourth norms of the area divided by $N$ and of the second field. For this fixed $b$, replace the second field by $[c]_N$, now using the finite bound on $\|[b]_N\|_{4,\omega}$. By (G12) and density, these two errors can be made successively arbitrarily small. The form $\mathfrak A_R$ is continuous in the two $L^2$ norms. This proves that the limit of the evolved area pairing is $\mathfrak A_R(B_f^1,B_g^2)$.

Using (G10) to evaluate the spin components of these profiles, (G11) becomes
$$
 \int f(x)g(y)\operatorname{sgn}(y-x)\,dx\,dy
     =\int f(x)g(y)\iint
          \operatorname{sgn}(y-w-x+v)\,d\mu(v)d\mu(w)\,dx\,dy .     \tag{G14}
$$
The choice of $R$ allows the change of variables over the whole support. Choose nonnegative unit-integral functions supported respectively in $(-\delta,0)$ and $(0,\delta)$. The left side is one and the right side is at most $1-2(\mu\otimes\mu)\{w-v>2\delta\}$. Letting $\delta$ decrease to zero and using symmetry in two independent draws proves that $\mu$ is a point mass. Its mean vanishes, so $\mu=\delta_0$.

## 5. Consequences for the tag and the current

Taking the normalized spin inner product of the fiber evolution gives the exact formula
$$
       \int e^{iqx}\,d\nu_T(x)
          =\chi^{-1}\langle s_q^3,U_T(q)s_q^3\rangle .             \tag{G15}
$$
Indeed (G6) pairs each initial line in cell zero with all final lines, with relative weight $e^{iq(x_i(T)-x_j(0))}$. Integrating over one distinguished initial line gives (G2) by the Poisson insertion identity. In a bounded region this identity follows by expanding the Poisson count probabilities and singling out one of $m$ independent points, using $m/m!=1/(m-1)!$. Translation invariance removes the integral over its position in the unit cell. The finite cone justifies working in a bounded region.

For $q=p/T$ the right side tends to one by (G9)–(G10) and $\mu=\delta_0$. In detail let $N=\lfloor T\rfloor$. One may replace $s_q^3$ by $s^3$ at cost $O(|q|)$, remove the fractional time step by (G7) at the same cost, and replace $U(p/T)^N$ by $U(p/N)^N$ at cost $O_p(1/T)$ by norm differentiability of $U$. The absolute value of (G15) is at most one by unitarity. Thus Fourier inversion gives the asserted convergence for smooth probes.

Equations (G7) and (G15) and passage to $q=0$ at fixed time give
$$
       \chi\int x^2\,d\nu_T(x)
             =\left\|\int_0^T U_y(0)J_0^3\,dy\right\|^2.           \tag{G16}
$$
Indeed take the squared norm of (G7), divide by $q^2$ and use the compact support of the measure. On the right the passage follows by continuity and boundedness of the fibers on bounded time intervals. The projection of the unit-step integrated current onto $\mathcal C$ is zero by (G8) and $\|V s^3\|^2=\chi\int v^2\,d\mu(v)=0$. The mean ergodic theorem for $U(0)$ now gives $o(T)$ for the norm in (G16), first at integer times by summing the unit steps, then at all times by boundedness of the remainder. This proves (G3). The component of the instantaneous current invariant under the continuous-time group is also zero, since such invariant vectors pair equally with the current and its unit-step average. This is the absence of a spin Drude atom in the stationary gas.
