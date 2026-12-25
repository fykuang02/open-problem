# Abel-averaged transfer and a translated absolute-value test

Use the conventions of (V1)–(V7), (P1) and the [smooth-test estimates](smooth.md). For $t\to\infty$ and $0<|\lambda|=|U|\sqrt t\to0$,
$$
 \begin{aligned}
  &\int_0^\infty e^{-a}
    \sum_{x\in\mathbb Z}|x/t-y|\,
            \frac{C_U(x,at)-C_0(x,at)}{\chi\lambda^2}\,da\\
  &\hspace{30mm}\longrightarrow
        -\frac{1+|y|/2}{\pi^2} e^{-|y|/2},
              \qquad\text{uniformly in }y\in\mathbb R.             \tag{E1}
 \end{aligned}
$$
The time average here matters. The argument gives a correction to a nonsmooth spatial test after Abel averaging, with the exact finite-time free comparison. It also gives the corresponding result for every continuous $\varphi$ whose distributional second derivative is a finite signed measure, including convex Lipschitz tests. Indeed, modulo an affine function, $\varphi(x)$ is the integral of $(|x-y|-|y|)/2$ against $\varphi''(dy)$. The affine terms have zero response difference by conservation and reflection. The formula follows by integrating the right side of (E1) against $\varphi''/2$.

In particular for the integrated current across a single bond in the spin channel put
$$
    \mathcal V_U(u)=\frac1\chi\omega\!\left[
                   \left(\int_0^u\alpha_v j_0^3\,dv\right)^2\right].
$$
Then
$$
 \int_0^\infty e^{-a}[\mathcal V_U(at)-\mathcal V_0(at)]\,da
                    =-\frac{U^2t^2}{\pi^2}+o(U^2t^2).              \tag{E2}
$$
Indeed $\mathcal V_U(u)=\chi^{-1}\sum_x |x| C_U(x,u)$ by the proof of (U3) with the discrete second difference of $|x|$ equal to $2{\bf1}_{x=0}$. Apply (E1) at $y=0$. The charge version follows by the same particle-hole transformation.

## 1. Resolvent and the Fourier range

For $|p|\le\pi t$ set $q=p/t$, $G=tD_U(q)$, $G^0=tD_0(q)$ and
$$
  R_\sigma=(1-\sigma G)^{-1},\qquad
  R_\sigma^0=(1-\sigma G^0)^{-1},\quad \sigma=\pm1,\qquad
  \Delta(p)=(s,(R_+-R_+^0)s).
$$
Here $D_0$ means the kinetic evolution without interaction and $s=2S_0^+$. The resolvents are contractions. The scalar $\Delta$ is real by reflection and is the time integral with weight $e^{-a}$ of the difference of the two Fourier profiles. We prove the following three bounds, with absolute constants and
$$
                Z=|\lambda|^{-27/25},\qquad P=1+|p|.
$$
For large $t$ and sufficiently small $|\lambda|$,
$$
 \begin{aligned}
 |\Delta(p)|&\le C \lambda^2 p^2 && (|p|\le1),\\
 |\Delta(p)|&\le C \lambda^2 P^{5/6} &&(1\le |p|,\ P\le Z),\\
 |\Delta(p)|&\le C Z^{-1} &&(P>Z).
 \end{aligned}                                                     \tag{E3}
$$
The specific exponents are used only to make the integral uniform.

At each fixed real $p$, (P1) implies
$$
        \lambda^{-2}\Delta(p)\longrightarrow
                 \int_0^\infty e^{-a}\mathcal C(a,p)\,da .          \tag{E4}
$$
For justification, apply (S1) at scaled time $t'=at$, Fourier variable $ap$, coupling $\lambda'=\sqrt a\,\lambda$, and test time one. This dominates the absolute difference divided by $\lambda^2$ by $Ca(1+a|p|)^2$ when $t'$ is large enough and $|\lambda'|$ small enough. For $|\lambda'|$ bounded below the same bound follows by unitarity and $\lambda^{-2}=a/(\lambda')^2$. At bounded $t'$ use ordinary second-order Duhamel, as at the end of the smooth-test proof, to get $C U^2(t')^2/\lambda^2=Ca t'$. Thus the Laplace integral admits dominated convergence.

For $|p|\le1$ these arguments give an additional factor $p^2$ with at most polynomial losses in $a$. Indeed when $|ap|\le1$ and $t'$ is large, use (P1) at time one on the complex disk $|p'|\le2$. The bounded normalized difference is even and zero at zero, giving the factor $(ap)^2$ by Cauchy's formula. When $|\lambda'|$ is bounded below use instead the uniform complex-momentum bound in (V2), with the same evenness and zero. At bounded $t'$ use the second-order Duhamel formula on $|p|\le2$ directly at momentum $p/t$. The free factors and the final interacting evolution are uniformly bounded by (V2), and the interaction commutator is bounded on the needed degrees. This gives $Ca t' p^2$ after the same Cauchy estimate. For $|ap|\ge1$ the desired extra polynomial loss follows from $1\le a^2p^2$. Integrating gives the first line of (E3).

## 2. Trial vectors and the ordinary perturbative region

Given trial vectors $X_\sigma$ and $h_\sigma=(1-\sigma G)X_\sigma-s$, we use
$$
 \begin{aligned}
  (s,R_+s)&=(s,X_+)-(X_-,h_+)+(h_-,R_+ h_+),\\
  \Re(s,R_+s)&=\|R_+s\|^2,\qquad
   \|R_+ s\|\le\|X_+\|+\|h_+\|.
 \end{aligned}                                                     \tag{E5}
$$
The first identity uses $R_+^\dagger=R_-$, and the second uses skew-adjointness. For the free trials $X_\sigma=R_\sigma^0s$,
$$
   \|X_\sigma\|\le C P^{-1/2},\qquad
   \|h_\sigma\|\le C |\lambda|\sqrt{t/P},\qquad
   |\Delta|\le C\lambda^2 t/P .                                    \tag{E6}
$$
In fact the squared free norm is $(1+16t^2\sin^2(q/2))^{-1/2}$ by the free symbol (V3), and $|\sin(q/2)|\ge |q|/\pi$. The interaction acts by a bounded degree-changing commutator on this free degree-two state, so $h_\sigma$ has degree four. It is orthogonal to $X_{-\sigma}$, giving the last bound by (E5).

For $1\le|p|$ put $Q=\min(P,Z)$ and $L=Q^{-4/3}$. When $|p|>t/10$ or $t L<4$ the estimate (E6) gives $|\Delta|\le C\lambda^2 Q^{1/3}$ since $t/P\le C Q^{1/3}$. This suffices in either range of (E3), using $\lambda^2 Z^{4/3}\le1$. Below assume $|p|\le t/10$ and $tL\ge4$. Write
$$
             \theta=Q/P,\qquad r=\theta p_t,\qquad
             p_t=2t\tan(p/(2t)),\qquad |r|\asymp Q .
$$
In particular $p_t$ occurs only well away from its pole. Use the main cutoff $L$ and the commutators $K,C_L,B_L,T_L$ of (S3)–(S4), and let $g_\sigma(v)=(1-\sigma i r v)^{-1}$.

## 3. A velocity bound before taking the limit

For the microscopic operators at this same $q$ we have
$$
    \|g_\sigma(K) C_L s\|\le C Q^{-1/4}\sqrt L,\qquad
    \|g_\sigma(K) T_L s\|\le C Q^{-1/4}/\sqrt L.                   \tag{E7}
$$
We give details because replacing a microscopic symbol by its limiting velocity without uniform control here could lose the large frequencies. Both inputs before the resolvent are sums of products of a positive spin and a neutral spin at distinct sites. This follows by applying the spin commutator at the one site that meets $s$. Up to fixed coefficients, the relative-position weights have squared sums at most $C L$ and $C/L$, respectively, by construction. 

One can compute in the fourth exterior power of the Majorana one-particle space. The map from wedges of orthonormal Majoranas to their ordered products is isometric by the trace word basis. Extend it linearly, so a wedge in another basis maps to the antisymmetrized product. The vectors $\sqrt2\,c^\dagger_{x\sigma},\sqrt2\,c_{x\sigma}$ give an orthonormal basis after complexification. A same-species local creation-annihilation wedge maps to the centered occupation up to the fixed normalization. Thus the separated products above are sums of wedges of a positive bilinear and a neutral bilinear. A quadratic commutator acts on each wedge by the sum of its actions on the four letters, by the derivation rule. In a norm upper bound we may therefore use unsymmetrized four-letter tensors before antisymmetrization at cost at most $\sqrt{4!}$. The projection and the subsequent multiplier commute with translations. Equivalently all these operations can first be done at fixed total momentum by Fourier transforming the common position.

In momentum variables let $\beta$ be the total momentum of the positive bilinear and $q-\beta$ that of the neutral one. Let $k,k'$ be the corresponding two mean momenta, taking a fixed representative of each momentum difference on a period and the mean modulo $2\pi$. These coordinates have product Haar measure by translation of each free momentum. The relative-position weight becomes a function of $\beta$ alone (at fixed $q$), with squared integral its squared lattice norm. On each unsymmetrized tensor, the multiplier of $K$ is
$$
          2\cos(\beta/2)\sin k
                      \ \pm\ 2\sin((q-\beta)/2)\cos k' ,
$$
by the one-particle current symbol, with the sign depending on the neutral species. At least one of the two coefficients has magnitude at least one when $|q|\le1/10$. Conditional on the other angle, this larger term has probability at most $C\sqrt\delta$ in an arbitrary interval of length $0<\delta\le1$ by the arcsine density, including intervals at its edges. Splitting at $1/Q$ and dyadic multiples, the mean square of $g_\sigma$ of the multiplier is at most $C Q^{-1/2}$. This proves (E7) by Parseval and the finite spin-label expansion. The same Fourier argument can be justified on finite rings with discrete momenta tending to $q$, taking the ring length to infinity for each fixed $t$ first. Only fixed degree and a continuous bounded multiplier occur in this step.

## 4. Closing the intermediate and high frequency estimates

Use trial vectors obtained from the finite polynomial implementation of the smooth-test proof, for the formal lifts
$$
                  X_\sigma=\theta g_\sigma(A_L)s,\qquad
                         A_L=K+\lambda C_L .
$$
The formal recursion with $G s=i p_t K s$ gives
$$
 \begin{aligned}
   h_\sigma={}&(\theta-1)g_\sigma(A_L)s
      +\sigma i r\lambda g_\sigma(A_L) C_Ls
      -\sigma\theta\lambda[g_\sigma(A_L),T_L]s\\
      &\qquad+\sigma\theta\lambda^2
                     dg_\sigma(A_L;[C_L,T_L])s .                  \tag{E8}
 \end{aligned}
$$
Indeed use $[G,A_L]=\lambda [K,T_L]$ and replace $K$ by $A_L-\lambda C_L$ in both the source and commutator. As before, (E8) denotes fixed-order coefficients. The approximants are genuine graph pairs, not an infinite expansion applied at positive coupling.

We detail the needed uniform estimates. Suppress the sign on coefficients and put $X_0=\theta g_\sigma(K)s$, $h_0=(\theta-1)g_\sigma(K)s$. The finite graphs can be chosen to satisfy
$$
 \begin{aligned}
   X_\sigma&=X_0+\lambda X_1+O(\lambda^2 Q^{2/3}),&
      \|X_1\|&\le C Q^{1/3},\\
   h_\sigma&=h_0+\lambda h_1+O(\lambda^2 Q),&
      \|h_1\|&\le C Q^{5/12},\\
   \|X_0\|+\|h_0\|&\le C Q^{-1/2}.
 \end{aligned}                                                     \tag{E9}
$$
Zeroth-order vectors have degree two and first-order vectors degree four. The last inequality follows by integrating the squared resolvent with symbol $2\cos(q/2)\sin k$ as in (E6). For first order, the cost in $g_\sigma(A_L)$ is at most $C Q\sqrt L=C Q^{1/3}$ by integrating the one-insertion coefficient of $\exp(\sigma i r b A_L)$ against $e^{-b}$ on $b\ge0$. In the term marked $T_L$ of (E8), the bound on $g_\sigma(K)T_Ls$ is $C Q^{-1/4}L^{-1/2}=C Q^{5/12}$ by (E7). For $T_Lg_\sigma(K)s$ use (S4) and the zeroth-order bound. These estimates imply the first-order assertions. The $C_L$ estimate of (E7) may also be used, though the crude $C\sqrt L$ bound suffices in that term.

Here is the polynomial justification of the remainders in (E9). Use the Laplace formula for $g_\sigma$ and truncate its time variable $b$ at $\tau=100(1+\log(1/|\lambda|))$. Use the Taylor and auxiliary cutoff construction in the paragraph following (S6) with
$$
       M=Q\tau,\qquad B=\lceil B_0 M\rceil,\qquad
       l=L e^{-C_0M},\qquad n=\lceil C_1 B M\rceil ,
$$
and integrate these finite polynomials against $e^{-b}$ on $[0,\tau]$. For the source term in the lifted graph the prefactor $\theta$ replaces $p_t$ by $r$, so all explicit frequency factors are bounded by $C Q$ even when $P>Z$. As in (S7), for order $j$ the ordered-integral estimate including $|\lambda|^j$, the possible marked insertion and the absolute auxiliary combinatorial sum is bounded by
$$
     (1+j+M)^C L^{-1}e^{C_0 M}
                    (C|\lambda| M\sqrt L\sqrt{j+1})^j .
$$
For $j\le4B$ the base is at most
$$
      C_{B_0}|\lambda| Q^{5/6}\tau^{3/2}
                     \le C_{B_0}|\lambda|^{1/10}\tau^{3/2}=o(1).
$$
The bound on the Taylor tail has the additional multiplier $\sum_{k> n-j-1}[C M(j+1)]^k/k!\le e^{-C_1BM/2}$ for sufficiently large $C_1$. For $B<j\le4B$ choose $B_0$ large compared with $C_0$, so the small base beats the marked-insertion cost. For $j>4B$ the gain $e^{-C_0M(j-B)/2}$ from the required short insertions dominates the absolute Taylor loss $e^{CM(j+1)}$ as in (S7). In particular all terms and errors so discarded are $O(|\lambda|^{10})$ with fixed choices of $C_0,B_0,C_1$ sufficiently large in that order.

For $j\le B$ the remaining coefficients use only the true main length. Formula (E8) applies to the untruncated time integral coefficient by coefficient. At the time cutoff there is also the integrated derivative endpoint from $(1-\sigma i r A_L)g_\sigma(A_L)$, namely an exponential coefficient times $e^{-\tau}$. The ordered-integral bound above without the short-length or marked factors shows that the sum of these endpoint errors is $O(|\lambda|^{10})$. In the expressions through order one all omissions of the integral tail cost this much as well, since their coefficients are bounded by a fixed polynomial in $Q$ and $1+b$.

For orders $2\le j\le B$ work with the truncated integrals. In $X_\sigma$, the second order costs $C\lambda^2 Q^2 L=C\lambda^2 Q^{2/3}$ by the bounded second moment of $e^{-b}\,db$. In (E8) the three correction terms at order two cost respectively at most $C\lambda^2 Q^2 L$, $C\lambda^2 Q\sqrt L/\sqrt L$ and $C\lambda^2 Q$ by (S3)–(S4) and the first two moments. For higher orders each additional insertion costs at most the factor $C |\lambda| Q\sqrt L\,\tau\sqrt{j+1}$ with an overall fixed polynomial in $j+1$ allowed. To see this use the simplex bound $(C Q b)^j(j+1)^{3j/2}L^{j/2}/j!$ for $j$ insertions, as in (S6), keeping the first two powers of $b$ under the integral. For a marked single commutator or a marked double commutator reserve the indicated order-two factors first, with the choices of marked positions polynomial in $j+1$. The displayed additional factor tends uniformly to zero for $j\le B$, so these higher terms sum within the same bounds as order two. This proves (E9).

When $P\le Z$, $\theta=1$, $X_0=R_\sigma^0s$ and $h_0=0$. In (E5) all terms linear in $\lambda$ vanish by degree. Moreover $\|X_\sigma-X_0\|\le C|\lambda|Q^{1/3}$ and $\|h_\sigma\|\le C|\lambda|Q^{5/12}$, since $|\lambda| Z^{7/12}\to0$. The pairing of $X_0$ with the second-order remainder of $h_\sigma$ costs $C\lambda^2 Q^{1/2}$. Thus (E5) gives
$$
      |\Delta|\le C\lambda^2
           (Q^{2/3}+Q^{1/2}+Q^{3/4}+Q^{5/6}),
$$
as needed. For $P>Z$, one has $Q=Z$ and $|\lambda|Z^{11/12}=|\lambda|^{1/100}\to0$. Hence both $\|X_\sigma\|$ and $\|h_\sigma\|$ are at most $C Z^{-1/2}$ by (E9), including the nonzero $h_0$. The second line of (E5) and the free norm bound in (E6) give $|\Delta|\le C Z^{-1}$. This completes (E3).

## 5. Folding the lattice and evaluating the limit

For every integer $n$,
$$
                 |n|=\int_{-\pi}^{\pi}
                    \frac{1-\cos(nq)}{1-\cos q}\,\frac{dq}{2\pi}.
$$
For $n>0$ integrate the squared modulus of the sum of $n$ consecutive exponentials. For $y=j/t$ with $j$ an integer, use this identity for $n=x-j$ and the equal total masses. The left side of (E1) becomes exactly
$$
         -\int_{-\pi t}^{\pi t}
              \cos(py)\frac{\Delta(p)}
                 {\lambda^2 t^2(1-\cos(p/t))}\,\frac{dp}{2\pi}.     \tag{E10}
$$
Thus no tail from periodic copies of the lattice frequencies is omitted. The changes of order at fixed $t$ are justified by the absolute second spatial moments. These grow at most polynomially in $a$ by splitting into the linearly growing cone from the local propagation bound and its exponential tail.

On this whole period $t^2(1-\cos(p/t))\ge 2p^2/\pi^2$. By (E3), on $P\le Z$ the integrand without the cosine is dominated by a constant near zero and $C|p|^{-7/6}$ at infinity. The integral on $P>Z$ is bounded by $C/(\lambda^2 Z^2)=o(1)$. Therefore (E4) yields $L^1(dp)$ convergence of the Fourier weights in (E10) extended by zero, and the cosine transforms converge uniformly in $y$. The limiting factor replacing $[t^2(1-\cos(p/t))]^{-1}$ is $2/p^2$.

By the explicit [evaluation of (P1)](fronts.md) the limiting signed spatial correction at time parameter $a$ is $a/(2\pi^2)$ times the difference between the uniform law on $[-2a,2a]$ and the equally weighted endpoint law. Its integral against $|x-y|$ gives the same limit as the cosine transform by
$$
              |z|=\int_{\mathbb R}2(1-\cos(pz))\,p^{-2}
                                      \frac{dp}{2\pi}.
$$
For instance the identity follows by Plancherel on an interval. The signed correction has zero mass and only a polynomially growing second absolute moment in $a$, justifying the integrations with $e^{-a}$. At $|y|\le2a$ its absolute-value test is $(y^2/4-a^2)/(2\pi^2)$, and elsewhere zero. Integrating from $a=|y|/2$ to infinity gives (E1) at the lattice points $j/t$, uniformly in $j$. For arbitrary $y$ the microscopic test is **exactly** the linear interpolation of the two neighboring grid tests, and the limiting function is uniformly continuous. This proves (E1) everywhere.

## 6. Arbitrary smooth time windows

Let $\psi$ be smooth and compactly supported on $[0,\infty)$, allowing nonzero values and derivatives at zero. Replace $e^{-a}$ in (E1) by $\psi(a)$. Then the limit, still uniform in $y$, is
$$
       \frac1{2\pi^2}\int_{|y|/2}^\infty
                     \psi(a)(y^2/4-a^2)\,da .                     \tag{E11}
$$
In particular the leading transfer correction in (E2) becomes
$-U^2t^2\int_0^\infty a^2\psi(a)\,da/(2\pi^2)$.

To see this, first take $e^{-a}\cos(\tau a)$ for real $\tau$. The scalar $\Delta$ is replaced by the real part of the analogous difference at $z=1+i\tau$, using $R_+=(z-G)^{-1}$, $R_-=(\overline z+G)^{-1}$ and similarly for the free resolvents. The limits in (E4) and the small-frequency argument use just the absolute bound on the weight. The three estimates in (E3) remain true with the additional common factor $C(1+|\tau|)^2$. Here are the details.

* The adjoint identity and norm-square identity in (E5) hold with these resolvents and the corresponding defects, since $\Re z=1$. For $P>Z$ it is enough to bound each resolvent norm on $s$ by $(1+|\tau|)$ times its bound at $z=1$, by the resolvent identity and contractivity. Indeed at $z=1$ the squared interacting and free norms in this range are $O(Z^{-1})$ by (E3) and (E6).
* For $P\le Z$ the free trials in (E6) likewise acquire at most $1+|\tau|$ in each norm. In the remaining intermediate range $\theta=1$. Use $g_\sigma(v)=(1+\sigma i\tau-\sigma i r v)^{-1}$. The bounds on $g_\sigma(K)$ applied to the constant slot or either input in (E7) acquire at most $1+|\tau|$ by the same resolvent identity. In the proof of (E9) the Laplace integrals now contain the extra unit phase $e^{-\sigma i\tau b}$. The endpoint formula follows by integrating the derivative with that phase, so the scalar term $1+\sigma i\tau$ replaces one in the resolvent equation. The finite polynomial errors for $X$ are unchanged and those for the defect grow by at most $C(1+|\tau|)$ because the scalar multiplies $X$. The marked commutator formula (E8) is unchanged with this new $g_\sigma$ and $\theta=1$. Thus the same proof gives all norm bounds with at most $C(1+|\tau|)$, and (E5) gives the stated quadratic factor.

The proof of (E10) therefore works for this cosine weight, with a uniform bound $C(1+|\tau|)^2$ on the normalized integrated difference, independent of $y,t,\lambda$ in the stated range. For the general window choose $c$ so that $f(a)=e^a\psi(a)-c e^{-a}$ has $f'(0)=0$. Its even extension has Fourier transform bounded by $C_\psi(1+|\tau|)^{-4}$ by four integrations by parts on the half-line, including the finite boundary term involving $f'''(0)$. Cosine inversion and dominated convergence now give (E11) for $e^{-a} f(a)$, uniformly in $y$. At finite $t$ the changes of integration order follow from the polynomial spatial moment bounds used in (E10). The remaining $c e^{-2a}$ follows directly by changing variables $b=2a$ and applying (E1) at scale $t/2$, parameter $\lambda/\sqrt2$ and shift $2y$. This proves (E11).
