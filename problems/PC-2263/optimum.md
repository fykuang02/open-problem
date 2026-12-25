# Optimizing the spin times a scalar charge

Here we evaluate an optimal projection in the space of auxiliary-spin charges, then use smooth approximants to get a numerical lower coefficient for the driven problem. At every fixed reset rate in the normalization of (B1)–(B2),
$$
                 \boxed{\displaystyle
          \liminf_{N\to\infty}\frac{D_{\rm eff}}{\log N}
                                \ \ge\ \frac1{9\Gamma}.}        \tag{O1}
$$
There is no assertion that a logarithm captures the true growth. The optimization concerns a specified family in the thermodynamic norm. The uniform bound (Y1) has a shorter, independent proof.

## 1. A Fourier factorization

Use all real parameters $u$ and spins $s=(n-1)/2$, $2\le n\le M$. Set $t_s=s(s+1)$ and write $Q_n(u)=\sqrt{t_s} Z^s(u)$ for the scalar charges of (X1) in the Hilbert space per site with inner product (K1). Start with arbitrary finite real linear combinations $Z$. Let $F$ be the flux functional (Y6) on multiplying by the global spin and restricting as in (Y4). Thus
$$
          F(Q_n(u))=-\frac{(n^2-1)u}{12(u^2+n^2/4)} .
$$
The even part of the scalar charge does not contribute. Simultaneous spin time reversal on physical and auxiliary spins sends $L(u)$ to $-L(-u)$, fixing the dot product. Hence $Q_n(-u)$ is $Q_n(u)$ with odd words negated. Odd projection preserves this family and only decreases its norm. We will show
$$
 \boxed{\displaystyle
    \mathcal P_M=\sup_Z \frac{|F(Z)|^2}{\|Z\|_0^2}
                      \sim\frac{\log M}{18}.}                    \tag{O2}
$$
Zero denominators are excluded.

Represent a combination by coefficient measures $b_n(du)$, with Fourier transforms $\widehat b_n(\xi)=\int e^{iu\xi} b_n(du)$. For $q=e^{-|\xi|/2}$ define matrices on rows $2\le n\le M$ and columns $1\le y<M$ by
$$
          A_{ny}=(n-y)q^{n-y},\qquad
          B_{ny}=\frac{(n-y)^2}{n}q^{n-y}
                 \quad (y<n)
$$
and zero elsewhere. With $g=A^T\widehat b$ and $C=A^{-1}B$ one has
$$
 \begin{aligned}
  \|Z\|_0^2&=\tfrac12\int_{\mathbb R} g^*(1-CC^T)g\,d\xi,\\
  F(Z)&=\frac{i}{24}\int_{\mathbb R}\operatorname{sgn}(\xi)\,
                             h^T g\,d\xi,\qquad
   h_y=(2+\mathbf1_{y=1})q^y .
 \end{aligned}                                                    \tag{O3}
$$
Indeed $x/(x^2+u^2)$ is half the Fourier transform of $e^{-x|\xi|}$. In (K1) write $x=(n+m)/2-y$. The four-factor weight divided by $nm$ becomes
$$
 (n-y)(m-y)\left(1-\frac{(n-y)(m-y)}{nm}\right)
$$
for $1\le y<\min(n,m)$. This gives $AA^T-BB^T$. The flux formula follows by integrating the signed exponential and using $(Ah)_n=(n^2-1)q^n$.

The inverse difference formula is
$$
 (A^{-1}f)_r=q^{-1} f_{r+1}-2f_r+q f_{r-1},\qquad f_0=f_1=0 .
$$
Hence $C_{rr}=1/(r+1)$ and, for $y<r$,
$$
       C_{ry}=\frac{2 y^2 q^{r-y}}{(r+1)r(r-1)} .
$$
The nonnegative matrix has row sums at most $2/3$ and column sums at most one. Indeed set $q=1$ and use the sum of squares for a row and the telescoping sum of $2/[(r-1)r(r+1)]$ for a column. Thus $\|C\|^2\le2/3$ and
$$
          \tfrac13\le 1-CC^T\le 1
$$
in the sense of forms. In particular $F$ is well-defined on the quotient.

In Fourier space the supremum in (O2) equals
$$
 \mathcal P_M=\frac1{288}\int_{\mathbb R}
                  h^T(1-CC^T)^{-1}h\,d\xi .                      \tag{O4}
$$
Cauchy–Schwarz gives the upper bound. For equality, finite combinations of $A^T e_n e^{iu\xi}$ are dense in complex vector $L^2$. A vector orthogonal to them would give zero Fourier transform of each component after multiplication by $A$, integrable by Cauchy–Schwarz. Invertibility then gives the zero vector. Taking the part symmetric under conjugation and $\xi\mapsto-\xi$ gives density with real coefficients in the required real space. The form is equivalent to the ordinary squared norm and the optimizing vector can be taken imaginary and odd. For example (O4) already lies between $(4H_{M-1}+5)/144$ and three times that value, where $H_k=\sum_{j=1}^k1/j$.

## 2. The coefficient of the logarithm

For $\tau=|\xi|\downarrow0$ with $M\tau\to\infty$ identify vector entries with step functions on $((r-1)\tau,r\tau]$ and extend by zero. The squared norm acquires a factor $\tau$. On $L^2(0,\infty)$ the limits are
$$
    h_0(x)=2e^{-x/2},\qquad
    (C_0 f)(x)=2x^{-3}\int_0^x y^2 e^{-(x-y)/2} f(y)\,dy .
$$
Here $h$ converges in norm and both $C$ and its adjoint converge strongly after averaging the input on each cell. For continuous inputs supported on $[a,b]\subset(0,\infty)$ these are Riemann sums uniformly on compact sets away from zero. The forward operator is zero below $a/2$ and bounded by $C_{a,b,f} e^{-x/2}x^{-3}$ above $2b$. The adjoint is zero above $2b$ and bounded by $C_{a,b,f}(x+\tau)^2$ below $a/2$, for sufficiently small mesh. Density and the uniform norm bound give the stated convergences. The geometric series for the inverse now gives
$$
 \lim \tau h^T(1-CC^T)^{-1}h
              =\langle h_0,(1-C_0 C_0^*)^{-1}h_0\rangle=8 .       \tag{O5}
$$
For the evaluation let $E_1(x)=\int_x^\infty e^{-t}dt/t$ and
$$
  f(x)=e^{-x/2}P(x),\qquad P(x)=6-4x e^x E_1(x),\qquad
  Q(x)=\tfrac12(xP'(x)+3P(x)-6).
$$
Then $f=(1-C_0 C_0^*)^{-1}h_0$. Indeed differentiating gives
$$
 xP'=-3(P-2)+2Q,\qquad xQ'=(2+x)Q-2P .
$$
Integration of the first from zero gives $f-h_0=C_0(e^{-x/2}Q)$, and integration of the second from infinity gives $e^{-x/2}Q=C_0^* f$. The endpoint terms vanish by boundedness at zero and polynomial growth at infinity, using $0<x e^x E_1(x)\le1$. Finally $\int_0^\infty x E_1(x)dx=1/2$ by changing integration order, giving (O5).

The contribution to (O4) from $\tau<1/M$ or $\tau>1$ is bounded independently of $M$, using $\|h\|^2\le C\min(M,1/(e^\tau-1))$. On the intervening interval set $\tau=M^{-v}$ for $0<v<1$. The scaled integrand of (O5) is uniformly bounded, so dominated convergence gives $2\cdot8/288=1/18$ in (O2).

## 3. Smooth near-optimizers

For the driven lower coefficient we need control of the actual combinations, beyond density at fixed $M$. Choose a real smooth compactly supported function $p$ on $(0,\infty)$ approximating the solution $f$ in $L^2$. Take $0<\epsilon<1/2$, and use
$$
         g_r(\xi)=-i\operatorname{sgn}(\xi)
                       p(r\tau)\,\phi_M(\tau),                    \tag{O6}
$$
where $0\le\phi_M\le1$ is a smooth cutoff to $[M^{-1+\epsilon},M^{-\epsilon}]$, equal to one except within factors of two of its endpoints. Use fixed rescaled smooth cutoff profiles. Define $\widehat b=A^{-T}g$. These are imaginary odd transforms of real odd integrable densities. Formula (O3) applies to the integrals by continuity or direct integration.

Write $H=\langle h_0,p\rangle$ and $J=\langle p,(1-C_0 C_0^*)p\rangle$. The same strong limits and change of variables as in Section 2 give
$$
 F(Z)=\big((1-2\epsilon)H/12+o(1)\big)\log M,\qquad
 \|Z\|_0^2=\big((1-2\epsilon)J+o(1)\big)\log M .                  \tag{O7}
$$
The two transitions contribute only $O(1)$. In addition, for each fixed nonnegative integer $k$,
$$
            \int_{\mathbb R}(1+|u|/n)^k |b_n(u)|du\le C_{p,k}n^{-2}.
                                                                    \tag{O8}
$$
Indeed $\widehat b_n=q^{-1}g_{n-1}-2g_n+qg_{n+1}$ with entries past the cutoff set to zero. For all sufficiently large $M$ the support of (O6) stays away from the last two rows, and nonzero terms have $n\tau$ in a fixed compact subinterval of $(0,\infty)$. In the variable $z=n\tau$ the three-term expression and all fixed derivatives are $O(n^{-2})$ by the centered difference at step $z/n$, including the factors $e^{\pm z/(2n)}$. The common cutoff has uniformly bounded derivatives in $z$ on the support since each transition occurs at comparable $z$. Fourier inversion and repeated integration by parts prove (O8). Consequently the total absolute coefficient for the normalized charges $Z^s(u)$ is $O(\log M)$, and after multiplying each by $|u|/d\le1/n$ it is $O(1)$.

## 4. Passage to an end-driven trial

Fix $0<\nu<1/2$, set $M=\lfloor N^\nu\rfloor$, and choose $\delta>0$ and $\alpha$ with $2\nu+4\delta<\alpha<1$. Discard the parameters $|u|>nN^\delta$ from each combination in (O6). By (O8) the change to flux and per-site norm is smaller than any inverse power of $N$, since each normalized anchor has norm at most one and bounded flux. The retained combinations are still odd. Construct $Y_I$ by (Y4), summing or integrating with these coefficients on the interval of length $N$. It is exactly feasible before flux normalization by (Y5). All integrations on the truncated sets are finite-dimensional and the formula after (Y4) is finite.

Let $m=\lfloor N^\alpha\rfloor$. The rank-chain calculation of (Y2) gives a uniform tail smaller than any inverse power for spans above $m$, since the maximal mean at general $u$ is $4d^2H_{2s}/n^2\le C M^2 N^{4\delta}\log(2M)$. By the finite formula after (Y4) write
$$
       Y_I=S_I^a Z_I+R_I.
$$
The full correction need not be small. We claim only
$$
  \sum_{e\text{ end}}\|B_e R_I\|_2+\|D_I R_I\|_2
                   \le C M N^\delta\log M .                      \tag{O8a}
$$

First consider a single normalized charge on the extension $[0,N]$. Fix the first occupied site of its words to be 0. Among these words the squared norm with next occupied site at 1 is at most $1-(1-1/d)^2\le 2/d$. Indeed inserting an initial gap of $k$ identities multiplies each coefficient by $(1-1/d)^k$ by (X3). Sum the geometric series of squares over arbitrary gaps and use the infinite single-anchor norm of one. The same result holds fixing the last occupied site and asking for the preceding letter to be adjacent. Inserting a gap before the final letter gives precisely the same factor, since the last transition to rank zero is from rank one. This proof works with any finite interval by restriction.

It follows that $B_1 E_I(S_0^a Z_{[0,N]}^s)$ costs $O(1/\sqrt d)$ in norm. The other endpoint projection $B_N$ requires span $N$ and is negligible by the range bound. For its derivative,
$$
 D_I E_I(S_0^a Z_{[0,N]}^s)
     = E_I(S_0^a D_{[0,N]} Z_{[0,N]}^s)
        - E_I(S_0^a D_{0,1} Z_{[0,N]}^s).
$$
The first term costs $O(1/\sqrt d)$ by (X2) and $|u|/d\le1/\sqrt d$. The second has the same bound. In fact $D_{0,1}$ is proportional to commutation with the swap. Words meeting neither site commute with it. Those meeting both have norm $O(1/\sqrt d)$ by the gap calculation. The two groups meeting just one site match after swapping, with the coefficients in the group meeting 0 equal to those meeting 1 times $1-1/d$, by the same insertion rule. The swap-antisymmetric residue therefore costs only $O(1/d)$. At the right end use the last-anchor argument. Multiply by $d$ as in (Y4) and sum using $\sqrt d\le C M N^\delta$ and the absolute coefficient bound. This proves (O8a).

We record the two endpoint prices, with $\chi=1/4$:
$$
      A(Y_I)=4\chi N\|Z\|_0^2+o(N),\qquad
      \|D_IY_I\|_2^2=O(N).                                      \tag{O9}
$$
For the first, fix an end $e$. Up to an error $O(M N^\delta\log M+\log M)$ in norm, the projection to words touching it is
$$
         S_e^a Z_{I\setminus e}+ S_{I\setminus e}^a B_e Z_I .
$$
Here $B_e Z_I$ costs $O(\log M)$ by summing absolute coefficients. Drop words of span above $m$ throughout, at negligible error even after polynomial factors. The first displayed term has squared norm $\chi N\|Z\|_0^2+O(m\log^2 M)+o(1)$ by counting translates. In the second term remove the spins within $2m+2$ of the end, an error of norm $O(\sqrt{m\log N}\log M)$. Indeed take Hölder exponents $r=\log N$ on the nearby spin sum and $2r/(r-2)$ on the endpoint charge. The spin sum costs $O(\sqrt{mr})$ by independence. Interpolating the endpoint charge's norm two with its operator norm $O(N\log M)$ costs only $O(\log M)$. The latter operator norm bound follows by summing the bounded initial letters under unitary conjugation and normalized partial trace, before any span truncation. Apply this estimate to the full charge, since all errors from removing long spans after multiplication are negligible even using the operator norm of the spin. The remaining squared norm is likewise $\chi N\|Z\|_0^2+O(m\log^2 M)+o(1)$ by factorization and the anchored definition of the per-site norm. The two retained terms are orthogonal. Indeed every word of $Z_I$ has at least two letters and the second term has a single distant spin separated by more than $m$ from the other sites, after removing the end letter. The errors are bounded by a strictly smaller power than $\sqrt N$ times logarithms, proving the first formula for both ends together.

For the second formula $D_I(S_I^a Z_I)=S_I^a D_I Z_I$. By (X2) the derivative of $Z_I$ is a difference of two endpoint anchors with an additional multiplier $u/d$. Their norms are $O(1)$ by (O8), and the same span truncation applies. By the same Hölder estimate multiplication by the local part of the spin costs $O(\sqrt{m\log N})$, and by the remaining spin $O(\sqrt N)$ by independence. This proves (O9) including the correction.

Finally use $g^+\le1$ and the unsplit minimum for $2/j$ in (B4). With (O7)–(O9) we obtain
$$
  \liminf_N\frac{D_{\rm eff}}{\log N}
       \ge \frac{4\nu}{\Gamma}\,(1-2\epsilon)\frac{H^2}{144J}.
$$
Take $p\to f$ in norm, so $H,J\to8$, then $\epsilon\downarrow0$ and $\nu\uparrow1/2$. This proves (O1). The per-site optimization (O2) does not bound all size-dependent steady trials from above. In particular it gives no obstruction to a power-law growth of the full diffusivity.

## 5. A second trial that transfers the cost to the other quadratic form

At fixed $\Gamma$ the bound (O1) can be strengthened to
$$
              \boxed{\displaystyle
 \liminf_{N\to\infty}\frac{D_{\rm eff}}{\log N}
             \ge\frac{\Gamma^{-1}+2\Gamma}{9}.}                  \tag{O10}
$$
Use the construction of Section 4 both on the full chain and on its interior $I=[2,N-1]$ with the **same** parameters and coefficients based on $N$. All estimates there hold unchanged at length $N-2$, with $o(N)$ absorbing the difference in length.

We first record
$$
                     \|D_I^2Y_I\|_2=O(\sqrt N).                  \tag{O11}
$$
Here are details to control this extra derivative. For one normalized scalar charge, $\|D_I^2 Z_I^s\|_2\le C|u|/d$. Use (X2) and differentiate each shorter interval in it by its own Hamiltonian plus the one added bond. Its own derivative is bounded in norm by (X2). The added bond only sees the corresponding first or last anchor, also bounded in norm. The outputs are localized by the same span estimate as in Section 4 to the union of the two end intervals of length $m+2$, up to negligible errors. Their operator norms are at most polynomial by boundedness of the initial letter and summation. Thus multiplication by $S_I^a$ after summing over parameters costs $O(\sqrt N)$ by the Hölder and independence argument for (O9), now using neighborhoods of both ends.

For one outside insertion in $R_I$ use again the interval $J$ enlarged by one site, say at the left with added bond $b$. The second derivative inside the partial trace involves
$$
 (D_J-D_b)^2 Z_J^s
    = (D_J^2-2D_bD_J+D_b^2-[D_J,D_b]) Z_J^s .
$$
All terms cost $O(1/\sqrt d)$. For the first three this follows from the preceding paragraph and (O8a)'s swap estimate. In the commutator the only remaining bond is the one adjacent to $b$. Its action on $Z_J^s$ also costs $O(1/\sqrt d)$. On words omitting the outermost site this is the first bond of the shorter chain. Among words anchored at the outermost site, the squared weight with either of the next two sites occupied is at most $1-(1-1/d)^4\le4/d$ by inserting two identities. The same proof applies on the right. Multiplying by $d$ and summing gives the bound of (O8a) also for $D_I^2 R_I$, proving (O11).

Put $H=D_{1,2}+D_{N-1,N}$, $D=D_I+H$ and embed interior observables by tensoring with identities. Use the trial
$$
                   \widetilde Y=Y_I+2H g_I^+D_IY_I .             \tag{O12}
$$
For the normalized partial trace $E_I$ over the two outermost spins,
$$
       E_I H=0\ \text{on interior inputs},\qquad
       E_I H^2 X=-\tfrac12 g_I X \quad(X\text{ interior}).
$$
The second identity follows from contracting the two crossing bonds as in Section 2 of [the moment calculation](moments.md). Hence $E_I D\widetilde Y=0$ by (Y5). Even parity and tracelessness hold. The flux on any interior bond equals the original $F(Z)$ since the added term vanishes under $E_I$. By continuity the same holds on the two outer bonds.

The correction in (O12) and its derivative have norm $O(\sqrt N)$ by (O9)–(O11). Indeed $[D_I,H]$ involves only the two neighboring bonds, and $[D_I,g_I^+]$ is bounded independently of length since only the first and last interior bonds can change the two projections defining $g_I^+$. The first term in (O12) costs zero under the full $g$. Its derivative is $H Y_I$ up to $O(\sqrt N)$ in norm. Each term of $H Y_I$ touches exactly one outer site, and
$$
                  \|H Y_I\|_2^2=\tfrac12 A_I(Y_I).
$$
Thus the new trial has $A(\widetilde Y)=O(N)$ and derivative cost $\langle D\widetilde Y,g^+ D\widetilde Y\rangle=\tfrac12 N\|Z\|_0^2+o(N\log M)$.

Finally, in the unsplit minimum combine the full-chain trial of Section 4 with weight $w$ and (O12) with weight $1-w$. The flux is unchanged. The cross terms are $O(N\sqrt{\log M})$ by Cauchy–Schwarz. The leading cost divided by $N\|Z\|_0^2$ is
$$
        \Gamma w^2+\frac{(1-w)^2}{2\Gamma}.
$$
Its minimum at $w=1/(1+2\Gamma^2)$ is $(\Gamma^{-1}+2\Gamma)^{-1}$. The same limits as in Section 4 give (O10). This statement fixes the rate before taking the long-chain limit.
