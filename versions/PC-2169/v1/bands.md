# Spectral support across the inverse-square transition

This result concerns the full product trace, $J=1$ and fixed $0<\kappa<\infty$. Use the notation of [the probe estimates](profiles.md) for the spin measure $\sigma_q$ and current measure $\mu_\kappa$. Put
$$
       \varepsilon(q)=\sum_{r\ge1}h_r(1-\cos rq),
       \qquad h_r=\sinh^2\kappa/\sinh^2(\kappa r).
$$
The following are **inclusions**, with no claim of absolute continuity:
$$
 \begin{aligned}
  \operatorname{supp}\mu_\kappa
       &\supset [-2\varepsilon(\pi),2\varepsilon(\pi)],\\
  \operatorname{supp}\sigma_q
       &\supset [-(2\varepsilon(\pi)-\varepsilon(q)),
                     2\varepsilon(\pi)-\varepsilon(q)]\quad
                      (q\not\equiv0\bmod 2\pi).
 \end{aligned}                                                    \tag{W1}
$$
In particular, **every** fixed open frequency interval inside the first band and bounded away from zero carries spin mass of order $q^2$ as $q\to0$. Indeed use the weak convergence (F6) on that interval for a lower bound and on the whole line for the second-moment upper bound. The constants can depend on the interval and on $\kappa$. At the inverse-square endpoint the [full spin spectrum](all_q.md) is confined to a band of half-width $q(2\pi-q)/4$, which shrinks to zero with $q$. At every positive $\kappa$ a nonvanishing interval of support persists even when the mass in its outer parts tends to zero. This gives a further distinction between support and transport of most of the spin weight.

## 1. A relative-coordinate problem

We use the [projection to few-spin matrix elements](projection.md). Here are exactly the consequences needed. For bounded even sequences on the integers, restricted to $r\ge1$, set $u_0=0$ and write
$$
 (A u)_r=\sum_{l\ne0} h_{|l|}(u_r-u_{r+l})-h_r u_r .
                                                                    \tag{W2}
$$
The subtraction removes the forbidden hop onto the other spin. The operator is real symmetric on $\ell^2(\mathbb N)$, since the off-diagonal entries are $-h_{|r-s|}-h_{r+s}$. It is bounded both there and on bounded sequences. The same formula acts on the even subspace with the zero site isolated if one keeps both signs of $r$.

For a smooth compactly supported even frequency filter $f$, zero weight on its support in the current measure implies
$$
                   f(A)b=0,\qquad b_r=r^2h_r .
$$
In the spin measure at $q\ne0$ modulo $2\pi$ it implies
$$
             f(A-\varepsilon(q))b=0,\qquad b_r=h_r(1-\cos qr).
$$
The sign of the frequency is harmless for even filters. The two original measures are symmetric by traciality and reflection. The projection argument uses exponential spatial locality. We do not invoke it at $\kappa=0$.

## 2. Bounded scattering solutions

We give a direct check of the zero-total-momentum two-magnon solution. Compare [Inozemtsev, Eqs. (26)–(28)](https://www1.jinr.ru/Pepan/v-34-2/v-34-2-2.pdf#page=12) for the more general two-magnon wave. No completeness of scattering states is needed.

For $0<k<\pi$ define
$$
 \begin{aligned}
 W_r&=\coth(\kappa r)\quad(r\ne0),\qquad W_0=0,\\
 a(k)&=\cot(k/2)+2\sum_{r\ge1}(W_r-1)\sin(kr),\\
 \psi_r(k)&=W_r\sin(kr)+a(k)\cos(kr)\quad (r\ne0).
 \end{aligned}
$$
This is even in $r$ and bounded at each such $k$. It satisfies
$$
                    A\psi(k)=2\varepsilon(k)\psi(k).              \tag{W3}
$$
To check this, first apply (W2) on the punctured line without requiring parity, and take $u_r=W_r e^{ikr}$. For $l\ne0,-r$ use
$$
       h_{|l|}(W_r-W_{r+l})=h_{|r|}(W_l-W_{r+l}).
$$
This follows by subtracting hyperbolic cotangents. The Fourier sum of $W_l$ in the convention $e^{ikl}$ is $\mathrm i a(k)$ in Abel regularization, obtained by summing the two geometric series for the signs and retaining the absolutely summable correction. In particular
$$
    \sum_{l\in\mathbb Z}(W_l-W_{r+l})e^{ikl}
               =(1-e^{-ikr})\mathrm i a(k).
$$
The left side is absolutely convergent. The identity also follows directly by telescoping the sign difference and shifting the absolutely summable remainders. Subtracting the term at $l=0$, restoring the exceptional contribution at $l=-r$ with its original coefficient and including the last term of (W2) gives
$$
       \frac{((A-2\varepsilon(k))u)_r}{h_{|r|}}
           =(e^{ikr}-1)\mathrm i a(k)+2 W_r .
$$
In detail, the sum over $l\ne0,-r$ produces additional terms $e^{ikr}W_r+W_r$ after multiplication by $e^{ikr}$, the actual term at $-r$ gives $W_r$ and the last term subtracts $e^{ikr}W_r$. Taking imaginary parts gives $a(k)(\cos kr-1)$. For the cosine sequence with value reset to zero at the origin the same residual divided by $h_{|r|}$ is $1-\cos kr$. This proves (W3).

## 3. Using these solutions as tests

For either sequence $b$ in Section 1, the function
$$
                  F_b(k)=\sum_{r\ge1} b_r\psi_r(k)
$$
is real analytic for $0<k<\pi$, by exponential decay. Moreover $k F_b(k)\to 2\sum_{r\ge1} b_r>0$ as $k\downarrow0$. Thus the set where it is nonzero is dense. The dispersion $\varepsilon(k)$ increases continuously from zero to $\varepsilon(\pi)$. For example expand
$$
 h_r=4\sinh^2\kappa\sum_{l\ge1} l e^{-2\kappa l r}.
$$
For $0<a<1$, $\sum_{r\ge1}a^r\cos(kr)=(a\cos k-a^2)/(1-2a\cos k+a^2)$ is strictly increasing as a function of $\cos k$. This gives the asserted monotonicity.

For any real $c$ the pairing of $f(A-c)b$ against $\psi(k)$ is well defined and gives
$$
     \sum_{r\ge1} \psi_r(k)(f(A-c)b)_r
                         = f(2\varepsilon(k)-c) F_b(k).           \tag{W4}
$$
Indeed let $R$ be multiplication by $r$ on the half-line. The commutator $[R,A]$ is bounded by the row and column sums using $\sum_l l h_l<\infty$. To apply Duhamel first truncate $R$ to $\min(R,M)$ with the same bound. Thus $\|R e^{isA} b\|_2\le\|Rb\|_2+C|s|\|b\|_2$ after passage to the limit. In particular the $\ell^1$ norm grows at most linearly by Cauchy-Schwarz. Pairing the evolution with the bounded eigenfunction is valid by absolute convergence, or by the exponential series for $A$ on $\ell^1$ at fixed time. Fourier integration with the rapidly decreasing transform of $f$ proves (W4).

If an open subinterval of either claimed band were absent from the respective support, its reflection would also be absent. Choose an even smooth filter supported inside their union, nonzero at a value $2\varepsilon(k)-c$ with $F_b(k)\ne0$. This is possible by the dispersion range and density, using $c=0$ or $c=\varepsilon(q)$ respectively and symmetry. The projection of Section 1 contradicts (W4). This proves (W1), including the endpoints by closedness.

## 4. The full one-to-two-spin-flip interval

In fact for $q\not\equiv0\bmod 2\pi$ one may replace the spin half-width in (W1) by
$$
    B(q)=\max_{p,k}
         \left\{\varepsilon(k+(p+q)/2)
                +\varepsilon(k-(p+q)/2)-\varepsilon(p)\right\}.     \tag{W5}
$$
Take real momenta, with periods $4\pi$ in $p$ and $2\pi$ in $k$. In (G5) keep $p$ arbitrary and put $P=p+q$. The unfiltered spin gives $2\cos((p-q)r/2)$. By (G1), just as at $p=-q$,
$$
 \mathcal F_{q,p}\big((\mathcal L+\varepsilon(q))S_0^+\big)_r
    =2h_r\big(\cos((p-q)r/2)-\cos(Pr/2)\big)
    =4 h_r\sin(pr/2)\sin(qr/2).
$$
Indeed on the full convolution the cosine has eigenvalue $\varepsilon(p)+\varepsilon(q)$. Resetting the sequence at zero and subtracting the diagonal gives exactly this residual. Thus (G4)–(G6) give the spin test of Section 1 with $A_P-\varepsilon(p)$ in place of $A-\varepsilon(q)$ and the displayed sequence in place of $b$.

In the scattering solution replace $a(k)$ by $[a(k+P/2)+a(k-P/2)]/2$. The energy is $\varepsilon(k+P/2)+\varepsilon(k-P/2)$. To check this, write $\cos(Pl/2)e^{ikl}$ as the average of $e^{i(k+P/2)l}$ and $e^{i(k-P/2)l}$ in the calculation of (W3). The term $2W_r$ is real as before. The averaged imaginary residual divided by $h_r$ is the new coefficient times $\cos(kr)-\cos(Pr/2)$. For the cosine the residual is the opposite difference. The test (W4) is unchanged with the new operator and energy, excluding poles of the cotangents.

The pairing with this new test sequence, multiplied by
$$
               \sin((k+P/2)/2)\sin((k-P/2)/2),
$$
is real analytic on the entire $(p,k)$ plane. This follows by exponential convergence on a complex neighborhood of the real plane and removal of the two cotangent poles. The product is nontrivial by Section 3 at $p=-q$, so nonzero pairings away from the poles occur on a dense set. The frequency differences in (W5) form a connected interval since the parameter space is connected. They include zero at $p=-q$ for a suitable $k$. This proves the claimed inclusion by the same gap argument and symmetry. The maximum strictly exceeds $2\varepsilon(\pi)-\varepsilon(q)$. Take $0<q\le\pi$ by reflection, $k=\pi$ and $p=-q+\delta$. For $q<\pi$ the gain has derivative $\varepsilon'(q)>0$ at zero, and at $q=\pi$ it is $-\varepsilon''(\pi)\delta^2/4+O(\delta^4)$ with $\varepsilon''(\pi)<0$. Both derivative signs follow from the geometric expansion in Section 3.
