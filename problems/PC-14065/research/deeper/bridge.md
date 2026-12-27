# From the internal four-point frequencies to the single-bond spectrum

[Filtered two-input theorem](charge/README.md) · [Spectral exponent dictionary](../advance/inverse.md) · [Checks](check.py)

Use the infinite-temperature XXX chain and the definitions in the linked proofs. Write $W(t)$ for the box width, $j=(S_0\times S_1)^z$ for the physical current and $\mu$ for its unnormalized spectral measure in time. We use
$$
 N(y)=\mu([-y,y]),\qquad
 V(t)=\int \frac{2(1-\cos(t\xi))}{\xi^2}\,d\mu(\xi),\qquad
 R_J(1/T)=8\int\frac{T^2}{1+T^2\xi^2}\,d\mu(\xi).
$$
The integrand in $V$ has value $t^2$ at zero. Write $\mathcal M(x)$ for the cumulative Lanczos mass. All logarithms in exponents below are natural.

## 1. Consequence at the threshold

Let $h=0.657113111778886\ldots$ solve $10h^3-29h^2+33h-12=0$. If the **upper growth exponent of the box width equals $h$**, then as $T,x\to\infty$
$$
 \begin{aligned}
 N(1/T)&=T^{h-2+o(1)},&
 V(T)&=T^{h+o(1)},&
 R_J(1/T)&=T^{h+o(1)},\\
 \mathcal M(x)&=x^{2/h-1+o(1)},&
 2/h-1&=2.04361602918\ldots .                                  \tag{1}
 \end{aligned}
$$
In particular the statement for $V$ holds at **every large real time** at the level of powers, including possible times of small transfer. This uses the internal frequency localization. A window estimate on $V$ by itself need not exclude dips. Equation (1) is conditional. We have not shown that the width saturates the current lower bound.

## 2. Quantitative statement near the threshold

Assume $W(s)\le C s^\nu$ at dyadic times, $h\le\nu\le0.6575$. Set
$$
 \lambda_0=6-8\nu,\quad c_0'=5\nu-3,\quad
 \delta=\frac{\lambda_0-\nu}{\nu-1/2},\quad
 b_-=\frac{\delta-c_0'}{2\nu-1},\quad b_+=\frac{c_0'}{1-\nu},\quad
 g_-=\frac{b_--c_0'}{\nu}.
$$
Define two powers
$$
 b_{\rm all}=2-\frac{b_++c_0'}{g_-},\qquad
 b_{\rm av}=\frac{b_--c_0'}{b_+}.
$$
Then uniformly at large real $T$
$$
 \begin{aligned}
 N(1/T)&\ge T^{b_{\rm all}-2-o(1)},&
 V(T)&\ge T^{b_{\rm all}-o(1)},&
 R_J(1/T)&\ge T^{b_{\rm av}-o(1)},\\
 2/\nu-1&\le\liminf_{x\to\infty}\frac{\log\mathcal M(x)}{\log x}
 \le\limsup_{x\to\infty}\frac{\log\mathcal M(x)}{\log x}
 \le 2/b_{\rm av}-1 .                                           \tag{2}
 \end{aligned}
$$
For example, $\nu=0.6572$ gives $b_{\rm all}=0.60608898\ldots$ and $b_{\rm av}=0.63310222\ldots$. The two exponents differ because the return at a prescribed time can have zeros in its spectral multiplier, whereas the resolvent is positive at every finite frequency.

## 3. A lower estimate on one filtered leg

Fix a large dyadic horizon $H$ in the [two-input proof](charge/README.md), which uses $T$ there for this horizon. It gives $L\asymp H^{2-2\nu}$ and dyadic $s,t$ with $L=t^\lambda$, $s=t^\beta$. Let the two input time lengths be $t^{\gamma+o(1)}$. Put $z=\lambda-\lambda_0$ and $a=z/4$. From (2)–(3) there,
$$
 \begin{aligned}
 z&\ge-o(1),\qquad
 b_-+\frac{z}{4(2\nu-1)}-o(1)\le\beta\le b_++o(1),\\
 \gamma&\ge \frac{\beta-c_0'+z/2}{\nu}-o(1).
 \end{aligned}                                                  \tag{3}
$$
The last bound discards only nonpositive terms in the first line of (3) of that note. In particular
$$
 \frac{\gamma}{\lambda}\ge\frac{g_-}{\lambda_0}-o(1),\qquad
 \frac{\beta-c_0'+z/4}{\lambda}\ge\frac{b_--c_0'}{\lambda_0}-o(1). \tag{4}
$$
Indeed the right sides obtained by substituting the lower bound on $\beta$ are quotients of affine functions of $z$ increasing for $z\ge0$. For both comparisons it suffices that $\lambda_0(1/(4(2\nu-1))+1/4)>b_--c_0'$. The left side exceeds $0.74$ while $b_--c_0'<0.56$ since $b_-$ decreases from $b_+(h)<0.834$.

Use specifically the **clipped pairing** (5) of the two-input proof. Its lower bound is $s\sqrt L\,t^{-\nu-o(1)}$ and the testing operator has norm at most $t^{a+o(1)}$ in the operator norm. Tracial Hölder on the two Jordan products, followed by the triangle inequality over the spatial box, therefore forces some single filtered component $Y$ to satisfy
$$
 \|Y\|_2^2\ge t^{\beta-\nu+\lambda/2-a-o(1)}
            =t^{\beta-c_0'+z/4-o(1)}.                          \tag{5}
$$
There is no inference of a two-point lower bound from a fourth moment alone. Boundedness of the clipped test is essential.

The filtering is by uniformly bounded joint spectral multipliers applied to a component of $B(s)$, possibly followed by a spatial average and a time shift. The input frequencies are at most $C t^{-\gamma+o(1)}$ in modulus, and rotations identify the three current laws. Hence the very same component satisfies
$$
 \|Y\|_2^2\le C V(s),\qquad
 \|Y\|_2^2\le Cs^2 N(Ct^{-\gamma+o(1)}).                        \tag{6}
$$
In the second inequality we used the transfer multiplier bound $s$ before squaring.

## 4. Choosing the horizon for a prescribed physical time

Given any large real $T$, first choose $H$ dyadic so $L\asymp T^{\lambda_0/g_-+\epsilon}$ for fixed $\epsilon>0$. This is possible within a constant factor because $L\asymp H^{2-2\nu}$. By (4) the frequencies in (6) have modulus below $1/T$ for large $T$. Thus
$$
 N(1/T)\ge t^{-\beta-c_0'+z/4-o(1)}
 \ge L^{-(b_++c_0')/\lambda_0-o(1)} .
$$
Let $\epsilon\downarrow0$ in the lower logarithmic exponent. Since $2(1-\cos y)/y^2$ is bounded below by a positive constant on $[-1,1]$, we have $V(T)\ge c T^2 N(1/T)$. This proves the two pointwise statements.

For the resolvent choose a **different** horizon so $L\asymp T^{\lambda_0/b_+-\epsilon}$, with small fixed $\epsilon>0$. Then $s\le T$ eventually by (3). The transfer multiplier of $V(s)$ is bounded by a constant times $T^2/(1+T^2\xi^2)$ at all frequencies. Equations (4)–(6) give
$$
 R_J(1/T)\ge c V(s)\ge L^{(b_--c_0')/\lambda_0-o(1)} .
$$
Letting $\epsilon$ decrease gives the third estimate. The upper bound $R_J(1/T)\le CT^\nu$ follows from $V(v)\le C(1+W(v))$ by the [single-cut estimate](../push/area.md) and exponential averaging. The dyadic width bound extends by binary subdivision of time. This upper bound also gives $N(1/T)\le CT^{\nu-2}$ directly. The [two spectral exponent identities](../advance/inverse.md) now yield the mass bounds in (2).

At $\nu=h$ the cubic gives $b_-=b_+=g_-$ and $b_{\rm all}=b_{\rm av}=h$. If only the upper growth exponent is specified, apply (2) with every fixed $\nu>h$ sufficiently close to $h$ and use continuity. This gives (1) without imposing a uniform constant at the critical exponent. In that case both mass ratios at the nodes have power $x_n^{2/h-3+o(1)}$ by taking right and left limits of the all-length bounds. This would exclude a positive finite $A$ in that regime.

## 5. A pointwise consequence under the wider two-thirds hypothesis

Assume instead just $W(t)\le t^{2/3+o(1)}$ on dyadic times. The [horizon argument](parity/README.md) gives $R_J(1/U)\ge U^{6/11-o(1)}$ at every large $U$, while the upper estimate in Section 4 gives $R_J(1/T)\le T^{2/3+o(1)}$. For $U\ge T$ split the defining integral at $1/T$.
$$
 R_J(1/U)\le 8U^2 N(1/T)+2R_J(1/T).
$$
Indeed on $|\xi|>1/T$ the first resolvent multiplier is at most $1/\xi^2$, which is at most twice the second multiplier. Put $U=T^{11/9+\epsilon}$ for any fixed $\epsilon>0$. The last term is then negligible. Letting $\epsilon$ decrease in the exponent gives
$$
 N(1/T)\ge T^{-16/9-o(1)},\qquad V(T)\ge T^{2/9-o(1)}
$$
at every sufficiently large real time in the logarithmic sense. This is weaker in power than the $6/11$ positive-fraction estimate but has no exceptional times. The box-width upper hypothesis remains essential to this deduction.
