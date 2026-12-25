# A time-averaged lower bound on the transfer tail

Use $\tau=|Jt|$ and $H=\sum_j(1-p_j)/2$ with $p_j$ the nearest-neighbor swap, as in [the moment estimates](moments.md). Denote the quantum probability $\Pr_\tau(Q\ge m)$ by $P_m(\tau)$. For $x\ge4$ and integers $1\le m\le x$ we prove
$$
 \frac{2}{\pi}\int_0^\infty\frac{x}{x^2+\tau^2}
       [-\log P_m(\tau)]\,d\tau
 \ \le\ C\left(\sqrt{x}+\frac{m^3}{x}\right).                 \tag{A1}
$$
In particular, on any fixed window $0\le a<b<\infty$,
$$
 \exp\left(\frac{1}{(b-a)x}\int_{ax}^{bx}\log P_m(\tau)\,d\tau\right)
 \ \ge\ \exp[-C_{a,b}(\sqrt{x}+m^3/x)] .                    \tag{A2}
$$
For $m\ge c\sqrt{x}$ the cost on the right is at most $C_{a,b,c} m^3/x$ in the negative logarithm. These bounds concern geometric averages. They allow exceptional times. The [very far tail](tail.md) has a separate pointwise estimate in another regime.

## 1. A comparison between classical and quantum evolutions

Work first on a finite open chain with sites $-n+1,\ldots,n$, $n>4m+1$. Let $\phi$ denote the initial wall and $\Pi$ the diagonal projection onto the event $E=\{Q\ge m\}$. In imaginary time the entries of $e^{-xH}\phi$ form the probability distribution $\rho$ for symmetric simple exclusion, with rate $1/2$ for each allowed jump. The identification follows immediately from the swap generator. The quantum probability at real time is $\|\Pi e^{-i\tau H}\phi\|^2$.

Let $v$ be $\Pi e^{-xH}\phi$ normalized to a unit vector. The analytic function $f(z)=\langle v,e^{-zH}\phi\rangle$ has modulus at most one for $\operatorname{Re}z\ge0$ and $f(x)>0$. Map the disk to the right half-plane by $z=x(1+w)/(1-w)$. The submean inequality for $\log|f|$ on circles about $w=0$, followed by Fatou's lemma for $-\log|f|^2\ge0$, gives
$$
 \frac{2}{\pi}\int_0^\infty\frac{x[-\log P_m(\tau)]}{x^2+\tau^2}\,d\tau
 \ \le\ -\log\|\Pi e^{-xH}\phi\|^2
 =-\log\sum_{\xi\in E}\rho(\xi)^2.                          \tag{A3}
$$
Indeed $|f(i\tau)|^2\le P_m(\tau)$, the quantum probabilities are even in $\tau$, and the uniform circle measure at the boundary maps to $x\,d\tau/[\pi(x^2+\tau^2)]$ on the whole line.

For any distribution $\nu$ supported on $E$, concavity of the logarithm applied to $\rho(\xi)^2/\nu(\xi)$ under $\nu$ gives
$$
 -\log\sum_{\xi\in E}\rho(\xi)^2
 \le 2D(\nu\|\rho)+S(\nu),                                  \tag{A4}
$$
where $D$ is relative entropy and $S$ is Shannon entropy, in nats. The Shannon term is important because (A3) involves a sum of squared probabilities.

## 2. A local change of jump rates

Suppose $\sqrt{x}\le m\le x$. Set $L=4m$ and $\theta=8m/x$. Evolve for time $x$ from the same wall, replacing the right and left rates at bonds $(y,y+1)$ with $|y|<L$ by
$$
 r_+=e^\theta/2,\qquad r_-=e^{-\theta}/2 .
$$
Outside these bonds the rates stay symmetric. Denote the final distribution by $\pi_x$.

At intermediate time $s$, let $N_y$ count the particles strictly to the right of $y$ and define $h_y=2N_y+y$. Initially $h_y=|y|$. At every time $h_y\ge|y|$ by conservation and the capacity of the left region. Neighboring heights differ by one in absolute value. Put $u_y(s)=\mathbb E[\exp(-\theta h_y)]$ in this modified process. For $|y|<L$ the exact equation is
$$
 \partial_s u_y
  =\tfrac12(u_{y-1}+u_{y+1}-2u_y)-(\cosh\theta-1)u_y .       \tag{A5}
$$
Only a jump across bond $y$ changes $h_y$. At a local minimum of $h$ a right jump increases it by two, giving a relative rate of change $r_+(e^{-2\theta}-1)=-\sinh\theta$. At a maximum the change has the opposite sign. On a slope both sides of the generator identity vanish.

The boundary values at $\pm L$ are at most $e^{-\theta L}$. The spatially constant function $e^{-\theta L}+\exp[-s(\cosh\theta-1)]$ is a supersolution of (A5) and initially dominates $u$. Since $h_0=2Q$ and $x(\cosh\theta-1)\ge x\theta^2/2=4\theta m$,
$$
 \pi_x(Q<m)\le e^{2\theta m}u_0(x)
 \le 2 e^{-2\theta m}\le 2e^{-16}<1/2.                      \tag{A6}
$$

The relative entropy of the changed path measure with respect to the original path measure is the integral of the expected sum, over allowed changed jumps, of
$$
 r_\pm\log(2r_\pm)-r_\pm+\tfrac12 .
$$
This follows by taking the mean of the jump log likelihood ratios and subtracting the integrated difference in total rates. The expression is at most $C\theta^2$ for $0\le\theta\le8$. There are fewer than $2L$ changed bonds, each permitting at most one jump in a given state. Taking the endpoint cannot increase relative entropy, so
$$
 D(\pi_x\|\rho)\le C L x\theta^2\le C' m^3/x .               \tag{A7}
$$

## 3. Endpoint entropy and the thermodynamic limit

By subadditivity the central sites $|j|\le L$ cost at most $(2L+1)\log 2$ in Shannon entropy. On the right let $v_d(s)$ be the particle probability at $L+d$ for $1\le d\le R=n-L$. It obeys the discrete heat equation with coefficient $1/2$, since all bonds incident to these sites are symmetric. The initial data are zero, the inner boundary $v_0$ is at most one, and the outer boundary is reflecting, $v_{R+1}=v_R$. For $\kappa=x^{-1/2}$ a supersolution is
$$
 e^{s(\cosh\kappa-1)}
   \big(e^{-\kappa d}+e^{-\kappa(2R+1-d)}\big).
$$
It satisfies the same reflection rule and bounds the inner boundary. Thus $v_d(x)\le C e^{-d/\sqrt{x}}$ uniformly in the chain length. The same argument holds for hole probabilities to the left of $-L$, with the corresponding outer distance. Binary entropy at probability $v$ is at most $C\sqrt v$ on $[0,1]$, so the total contribution from both exteriors is $O(\sqrt x)$. We have proved $S(\pi_x)\le C(m+\sqrt x)$.

Use $\nu=\pi_x(\cdot\mid E)$ in (A4). Writing $p=\pi_x(E)\ge1/2$, the entropy decomposition by this event gives
$$
 p S(\nu)\le S(\pi_x),\qquad
 p D(\nu\|\rho)\le D(\pi_x\|\rho)+\log 2 .
$$
Together with (A7), this bounds (A3) by $C m^3/x$ for $m\ge\sqrt x$. Smaller thresholds follow from monotonicity using $\lceil\sqrt x\rceil$. In this latter case take the chain large enough for the larger threshold. The fixed-time probability convergence proved in [moments.md](moments.md) and Fatou's lemma pass (A1) to the infinite chain. The Poisson density is bounded below by $2/[\pi x(1+b^2)]$ on $[ax,bx]$, proving (A2).

## 4. Consequence for growing moment orders

Let $\mathcal G_{a,b,x}(Y)$ denote the geometric mean of a nonnegative quantity $Y(\tau)$ for uniform time on $[ax,bx]$, allowing $\log 0=-\infty$ on null sets. In the estimates below (A1) gives integrability of the negative logarithm of the relevant tail probability. As $x$ grows, (A2) implies
$$
 \mathcal G_{a,b,x}\big(\|Q\|_{L^r}\big)\ge c_{a,b}(rx)^{1/3}
 \quad(\sqrt x\le r\le x^2).
$$
Indeed take $m=\lfloor(rx)^{1/3}\rfloor$. At each time $\|Q\|_{L^r}\ge m P_m(\tau)^{1/r}$, and $(\sqrt x+m^3/x)/r\le2$. For $r\ge C_b x$ with a sufficiently large $C_b$, (M1) gives $\mathbb E_\tau Q\le m/2$ throughout the window. Hence also
$$
 \mathcal G_{a,b,x}\big(\|Q-\mathbb E_\tau Q\|_{L^r}\big)
 \ge c'_{a,b}(rx)^{1/3}\qquad (C_b x\le r\le x^2).          \tag{A8}
$$
Here the expectation is taken separately at each time. This lower estimate for growing orders does not determine the variance.
