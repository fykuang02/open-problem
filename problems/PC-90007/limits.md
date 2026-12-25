# Why the two-radius estimates alone do not yield a linear coupling bound

A comparison for [the two-radius argument](series.md). The example here is a family of artificial instruments. It does not follow the microscopic continuous-time process of PC-90007. It tests how far one can improve the *method* if using only the complex squared-norm bound, the free comparison and the Gaussian coefficient-size estimates at a single observation time. It applies even to the order-two entropy.

## 1. The scales

Let $w$ tend to infinity through odd primes and choose $u\in(0,1)$ by
$$
 \delta=\frac{\log 2}{\log(2/u)},\qquad
                u\sqrt\delta=1/w,\qquad t=\sqrt\delta/u .
$$
The left side in the middle equation is continuous and strictly increasing from zero to one, so this is possible and $u\downarrow0$. Thus
$$
                  u\sqrt{wt}=1,\qquad t\to\infty .
$$
Use $L=Bw$ qubits, or the fermionic occupation space of that size, with an even number $B$ of independent blocks. In each block all $2^w$ bit strings $b$ label outcomes. Write $P_b=|b\rangle\langle b|$ and $\pi$ for a cyclic shift of the sites. If $b$ is not constant, the orbit $\{\pi^j b:0\le j<w\}$ has size $w$ by primality. The two constant strings are called exceptional.

## 2. An entire family with quadratic growth and Gaussian coefficient estimates

Set $\theta=(\pi_{\rm circ}/2)z\sqrt{wt}$, where $\pi_{\rm circ}$ denotes the circle constant. In one block use
$$
 K_{b,z}=
 \begin{cases}
 \displaystyle
  \cos\theta\,P_b+
  \frac{\sin\theta}{\sqrt{w-1}}\sum_{j=1}^{w-1}P_{\pi^j b},
     & b\ \text{not exceptional},\\[4pt]
 P_b,& b\ \text{exceptional}.
 \end{cases}
$$
Form the tensor product between blocks and take counting measure on the resulting records. Every Kraus operator commutes with charge. Each term in a record even has the same charge as its label in each block. At real $z$ the instrument is trace preserving and unital after summing outcomes, since the orbit shifts are permutations and the distinct projectors are orthogonal. The input $I/2^L$ makes every outcome string equally likely.

In one block, for complex $z$ the operator $\sum_b K_{b,z}^\dagger K_{b,z}$ is diagonal. Its generic diagonal entry is $|\cos\theta|^2+|\sin\theta|^2=\cosh(2\operatorname{Im}\theta)$ and the exceptional entry is one. Hence by $\cosh x\le e^{x^2/2}$ the full $L$-site instrument has the operator estimate
$$
          \sum_b K_{b,z}^\dagger K_{b,z}
                  \le \exp\!\left[\tfrac12\pi_{\rm circ}^2 Lt
                               (\operatorname{Im}z)^2\right] I .
$$
This is stronger than the required quadratic Hilbert–Schmidt control. There are no endpoint factors or compensating phases needed here.

At $z=0$ all record operators are rank-one projectors. For every $j$, the full family $b\mapsto P_{\pi^j b}$ is also the instrument of a number-conserving Gaussian permutation of sites, a full simultaneous occupation readout, and the inverse permutation. The signs from permuting occupied sites cancel under conjugation. These families have $M_1=M_2=1$. Restricting any such family to the nonexceptional outcomes is the average of that family and its rephasing by the sign $+1$ on nonexceptional strings and $-1$ otherwise. Thus a restricted family has an expansion into these exact instruments, up to harmless record phases, with sum of absolute coefficients at most one.

Consequently each coefficient of order $k\ge1$ of the block family expands into rank-one Gaussian comparison families with sum of absolute coefficients at most
$$
 \sqrt{w-1}\,(\pi_{\rm circ}\sqrt{wt}/2)^k/k!
                      \ \le\ (wt/4)^k/k!
$$
for all sufficiently large $w$, because $2\pi_{\rm circ}/\sqrt{t}\le1$ eventually. The coefficient of order zero costs one. Tensor products of these expansions and the multinomial formula give the bound $(Lt/4)^k/k!$ at every order for the full family. In particular $M_1(K_z)\le \exp(|z|Lt/4)$. These estimates allow the coefficient-size controls of the two-radius proof with room to spare. No assertion of a common chronological Dyson representation with the original hopping, measurement clocks or fixed nearest-neighbor insertions is being made.

## 3. The real target point

At $z=u$ the angle equals $\pi_{\rm circ}/2$. The conditional output of each nonexceptional block is uniform on $w-1$ orthogonal states and that of each exceptional block is pure. Thus at every Rényi order $\alpha>0$, including one and two, the mean entropy density is exactly
$$
 \frac{\mathbb E S_\alpha}{L}=(1-2^{1-w})\frac{\log(w-1)}{w}
          \sim \sqrt{\log 2}\ u\sqrt{\log(1/u)}.
$$
For every fixed $w$ this holds uniformly as $B\to\infty$. The single-time inequalities just verified cannot by themselves force an $O(u)$ mean entropy density or the corresponding stronger exponential moment. In fact
$$
 \frac1L\log\mathbb E e^{\delta S_\alpha}
 =\frac1w\log\!\left[2^{1-w}+
                     (1-2^{1-w})(w-1)^\delta\right]
 \sim (\log 2)\,u\sqrt\delta .
$$
Removing the square root of the logarithm for the actual chain would require additional structural information, such as constraints between insertion families or the time composition of the physical process. The example gives no lower bound for that chain.
