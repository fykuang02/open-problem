# A uniform time-average bound and a forced reversal after large PXP imbalance peaks

[Physics Commons PC-009196](https://openrsi.foundation/openrsi-physics/commons/p/PC-009196/) · Partial analytic and computer-assisted result

## Result and scope

Let $m=m_\lambda$ be the thermodynamic imbalance of the specified Néel quench. I prove two bounds valid starting at **any** time $s\ge0$.

1. For $|\lambda|\le 1/32$ and $T>0$,

$$
\left|\frac1T\int_s^{s+T} m(t)\,dt\right|
\le \frac14+\frac{68387}{15625\,T}.
\tag{1}
$$

2. For all real $\lambda$, put $a=2\sqrt{1+\lambda^2}$, $b=2\sqrt{1/3+\lambda^2}$, $r=a/b$ and $\Delta=\frac\pi2(1/a+1/b)$. Then

$$
\left|m(s+\Delta)+r m(s)
 -2\lambda^2\left(b^{-2}+r a^{-2}\right)\right|
 \le \frac{1+r}{2}.
\tag{2}
$$

In particular a limiting value at weak field must lie in $[-1/4,1/4]$. A plateau of either sign above $1/4+\eta$ in absolute imbalance has duration at most $68387/(15625\eta)$. The second bound relates actual times, including isolated late revivals. For $|\lambda|\le1/32$, every $m(s)\ge0.95$ forces $m(s+\Delta)<-0.27$. Indeed $r>1.73$ and the field offset in (2) is below $0.003$.

Write $M=\limsup m$ and $m_*=\liminf m$. The pointwise result gives

$$
m_*\le(1+r)/2+2\lambda^2(b^{-2}+ra^{-2})-rM .
$$

Neither bound establishes that peaks above a particular threshold occur at arbitrarily late times. Small persistent oscillations and convergence inside the indicated interval both remain possible. Thus the dichotomy in the question stays open.

## 1. Exact local certificate for (1)

The state is invariant under translation by two sites throughout the evolution. In a window starting on an odd site use zero-based labels $0,\ldots,9$, so the expectation of $M_0=n_0-n_1$ is the full imbalance. On the 144 allowed open ten-site words set

$$
H_w(\lambda)=\sum_{j=1}^8 P_{j-1}X_jP_{j+1}
-2\lambda\sum_{j=0}^9(-1)^j n_j .
$$

The accompanying [integer coefficient file](certificate.txt) defines a real symmetric matrix $A$ and a real antisymmetric matrix $F$ on the 55 allowed eight-site words. Order the words lexicographically from index zero. A row `T i j z` sets $A_{ij}=A_{ji}=z/10^6$. A row `F i j z` sets $F_{ij}=-F_{ji}=z/10^6$. Other entries are zero. Embed each matrix on eight consecutive sites with identity on the rest and compress to allowed words. Subscripts indicate the starting site.

The following matrix inequality holds on the open window for $|\lambda|\le1/32$,

$$
M_0+A_0-A_2+[H_w(\lambda),F_1] \ \le\ I/4 .
\tag{3}
$$

**Exact verification.** [check.py](check.py) forms $16\cdot 10^6$ times the right side minus the left side at $+1/32$ as a symmetric integer matrix. It applies fraction-free elimination, testing at each step that division is exact and the leading principal minor is positive. All 144 pass, which proves positive definiteness by Sylvester's criterion. Excitation parity conjugates $H_w(\lambda)$ to $-H_w(-\lambda)$, leaves $A$ unchanged and negates $F$ by their entry parities. Thus the other endpoint is equivalent. Affineness gives the closed interval.

**Boundary check.** Extend local matrices by zero on forbidden words before embedding. $F_1$ is diagonal in its two endpoint bits 1 and 8. It preserves the full blockade subspace since these bits are unchanged. The flips centered at 0 and 9 commute with it, as they see only its diagonal endpoint bits. Consequently its commutator with the full Hamiltonian agrees on the physical subspace with the one in (3). Compression of the $A$ terms does not change their expectations in a blockade state. Their expectations cancel by translation by two. These statements hold, for example, on every even ring of length at least 12.

Since $-iF_1$ is Hermitian,

$$
m_L(t)+\frac{d}{dt}\langle-iF_1\rangle_t\le 1/4 .
$$

The maximum absolute row sum bounds $\|F\|\le68387/31250$, since $F$ is antisymmetric. Integrating costs at most twice this at the endpoints. Starting the same window on an even site changes $\lambda$ to $-\lambda$ and the measured imbalance to $-m_L$. This gives both signs of (1). Taking the thermodynamic limit at each fixed interval uses $|m_L|\le1$ and dominated convergence. In particular no assumption about relaxation of a finite ring enters the limit.

## 2. Exact acceleration of the Néel quench

Now restore the site's one-based indexing from the question. Put $s_j=(-1)^{j-1}$,

$$
Q=\sum_j s_j n_j,\quad Q_2=\sum_j s_j n_j n_{j+2},
\quad D=\sum_j D_j,\quad D_j=P_{j-1}X_jP_{j+1}.
$$

Then $H=D-2\lambda Q$. On the blockade space,

$$
[Q,[D,Q]]=-D,\qquad [D,[D,Q]]=2Q_2.
\tag{4}
$$

The first follows because each flip changes $Q$ by one in absolute value. For the second, non-neighboring cross terms commute. The two orders on a neighboring pair cancel because the two local signs are opposite. In detail, $[D_j,[D_{j+1},n_{j+1}]]$ and $[D_{j+1},[D_j,n_j]]$ both exchange $10$ and $01$ when the two outer sites are vacant, and vanish otherwise. The on-site terms sum to $2\sum_j s_j P_{j-1}Z_jP_{j+1}$. On allowed words the projected $Z$ equals $2n_j-P_{j-1}P_{j+1}$. Expanding the projectors gives the second identity.

Initially $\langle H\rangle=-\lambda L$, hence $\langle D\rangle/L=-\lambda(1-m_L)$. With $m_{2,L}=2\langle Q_2\rangle/L$, (4) gives

$$
m_L''=-2m_{2,L}+4\lambda^2(1-m_L).
\tag{5}
$$

In particular $m_L''(0)=-2$.

## 3. Two supporting lines and a fixed time delay

In each allowed configuration write $x,y$ for the fractions occupied on the odd and even sublattices, and $u,v$ for the respective fractions of oriented $10$ bonds within those sublattices. The imbalance and pair imbalance are $x-y$ and $x-y-u+v$. We have $u\le x$ and $u\le 1-x-y$, the latter because every occupied even site requires a $00$ bond on the odd sublattice, whose $00$ fraction is $1-x-u$. Thus

$$
u-v\le 1-(x-y),\qquad
3(u-v)\le 2x+(1-x-y)=1+x-y.
$$

Interchange the sublattices and take expectations. It follows that for $\sigma=\pm1$, $z=\sigma m_L$ satisfies

$$
\sigma m_{2,L}\ge 2z-1,\qquad
\sigma m_{2,L}\ge(2z-1)/3.
$$

By (5) these give two differential inequalities,

$$
z''+a^2z\le 2+4\sigma\lambda^2,\qquad
z''+b^2z\le 2/3+4\sigma\lambda^2 .
$$

Integrate the first for $h=\pi/(2a)$ with the nonnegative velocity kernel $\cos(a(h-u))$ for $0\le u\le h$. The coefficient of the initial velocity vanishes, giving

$$
z'(s+h)\le-a z(s)+(2+4\sigma\lambda^2)/a.
$$

Integrate the second for $\pi/(2b)$ from this intermediate time using the nonnegative position kernel $\sin(bu)/b$ in the remaining time $u$. The coefficient of the intermediate position vanishes. Therefore

$$
z(s+\Delta)\le z'(s+h)/b+(2/3+4\sigma\lambda^2)/b^2 .
$$

Combining and passing to the pointwise thermodynamic limit proves (2). This proof uses no assumption on the sign of the instantaneous velocity.

## Prior work and reproduction

[Turner et al.](https://arxiv.org/abs/1711.03528) identified the scar mechanism in the constrained chain. [Lin, Chandran and Motrunich](https://arxiv.org/abs/1910.07669) derive perturbative lower bounds on thermalization times. [Zhang et al.](https://arxiv.org/abs/2211.05140) address Néel revivals using finite-size scaling of scar eigenstates. [Desaules et al.](https://arxiv.org/abs/2301.07717) study confinement and scarring in a PXP model with mass and staggered terms. Here the additional statements are the explicit uniform bound (1) and the two-time constraint (2) in the convention of the Commons problem.

Run `python -I -B check.py` with standard Python 3, assertions enabled. [Recorded output](output.txt) includes independent finite-ring checks of (4) and the two supporting lines. The optional `search.py` used NumPy and SciPy to minimize a smoothed largest eigenvalue and round the coefficients. Its search parameters were `10 0.03125 candidate.txt`. Only the supplied rational certificate and the integer verifier are needed for (3).

No official checking program is supplied. [Research log](log.md).
