# An explicit sufficient height

The constant in (1) can be taken to be $10^4$. The purpose of this calculation is to give a finite bound, and the numbers are deliberately loose. We only need the following estimates once there is an interior target with a positive source. In particular $W\ge3$. Use
$$
   J=\frac{W^2}q\log(2W/q),\qquad M=\lfloor W/q\rfloor,\qquad
   U=MJ,\qquad U\ge W\log 2 .
$$
It suffices to take $d\ge e^{10000 U}$, which follows from (1) with the stated constant. All logarithms are natural.

## Conditioning

The entropy bound of [the transfer argument](transfer.md) gives
$$
 \mathcal H\le W\delta\log(2e/\delta)\le 5W\delta\log(2W/q).
$$
Indeed $\delta\ge q/(3W)$ and $\log(3e)<4\log2$. Thus $\|\theta\|\le40J$. Since $\mathcal H\le 5J$ and $\|\xi\|\le1$, we have $\|\theta\|+|\log\rho|\le100J$. Any path of length $l$ bounds the final over initial eigenvector ratio by $e^{100lJ}$, using (T5). Taking a state of mass at least $3^{-W}$, a path of length $W(W-1)$ to an edge and then the edge itself, and using another such short path back from its head, gives
$$
                \log(1/\min_e x_e)\le300 W^2J.
$$

For the rounding step write $a=|\mathcal A|\le 3\cdot6^W\le e^{3W}$ and $v=|V|\le3^W\le e^{2W}$. The quantities of Section 3 there obey
$$
\begin{aligned}
 K&=1+(2+W^2)(av+W^2+3W)\le e^{10W},\\
 f&\le Ka(1+W^2)\le e^{15W},\\
 L_0&=(1+100W^2)f\le e^{20W}.
\end{aligned}
$$
For example $2+W^2\le e^W$ and $1+100W^2\le e^{3W}$ for $W\ge3$. The error of replacing $\log m!$ by $m\log m-m$ is at most $1+\log m$ for a positive integer $m$ by integral comparison. The negative logarithm in (T6) is therefore at most
$$
  5(a+v)\log(d+1)+(1+300 W^2J)(2L_0+K)
                  \le e^{40W}\log(d+1),
$$
where one can use $J\le W^3$.

## Prefix comparison

In [the strip proof](speed.md), each cup switch changes the total normalized east vector in $\ell^1$ by at most six. Including all new rows, the change is at most $8M$. The length change is at most $2M$ and the return path costs at most $4M$ rows. The logarithmic loss is thus at most $1400U$. Absorb $2^W$ to account for multiplicities and $W$ to compare probability with expectation. The decrease of $\mathbb E Z_t$ over $2M$ rows is at least $e^{-1500U}\mathbb E Z_t$, by $W\log2+\log W\le 2U$.

Hence the conditional log probability of opposite windings is bounded above by
$$
       \log W-\frac{d}{4M}e^{-1500U}+e^{40W}\log(d+1)
          \le -d e^{-1600U}.
$$
Indeed $\log(d+1)\le\sqrt d$, $40W\le60U$, $4M\le e^{3U}$ and $\sqrt d\ge e^{5000U}$. These bounds leave more than half of the negative term after subtraction of the losses. Finally $d e^{-1600U}\ge e^{8400U}>W\log 3+4\log(W+1)$, proving (4) with the claimed explicit threshold.
