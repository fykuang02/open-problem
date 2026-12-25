# A limitation of bounds on individual windows

Here is a static family of pure real Slater states. It simultaneously has the orders of growth $\log L$ and $\log^2 L$ for the two entropy estimates and satisfies the size-uniform late-time bound on every regularized window potential in W2, including the current correction. This only tests the inference from that bound. These states are **not** claimed to arise in the monitored dynamics.

Take both halves of length $2^m-1$ and form consecutive shells of widths $d=1,2,4,\ldots,2^{m-1}$ on each side, starting at a common cut. In a mirrored pair of shells use orthonormal real bases $u_i,v_i$, respectively, with all coordinates on their shell of modulus $d^{-1/2}$. They exist by tensor powers of the two-dimensional Hadamard transform. Occupy
$$
 w_i=\sqrt{1-a_i^2}\,u_i+a_i v_i,\qquad a_i=1/(2i),\quad 1\le i\le d
$$
independently for each pair. The interval spectrum contributed by this pair is $1-a_i^2$. Since $\sum_{i\ge1}i^{-2}(1+\log i)<\infty$, each shell contributes order one von Neumann entropy. Its half-order Rényi contribution is of order $\sum_{i\le d}1/i$. Summing gives the claimed growth.

Write $P$ for this projection. For any scale-$n$ window $f$ of F3 let $b_d=\min(d/n,\sqrt{n/d})$. In the shell pair of width $d$ the singular values of $[P,f]$ satisfy
$$
 \sigma_j\le C b_d/j. \tag{16}
$$
Indeed subtract from $P$ the projector onto the first half, which commutes with $f$. Within each orbital pair the difference has coefficients of order $1/i$. If $d\le n$, subtract the value of $f$ at the cut, leaving magnitude $O(d/n)$ on these shells. If $d>n$, support size gives $\|fu_i\|,\|fv_i\|\le C\sqrt{n/d}$. Thus omitting the first $k$ orbital pairs leaves a commutator of squared Hilbert–Schmidt norm at most $C b_d^2/(k+1)$. To see additivity in this estimate, bound the two products separately, using orthogonality on the unmultiplied side. The removed part has rank at most $4k$. Use the singular-value min-max principle with $k=\lfloor j/8\rfloor$ and the Hilbert–Schmidt bound for the remaining $j-4k$ values to get (16).

For $\Psi_s(Z)=\log\det(I+ZZ^T/s)$ this proves
$$
 \Psi_s([P,f])\le\sum_d\sum_{j=1}^\infty
   \log(1+C b_d^2/(sj^2))\le C'/\sqrt s .
$$
For the last step compare a decreasing series with the integral starting at zero, then use $\sum_d b_d\le C$. The correction commutator has rank $O(n)$ and squared Hilbert–Schmidt norm $O(1/n)$, hence its potential is at most $C n\log(1+C'/(n^2s))\le C''/\sqrt s$. By the log determinant subadditivity in [the proof of (T13)](tails.md), $\Phi_s=\Psi_s([P,X])/2\le C/\sqrt s$ as claimed. To rule out logarithmic growth one needs information beyond that individual-window estimate.
