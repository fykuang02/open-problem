# PC-90751 · A strict interacting bound on the XXZ domain-wall profile and its upper counting tail

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090751/) · Local research note

## Result

Use the open-chain Hamiltonian and wall of the question, \(n_x=s_x^z+1/2\), and take infinite volume first. Let \(Q_v(t)\) be the measured number of up spins at \(x\ge\lceil vt\rceil\), at one time \(t\). Write
\[
 G(v)=\frac{\sqrt{1-v^2}-v\arccos v}{\pi},\qquad -1<v<1.
\]
This is the cumulative free profile. I obtain a strict deficit for the interacting chain. For every fixed interior ray there is \(c_v>0\) such that, uniformly for \(|\Delta|\le1\) and \(t\ge1\),
\[
 \mathbb E Q_v(t)\le t\big[G(v)-c_v\Delta^2\big]+O_v(\sqrt t).
 \tag{1}
\]
For every fixed \(\epsilon>0\), some \(a_{v,\epsilon}>0\) gives, for large \(t\),
\[
 {\mathbb P}\{Q_v(t)\ge t[G(v)-c_v\Delta^2+\epsilon]\}
 \le e^{-a_{v,\epsilon}t^2}.
 \tag{2}
\]
These are one-sided bounds. In particular the limsup of the time-averaged central current at \(\Delta=1/2\) is at most \(1/\pi-c_0/4\). The coefficient proved here is conservative. This does **not** identify the requested \(3/(4\pi)\), prove existence of the limit, or settle any of the three main milestones. No hydrodynamic closure or distinction between rational and irrational anisotropy is used.

The key is an explicit local commutator whose expectation in the maximally current-carrying free sea has a definite sign. It can be added to the current in a moving interval at bounded endpoint cost. A quantitative stability estimate for the free sea turns this sign into a quadratic deficit.

## 1. An interval operator inequality

Write \(H=H_0+\Delta V\), \(V=\sum_x(n_x-1/2)(n_{x+1}-1/2)\). In open-chain Jordan–Wigner variables set \(T_x=c^\dagger_{x+1}c_x\). Then the hopping and current densities are \((T_x+T_x^\dagger)/2\) and \(j_x=(T_x-T_x^\dagger)/(2i)\), respectively. In particular \(\dot n_x=j_{x-1}-j_x\).

For an interior interval \(I\) of \(W\) sites define
\[
 A_I=\sum_{x\in I}(j_x-v n_x),\qquad
 B_I=\sum_{x\in I}i[V,j_x],\qquad C_I=i[H,B_I].
\]
All are sums of uniformly bounded finite-support terms. I will show that a real \(\kappa=\kappa_v(\Delta)\) of bounded magnitude can be chosen so that
\[
 A_I+\kappa C_I
 \ \le\ W[G(v)-c_v\Delta^2]\,\mathbf1+O_v(1)\mathbf1 .
 \tag{3}
\]
For this estimate alone close the interval into a **periodic fermion** ring and use the corresponding complete sums \(A,B,C\) there. Removing the wrap terms and restoring the exterior terms changes only \(O(1)\) bounded summands. This comparison takes place in the local CAR algebra, so no periodic spin boundary convention is needed. Arbitrary states may be averaged over fermionic translations since the three complete sums are invariant.

Take momenta \(k=2\pi l/W\) with \(c_x=W^{-1/2}\sum_k e^{ikx}c_k\). Write \(w(k)=-\sin k\). Then \(A=\sum_k(w(k)-v)c_k^\dagger c_k\). Use the sea \(F\) filling precisely \(w(k)>v\), leaving any ties empty. For any translation-invariant state \(\rho\) define
\[
 \delta=\frac{\langle A\rangle_F-\langle A\rangle_\rho}{W}
 =\frac1W\sum_k d_k\langle b_k^\dagger b_k\rangle_\rho,\quad
 d_k=|w(k)-v|,
\]
where \(b_k=c_k^\dagger\) in the filled set and \(b_k=c_k\) otherwise. The extremal density is \(G(v)+O(1/W)\) by the Riemann sum for \((w-v)_+\).

### A local stability estimate

For any fixed local particle-number-preserving polynomial \(O\) in the fermions,
\[
 |\langle O\rangle_\rho-\langle O\rangle_F|
 \le K_{O,v}(\sqrt\delta+W^{-1}).
 \tag{4}
\]
Here is the proof, including the soft modes. For \(0<a\le2\) the fraction of momenta with \(d_k\le a\) is at most \(D_v a+4/W\) for a finite \(D_v\), since the two roots are simple. The mean number of wrong occupations per site is thus bounded by \(D_va+4/W+\delta/a\). Taking \(a=\sqrt\delta\) (or a limit at zero) gives \(O_v(\sqrt\delta+W^{-1})\).

Split each site operator into its two Fourier pieces on the filled and empty sets. Normal order the resulting fields with respect to the \(b\)-vacuum using CAR. All contractions have modulus at most one and the constant term is the sea expectation. Each remaining field has norm at most one. In any mixed term, a leftmost creator and rightmost annihilator each cost at most the square root of the mean wrong occupation by translation invariance and Cauchy–Schwarz. This gives (4) for such terms. A pure pair of creators or annihilators has zero expectation. Number conservation requires one hole and one particle, while translation invariance requires their original momenta to coincide, which is impossible.

For \(m\ge4\) pure annihilators (take adjoints for creators), cut all \(m\) fields to \(d_k\le a\), starting at \(a=2\). Telescope the difference to \(a/2\) one field at a time. The shell field on \(a/2<d_k\le a\) can be anticommuted to the right without contractions. Its root-mean-square norm on the state is at most \(\sqrt{2\delta/a}\), since within each Fourier piece translation invariance diagonalizes the occupation matrix. Each of the other \(m-1\) fields has operator norm at most \(\sqrt{D_v a+4/W}\) by CAR. For dyadic \(a\ge1/W\) this costs at most
\[
 m\sqrt{2\delta}\,(D_v+4)^{(m-1)/2} a^{(m-2)/2}
\]
per scale, summable with no logarithm. The last product below \(1/W\) costs \(O_v(W^{-m/2})\). The number of terms and contractions is bounded independently of \(W\). This proves (4) without assuming that \(\rho\) is Gaussian.

### Sign and strict positivity

Let \(J=\sum_x j_x\) on the ring. Since \(F\) is also an eigenstate of \(H_0\),
\[
 W^{-1}\langle C\rangle_F
 =-\Delta W^{-1}\langle[V,[V,J]]\rangle_F
 =-\Delta [R(v)+O_v(W^{-1})].
 \tag{5}
\]
In fact \([V,[V,j_x]]=(n_{x-1}-n_{x+2})^2 j_x\) by taking the change of the diagonal interaction on a single hop. Put \(\theta=\arccos v,\ p=\theta/\pi,\ s_l=\sin(l\theta)/(\pi l)\) for \(l>0\). The limiting two-point function is \(\langle c_x^\dagger c_{x+l}\rangle_F=(-i)^l s_l\). Wick expansion gives
\[
 R(v)=2\left[p s_1-s_1s_2-
 \det\begin{pmatrix}
 p&s_3&s_1\\ s_3&p&s_2\\ s_2&s_1&s_1
 \end{pmatrix}\right].
 \tag{6}
\]
The two single-number terms are equal by reflection after the phase rotation. The determinant uses creation sites \((-1,2,1)\) and annihilation sites \((-1,2,0)\). Finite-ring errors in each local contraction are \(O_v(1/W)\). At the origin \(R(0)=1/(2\pi)+8/(9\pi^3)>0\).

To see strict positivity throughout the interior without trigonometric cancellation, insert a momentum occupation basis into the double commutator. Since \(V\) conserves particle number, the result per site is
\[
 \frac{2}{W}\sum_b (A_F-A_b)|\langle b|V|F\rangle|^2\ge0 .
\]
Remove two occupied modes \(p_1,p_2\) and insert two empty modes \(q_1,q_2\) with the same total momentum modulo \(2\pi\). The matrix element in absolute value is
\(W^{-1}|e^{ip_1}-e^{ip_2}|\,|e^{iq_1}-e^{iq_2}|\), from antisymmetrizing the two plane waves on each adjacent pair and summing over its translations. Choose distinct incoming momenta near \(-\pi/2\) symmetrically about that center, and distinct outgoing momenta near \(+\pi/2\) likewise. Their sums agree modulo \(2\pi\). For a small open box of three independent momenta around these choices all four remain strictly inside the corresponding regions, the two differences stay bounded away from zero and \(A_F-A_b\) stays positive. This gives order \(W^3\) different transitions up to fixed permutations. Their contribution stays strictly positive in the limit.

Apply (4) to a density of \(C\), with a common \(K_v>0\) for \(|\Delta|\le1\) by linearity. Combining (4) and (5) gives for bounded \(\kappa\)
\[
 W^{-1}\langle A+\kappa C\rangle_\rho
 \le G(v)-\kappa\Delta R(v)-\delta+|\kappa|K_v\sqrt\delta+O_v(W^{-1}).
\]
Set \(\kappa=2\Delta R(v)/K_v^2\) and use \(-\delta+|\kappa|K_v\sqrt\delta\le\kappa^2 K_v^2/4\). This proves (3) with \(c_v=R(v)^2/K_v^2>0\). The constant \(K_v\) can be enlarged freely. Only strict positivity of the deficit, not numerical sharpness, is asserted.

## 2. A moving ramp and the mean profile

Work first in a finite open chain so large the intervals below stay in its interior for \(0\le s\le t\). Put
\[
 X(s)=\sum_x [x-vs]_0^W n_x,\qquad [z]_0^W=\min(W,\max(0,z)),\qquad
 I_s=\{x:0<x-vs\le W\}.
\]
Here \(W\) is a positive integer. The initial wall has \(X(0)=0\) on its support and
\(0\le W Q_v(t)-X(t)\le W(W+1)\) as diagonal operators. The explicit time derivative plus the Heisenberg commutator obey
\[
 \partial_s X+i[H,X]=A_{I_s}+O_v(1)
\]
almost everywhere. The hopping weights are consecutive ramp differences in \([0,1]\), with only a bounded number of endpoint discrepancies. On each interval of constant \(I_s\), add the derivative of \(\kappa\langle B_{I_s}\rangle\) and use (3). The endpoints cost \(O_v(W)\). Each unit shift changes \(B_{I_s}\) by \(O(1)\) and there are at most \(1+|v|t\) shifts. Dividing by \(W\) yields
\[
 \mathbb E Q_v(t)\le t[G(v)-c_v\Delta^2]+O_v(1+W+t/W).
\]
Use \(W=\lceil\sqrt t\rceil\). The bound survives the volume limit by first restricting the nonnegative count to a finite right endpoint and then using monotone convergence. For \(v=0\) the mean equals \(\int_0^t J(-1,s)\,ds\) by continuity, since the remote current vanishes by locality against the empty right reference state.

Consequently every weak subsequential Euler profile \(m_*\) satisfies
\[
 \int_v^\infty (m_*(z)+1/2)\,dz\le G(v)-c_v\Delta^2 .
\]
Indeed apply (1) on bounded intervals first, approximating their indicators by continuous tests using the bounded lattice densities. Sending \(v\uparrow1\) also excludes nonzero macroscopic mass beyond speed one. This is weaker than the proposed interacting front at \(\sin\gamma\).

## 3. A quadratic-in-time upper tail

For completeness the same strict coefficient survives at the level of an exponential moment. Write \(g=G(v)-c_v\Delta^2\), let \(\psi(s)\) solve the finite-chain Schrödinger equation, and for sufficiently small fixed \(\lambda>0\) put
\[
 D(s)=e^{\lambda X(s)/2},\qquad Y(s)=e^{\lambda\kappa B_{I_s}/2},\qquad
 \xi(s)=Y(s)D(s)\psi(s).
\]
Between jumps of \(I_s\), its generator is
\[
 Y[(\lambda/2)\partial_s X-iDHD^{-1}]Y^{-1}
 =-iH+\tfrac\lambda2(\partial_s X+i[H,X]+\kappa C_{I_s})+E,\qquad
 \|E\|\le C_v\lambda^2(W+1).
 \tag{7}
\]
Here and below bounds are independent of chain length. For \(D\) the identity is local despite its large norm. Hopping across bond \(x\) is multiplied by \(e^{\pm\lambda g_x/2}\) with \(g_x\) the ramp difference, and the entire diagonal interaction is unchanged. Only \(W+O(1)\) bonds are affected. The Taylor remainders are sums of bounded local terms of order \(\lambda^2\).

For \(Y\), the \(m\)-fold commutator of \(B_{I_s}\) with any fixed-range term \(h\) has norm at most \(\|h\| C^m m!\). At each step only terms meeting the current support contribute, the length grows at most linearly, and a commutator costs at most twice the product of norms. In the first commutator with \(H\) only \(O(W+1)\) initial bonds meet the support. The resulting series converges absolutely for small \(\lambda\), with the stated remainder after the linear term. This also bounds conjugation of the local first-order and remainder terms from \(D\), proving (7).

At a jump write \(B(u)=(1-u)B_{\rm old}+u B_{\rm new}\). The derivative of \(e^{\tau B(u)}\) times its inverse is
\[
 \tau\int_0^1 e^{a\tau B(u)}(B_{\rm new}-B_{\rm old})e^{-a\tau B(u)}\,da,\qquad
 \tau=\lambda\kappa/2.
\]
The difference is a bounded number of local endpoint terms. The same commutator bound gives a norm \(O_v(\lambda)\) uniformly in \(W\), so the jump costs only \(O_v(\lambda)\) in log norm. Removing \(Y\) at the final endpoint and inserting it at the start costs \(O_v(\lambda W)\).

Take the derivative of \(\log\|\xi\|^2\), use (3) and (7), and compare the commuting \(X(t)\) and \(Q_v(t)\). For some \(C_v<\infty\) one gets
\[
 \log\mathbb E e^{\lambda W Q_v(t)}
 \le\lambda W t g+C_v[\lambda(t+W+W^2+1)+\lambda^2(W+1)t].
 \tag{8}
\]
This passes to infinite volume exactly as for the mean, using truncated exponential moments. For the event in (2), Markov's inequality subtracts \(\lambda Wt(g+\epsilon)\). Choose first \(\lambda\) and then \(\alpha>0\) small enough in terms of \(v,\epsilon\), and \(W=\lceil\alpha t\rceil\). The \(\lambda^2Wt\) and \(\lambda W^2\) errors are absorbed by half the excess. The remainder is \(O(t)\), proving (2).

## 4. What a commutator bound can miss

There is a useful calibration independent of the wall. Write \(\Delta=\cos\gamma\), \(u=\sin\gamma\). In the product spin helix with site state \(\sqrt{1-p}|0\rangle+\sqrt p\,e^{-i\gamma x}|1\rangle\), the two-site Hamiltonian \(h_x\) satisfies on that product
\[
 (h_x-\Delta/4)|\mathrm{helix}\rangle
 =-\tfrac{i u}{2}(n_x-n_{x+1})|\mathrm{helix}\rangle .
\]
The identity follows on the two one-particle components. Summation telescopes, so every interior local commutator expectation with \(H\) vanishes by factorization at the remote endpoints. In particular \(\langle C_I\rangle=0\) while \(\langle j_x\rangle=u p(1-p)\). Hence **any** estimate of type (3) valid for all states must have right hand side per site at least \(\max_{0\le p\le1}\{u p(1-p)-vp\}\), equal to \((u-v)^2/(4u)\) when \(u>0,\ |v|\le u\). This is a lower bound on the variational ceiling only. It gives no lower bound on the wall transfer. At \(\Delta=1/2,\ v=0\) it is \(\sqrt3/8\).

## Sources and scope

[Collura, De Luca and Viti](https://arxiv.org/abs/1707.06218) give the target hydrodynamic profile. [Stéphan](https://arxiv.org/abs/2112.12092) gives interacting lattice time-evolution formulas. The [free-chain counting rate](https://arxiv.org/abs/1901.07228) motivates testing the \(t^2\) speed. The result here is an upper bound for the interacting count, with no full rate function. [Spin-helix states](https://arxiv.org/abs/1703.08233) motivate the calibration. The [ground-state emptiness instanton](https://arxiv.org/abs/2612.19162) and the [domain-wall return probability](https://arxiv.org/abs/1707.06625) concern different events. In particular this work does not use the earlier PC-14085 calculation of the return amplitude.

The finite tests in this folder check signs, factors, the sea formula against an independent two-particle sum, and the moving exponential tilt. Neither (1) nor (2) is extrapolated from finite data.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
