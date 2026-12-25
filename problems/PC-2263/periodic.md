# Periodic transfer matrices, the spectral gap and the covariance kernel

Use [the unitary channel](laxoverlap.md), [the rank transitions](conductance.md) and [the open-interval covariance](kernel.md). We prove the periodic version of the Hilbert–Schmidt kernel in [Ilievski, Medenjak and Prosen, Eqs. (7), (17), (23)](https://arxiv.org/pdf/1506.05049#page=2). We also verify simplicity and strict spectral dominance for their mixed transfer operator at the evaluation parameters. These statements apply to fixed positive integer or half-integer auxiliary spins and real spectral parameters. No uniform lower bound on the spectral gap as the spins grow is asserted here.

## 1. The positive-rank block

Write $\mathcal T_{s,b}(u)$ for the four coefficient maps in (X3), with $b=0$ denoting the identity letter. Relative to the normalized Hilbert–Schmidt orthogonal sum $\operatorname{End}(V_s)=\mathbb C1\oplus\mathcal E_s$, where $\mathcal E_s$ consists of traceless matrices, they have the form
$$
       \mathcal T_{s,b}=
       \begin{pmatrix}\delta_{b0}& *\\0&B_{s,b}\end{pmatrix}.
$$
For a word $w=b_1\ldots b_k$ let $B_{s,w}=B_{s,b_k}\cdots B_{s,b_1}$. We have
$$
 \sum_{|w|=k}\|B_{s,w}X\|_2^2\le C e^{-c k}\|X\|_2^2,\qquad
 \sum_{|w|=k}\|B_{s,w}\|_{\rm op}^2\le C' e^{-c k}.             \tag{P1}
$$
Constants may depend on $s,u$. In the second inequality the operator norm is for linear maps on the finite-dimensional Hilbert space $\mathcal E_s$.

For the first inequality the sum is the squared norm still in positive auxiliary ranks after $k$ steps. It is a rotation-invariant quadratic form of $X$, hence scalar on each of the inequivalent input ranks. On a given rank the successive norms are computed by the rank chain of (Y3). Equivalently, propagate the normalized projector on that rank and trace out each emitted physical letter space. By covariance the resulting density on the auxiliary operator space stays a mixture of normalized rank projectors. In particular no assumption on the orientation of $X$ is needed. The downward probability in (Y3) is positive at every positive rank, for any fixed real $u$. From each rank absorption thus occurs within $2s$ steps with probability at least some $\delta(s,u)>0$. Iteration proves the exponential estimate. Summing over an orthonormal input basis proves the second inequality.

For instance the matrix
$$
              \sum_b \overline{\mathcal T_{s,b}(u)}
                          \otimes\mathcal T_{S,b}(v)
$$
has a simple eigenvalue 1 and all other eigenvalues strictly inside the unit circle. There are four diagonal blocks in the triangular decomposition. They are the scalar 1, two single positive-rank blocks with letter 0, and the mixed positive-rank block. Powers of each single block decay by (P1). The norm of the $k$-th power of the mixed block is at most $\sum_{|w|=k}\|B_{s,w}\|_{\rm op}\|B_{S,w}\|_{\rm op}$, exponentially small by Cauchy–Schwarz and (P1). This proves the assertion including algebraic simplicity.

One can check the ordering used in [Eqs. (11)–(17) of the original paper](https://arxiv.org/pdf/1506.05049#page=2) directly. Write $x,y$ for its two real rapidities, $t=s(s+1)$, $d_x=x^2+t+1/4$ and $\tau_s(x)=-d_x$. Identify $X$ with $(X\otimes1)|\psi_0\rangle$ via the normalized spin-$s$ singlet. Under this isometry the two auxiliary generators act by $T_aX$ and $-XT_a$. With $\mu^\pm=\mp1/2+ix$, $\lambda^\pm=\pm1/2+ix$, let $\mathscr L^{\pm b}$ be the original paired matrices divided by $\tau_s(x)$. Then
$$
 \mathscr L^{-0}=\mathscr L^{+0}=\mathcal T_{s,0}(x),\qquad
 \mathscr L^{-b}=\mathcal T_{s,b}(x),\qquad
 \mathscr L^{+b}=-\mathcal T_{s,b}(x)^\dagger\quad (b>0).         \tag{P2}
$$
In fact the vector maps multiplied by $d_x$ are
$$
 i\sum_{a,c}\epsilon_{acb}T_a X T_c-ix[T_b,X]\mp\tfrac12\{T_b,X\}
$$
in the respective $\pm$ cases. The first two terms define skew-adjoint maps and the anticommutator is self-adjoint. Thus the normalized mixed matrix of the original (16) at the arguments of (17) is
$$
           \sum_{b=0}^3\eta_b\,\mathcal T_{s,b}(x)
                    \otimes\mathcal T_{S,b}(y)^\dagger,\qquad
           (\eta_0,\eta_1,\eta_2,\eta_3)=(1,-1,-1,-1).
$$
Using the reverse order $\mathcal E_S\oplus\mathbb C1$ for the second factor makes both factors upper triangular in blocks. The same power bounds hold, since the last block estimate now contains $\|B_{S,\operatorname{rev} w}\|_{\rm op}$ and reversing all words preserves the squared sum. This proves that the unnormalized dominant eigenvalue is $\tau_s(x)\tau_S(y)$, with the rest strictly smaller in modulus. This argument concerns the spectrum and needs no Hermitian definiteness criterion. For signs we used (11)–(13) directly with the ordinary ordered cross product. For example, with those formulas the unnormalized vector block on the singlet at the plus parameters gives $2T_b$ under our identification, while the minus block gives zero. This differs from the displayed right-singlet action in (15), which we do not use.

## 2. Closing the channel and differentiating

Let $\operatorname{Tr}_A$ be the **ordinary** auxiliary trace in the periodic transfer matrix, whereas $E_A$ in (X1) remains its normalized version. Write $\{F\}=F-\omega(F)1$ for the traceless part on the physical chain, where $\omega$ is the normalized trace. Use the site order of [Eqs. (3)–(4)](https://arxiv.org/pdf/1506.05049#page=1). Put
$$
 \mathsf T_s(\lambda)=\operatorname{Tr}_A\prod_{j=1}^N(\lambda+M_j),
 \qquad P_s(u)=\operatorname{Tr}_A\prod_{j=1}^N L_j(u)
       =\left(\frac{i}{\sqrt d}\right)^N\mathsf T_s(1/2-iu),
 \quad d=u^2+t+1/4.
$$
Products run left to right with increasing site. The identity
$\mathsf T_s(\lambda)^\dagger=(-1)^N\mathsf T_s(-\bar\lambda)$
follows by taking the auxiliary transpose after reversing the order, then conjugating the transposed generators to $-T_a$ using the singlet form. Coefficients at distinct physical sites commute, as required for reversing by auxiliary transpose. Thus for $\lambda=1/2+ix$ and $u=-x$ the periodic charge of the original (7) is
$$
 \begin{aligned}
 \mathsf X_{s,N}(x)
 &=\tau_s(x)^{-N}
       \big\{\mathsf T_s(-1/2+ix)\,\partial_\lambda\mathsf T_s(\lambda)\big\}\\
 &=d^{-N}\big\{\mathsf T_s(\lambda)^\dagger
                           \partial_\lambda\mathsf T_s(\lambda)\big\}\\
 &=i\big\{P_s(u)^\dagger\partial_u P_s(u)
                      +(Nu/d)P_s(u)^\dagger P_s(u)\big\}.
 \end{aligned}                                                    \tag{P3}
$$
In particular the $\partial_\lambda$ derivative in the definition differentiates only the second factor. The extra term in the last line comes from differentiating the scalar normalization in $P_s$.

There is a sign convention worth making explicit when comparing with [the displayed derivative in Eq. (17)](https://arxiv.org/pdf/1506.05049#page=3). With ordinary polynomial derivatives in the two independent spectral parameters,
$$
 \mathsf T_s'(\lambda)^\dagger=(-1)^{N+1}\mathsf T_s'(-\bar\lambda),\qquad
 \mathsf X_{s,N}(x)^\dagger
   =-\tau_s(x)^{-N}
       \big\{\mathsf T_s(\mu_x^-)\mathsf T_s'(\lambda_x^-)\big\}.
$$
The second identity uses the commuting transfer matrices of Eq. (5), also commuting with their derivatives. Thus if the first derivative is taken with respect to the argument $\lambda_x^-$ itself, the mixed derivative for the Hilbert–Schmidt kernel requires an overall minus sign. This sign is already included if one differentiates through $\lambda_x^-=-\overline{\lambda_x^+}$ with respect to $\overline{\lambda_x^+}$. Our calculation below starts at (P3) and uses the physical adjoint in the inner product.

For a physical Pauli word $w=b_1\ldots b_N$, the coefficient in $P_s^\dagger P_s$ is exactly
$$
   \operatorname{Tr}_{\operatorname{End}(V_s)}
                (\mathcal T_{s,b_N}\cdots\mathcal T_{s,b_1}).
                                                                    \tag{P4}
$$
This is an ordinary matrix trace. Indeed, with $U=L_1\cdots L_N$, summing the auxiliary matrix elements $(U^\dagger E_{ab}U)_{ab}$ over matrix units $E_{ab}$ gives $(\operatorname{Tr}_A U)^\dagger\operatorname{Tr}_A U$. Successively expanding the local conjugations gives (P4). There is no factor of $2s+1$. Its scalar diagonal block gives the identity word, and (P1) bounds the sum of squared absolute traces of the remaining block by $C e^{-cN}$. Therefore $\|P_s^\dagger P_s-1\|_2\le C e^{-c'N}$.

For $i d P_s^\dagger\partial_u P_s$ sum over one marked site $j$, replacing its map in (P4) by the Pauli coefficients of
$$
                X\longmapsto i d L_j^\dagger X\,\partial_u L_j .
$$
Cut the cyclic matrix trace immediately before this map acts. The initial identity basis vector yields $i d L_j^\dagger\partial_u L_j=1/2+M_j$. Subsequent sites in cyclic order use the usual channel, and the final projection onto that basis vector is $E_A$. The resulting physical operator is $1/2+\sqrt t\,Z_j^{s,\mathrm{cyc}}(u)$, where the cyclic anchor starts at $j$ and has the other $N-1$ sites available in increasing cyclic order. For any traceless starting basis vector, a nonzero diagonal entry must finish at positive rank. The rank-zero component immediately after the marked map cannot contribute. For each of the four marked letters the remaining $N-1$ steps on positive ranks obey (P1), so this diagonal entry as a physical operator has normalized Hilbert–Schmidt norm at most $C e^{-c'N}$. Summing over the fixed auxiliary basis and $N$ marks keeps an exponential bound with adjusted constants. Removing the scalar and using (P3) proves
$$
 \left\|\mathsf X_{s,N}(x)
       -\frac{\sqrt t}{d_x}\sum_{j=1}^N Z_j^{s,\mathrm{cyc}}(-x)\right\|_2
                         \le C e^{-cN}.                          \tag{P5}
$$

## 3. From cyclic anchors to the thermodynamic kernel

Let $S$ be a second auxiliary spin, $t'=S(S+1)$ and $d_y'=y^2+t'+1/4$. The tail of an anchor on words with cyclic span at least $r$ has squared norm at most $C e^{-cr}$ by (P1), since it must still have positive rank after $r-1$ further sites. Each anchor has norm at most one. Two distinct cyclic anchors can have a common word only if each contains the other's starting site. The two directed distances add to $N$, so at least one span must reach $N/2$. By Cauchy–Schwarz the overlap of different anchors is exponentially small. This remains true after summing over all distinct pairs. For equal anchors the overlap differs from its infinite-interval value by an exponentially small tail. That value is the right side of (K1), by the common-anchor proof there. Combining with (P5), the periodic kernel obeys
$$
 \boxed{\displaystyle
 \frac1N\left\langle\mathsf X_{s,N}(x),\mathsf X_{S,N}(y)\right\rangle
       =\frac{\kappa_{s,S}(x-y)}{d_x d_y'}+O(e^{-cN}) .}          \tag{P6}
$$
The sign change of both rapidities leaves the even Cauchy kernel unchanged. Here $\langle F,G\rangle=\omega(F^\dagger G)$. This derives the expression reported in [Eq. (23) and supplemental Eq. (S32)](https://arxiv.org/pdf/1506.05049#page=8) for the original periodic definition and controls the full Hilbert–Schmidt norm.
