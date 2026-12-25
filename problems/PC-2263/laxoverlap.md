# Auxiliary-spin charges and a uniform overlap estimate

Our auxiliary-spin construction is closely related to the isotropic transfer-matrix charges of [Ilievski, Medenjak and Prosen, Eqs. (12)–(23)](https://arxiv.org/pdf/1506.05049#page=2). That paper reports a thermodynamic Hilbert–Schmidt kernel in Eq. (23) and [leaves its general derivation open after Eq. (S32)](https://arxiv.org/pdf/1506.05049#page=8). We need a **finite-interval** upper bound uniform in both auxiliary spins, including after projecting to odd Pauli degree. Here we derive all the required properties directly using one unitary channel. Traces on every factor are normalized.

## An open-interval identity

Let $s$ be a positive half-integer or integer and $T_a$ the spin-$s$ generators on an auxiliary space $V_s$. Put
$$
 t=s(s+1),\qquad u\in\mathbb R,\qquad d=u^2+t+1/4,\qquad
 M_i=\boldsymbol\sigma_i\cdot\mathbf T,\quad K_i=M_i+1/2,\quad
 L_i=(u+i K_i)/\sqrt d .
$$
We write $E_A$ for the normalized auxiliary trace. On $[1,N]$ define the operators
$$
 \begin{aligned}
 U&=L_1\cdots L_N,\qquad
 V_i=L_N^\dagger\cdots L_{i+1}^\dagger M_i L_{i+1}\cdots L_N,\\
 Z_i^{s,[1,N]}(u)&=E_A V_i/\sqrt t,\qquad
 Z^{s}_{[1,N]}(u)=\sum_{i=1}^N Z_i^{s,[1,N]}(u).
 \end{aligned}                                                    \tag{X1}
$$
Suppress superscripts and arguments where convenient. Each $Z_i$ is Hermitian and invariant under global spin rotations. Every Pauli word in it starts at $i$, with a nonidentity there. The same definition works on translated intervals, with zero assigned to the empty interval. The identity $M_i^2=t-M_i$ makes $L_i$ unitary. On an interval with open exchange-one Hamiltonian, $D=i[H,\cdot]$ obeys
$$
             D Z_{[1,N]}=\frac u d (Z_{[2,N]}-Z_{[1,N-1]}).       \tag{X2}
$$

Here are details of the local calculation. With $P$ the transposition on two physical spins, $h=\mathbf S_1\cdot\mathbf S_2=P/2-1/4$. We have $[M_1,M_2]=i(\boldsymbol\sigma_1\times\boldsymbol\sigma_2)\cdot\mathbf T$ and $(\boldsymbol\sigma_1\times\boldsymbol\sigma_2)P=i(\boldsymbol\sigma_1-\boldsymbol\sigma_2)$. It follows that
$$
 i[h,L_1 L_2]=\tfrac{i}{2}(L_2 L_1-L_1 L_2)P
             =\frac{L_2-L_1}{2\sqrt d}.
$$
Telescoping gives $DU=A_1U-UA_N$, with $A_i=L_i^\dagger/(2\sqrt d)$. Write a prime for $\partial_u$. Unitarity gives $i d U^\dagger U'=N/2+\sum V_i$, and differentiating the telescoped identity gives
$$
 D(U^\dagger U')=U^\dagger A_1' U-A_N'+[A_N,U^\dagger U'] .
$$
Since $A_i'=(d-2u^2)/(2d^2)+iu K_i/d^2$, the auxiliary trace yields
$$
 D Z_{[1,N]}
 =-\frac u d Z_1^{s,[1,N]}
 -\frac{i}{2d\sqrt t} E_A[M_N,\sum_i V_i].
$$
For the last term let $W$ be the sum of the untraced $V_i$ on $[1,N-1]$, so $\sum_i V_i=M_N+L_N^\dagger W L_N$. Set $M=M_N$, $K=K_N$ and $\Omega=E_A MW=E_A WM$. Since $W$ has no action on site $N$, Pauli multiplication in the physical order and cyclicity of the auxiliary coefficients give
$$
 E_A M W M=t E_A W+\Omega,\qquad
 E_A L_N^\dagger W L_N=E_A W+2\Omega/d .
$$
Indeed the first expression uses $\sum_{a,b}\sigma_N^a\sigma_N^b T_bT_a=t+M$. Also
$$
 E_A[M,L_N^\dagger W L_N]
 =E_A L_N^\dagger[M,W]L_N
 =\frac{iu}d E_A[[M,W],M]=\frac{4iu}d\Omega .
$$
The terms without $iu$ vanish since $E_A[M,W]=0$ and $K[M,W]K=-(t+1/4)[M,W]$. Substitution proves (X2).

## Moving a Pauli word through the auxiliary channel

Define the isometry in normalized Hilbert–Schmidt norms
$$
 \mathcal V(X)=L^\dagger (1\otimes X)L
   =1\otimes\mathcal T_0(X)+\sum_{b=1}^3\sigma^b\otimes \mathcal T_b(X).
$$
Here $X$ acts on $V_s$. Let $\mathcal C X=\sum_a[T_a,[T_a,X]]$, and let $\mathcal L_b X=T_b X$. Direct expansion gives
$$
 \begin{aligned}
 \mathcal T_0&=1-\mathcal C/(2d),\\
 \mathcal T_b(X)&=\frac{1}d\left(iu[X,T_b]+\tfrac12\{T_b,X\}
                         -\tfrac12[\mathcal C,\mathcal L_b]X\right),\\
 E_A\mathcal T_b(X)&=2E_A(T_bX)/d .
 \end{aligned}                                                   \tag{X3}
$$
In fact $\mathcal C X=2t X-2\sum_c T_c X T_c$, so the last term in the numerator is $i\sum_{c,e}\epsilon_{ceb} T_c X T_e$. Its auxiliary trace is $E_A(T_b X)$.

These formulas show that normalized partial trace of $Z$ onto any subinterval gives its $Z$ there. Tracing the left end removes the anchor at that end and tracing the right end uses $E_A\mathcal T_0=E_A$. In particular the two terms in (X2) cancel after both ends are traced out. Odd Pauli degree is selected by orthogonal projection. With the even part denoted by $Z^{\rm ev}$, (X2) for $Z^{\rm odd}$ has $Z^{\rm ev}$ on its right because $D$ changes parity.

For $i<j<k$ the coefficient in $Z$ of $\sigma_i^a\sigma_j^b\sigma_k^c$, with identities elsewhere, is
$$
       -\frac{2\sqrt t\, u}{3d^2}
           (1-1/d)^{k-i-2}\epsilon_{abc}.                        \tag{X4}
$$
Indeed the input is $T_a/\sqrt t$, and only the spin-one part of $\mathcal T_b(T_a)$ survives the final trace in (X3). The anticommutator has no spin-one component and the commutator with $\mathcal C$ vanishes within that block. The remaining term is $-u\epsilon_{abc} T_c/d$, with summation over $c$. Across each gap $\mathcal T_0$ multiplies this block by $1-1/d$, and $E_A(T_aT_b)=t\delta_{ab}/3$.

For example the overlap of $j_i^a=(\mathbf S_i\times\mathbf S_{i+1})^a$ with $S_{\rm tot}^a Z^{\rm odd}$ contributed by a spectator strictly to the left or right of the bond is one fourth the scalar coefficient in (X4). Coincident sites give zero, since the anticommutator of $S_i^a+S_{i+1}^a$ with this current is zero and the total spin commutes with $Z$. Summing the two geometric tails on the full line therefore gives
$$
               -\frac{\sqrt t\,u}{3d}.                             \tag{X5}
$$
This is an absolutely convergent coefficient sum for fixed $s,u$. It involves no assertion that a global spin operator has finite trace norm on the line.

## A bound uniform in length and auxiliary spins

Take $u=s$ and, for a second auxiliary spin $S\ge s$, take its spectral parameter equal to $S$. For the same site $i$ in an arbitrary common interval one has
$$
  |\langle Z_i^s,Z_i^S\rangle|\le C s/S,\qquad
  |\langle (Z_i^s)^{\rm odd},(Z_i^S)^{\rm odd}\rangle|\le C s/S .   \tag{X6}
$$
The same bound holds when the common words are restricted by their rightmost site or by any condition on their nonidentity positions. Different anchors are orthogonal.

To prove this, decompose $\operatorname{End}(V_s)=\bigoplus_{\ell=0}^{2s} V_\ell$ under conjugation by spin rotations. The physical operator space is $V_0\oplus V_1$, spanned respectively by the identity and the Pauli matrices. Fix isometric identifications with the standard representations, choosing the same physical basis in every construction. For input rank $\ell$, the component of $\mathcal V$ of physical rank $q\in\{0,1\}$ and output auxiliary rank $h$ is a scalar $a_s(\ell,q,h)$ times the standard equivariant isometry $V_\ell\to V_q\otimes V_h$ whenever this coupling is allowed. This follows from multiplicity one for two spins. Put the scalar equal to zero for forbidden channels. By isometry,
$$
       \sum_{q,h}|a_s(\ell,q,h)|^2=1 .
$$
Rank zero is absorbing, since $\mathcal V(1)=1\otimes 1$. From a positive rank the sole transition to zero is $\ell=1,q=1,h=0$. Its squared coefficient, using the unit vector $\sqrt{3/t}\,T_a$ and (X3), is
$$
               p_s=4t/(3d^2)\asymp s^{-2}.                        \tag{X7}
$$

For clarity, the initial unit vector $M_i/\sqrt t$ couples physical rank one and auxiliary rank one to a singlet. Each successive use of $\mathcal V$ retains a singlet with the auxiliary output. Taking $E_A$ at the last site selects exactly paths ending at rank zero. Once the scalar amplitudes are factored out, each such path gives a unit physical vector independent of $s$, up to harmless phases. Distinct paths give orthogonal vectors. In fact the physical ranks $q$ can be read at each site, and the total spin of the physical prefix through each site equals the corresponding auxiliary rank, by the singlet coupling. All those physical Casimirs commute for nested prefixes, and later isometries leave the earlier prefix labels intact. This proves orthogonality including for different absorption times. A restriction on nonidentity positions just retains a subset of the paths.

It follows that the absolute overlap is at most the total mass absorbed by the nonnegative matrix
$$
              R_{\ell h}=\sum_q |a_s(\ell,q,h)a_S(\ell,q,h)|
$$
from initial rank one, up to the given number of steps. We only retain common ranks. Row sums are at most one by Cauchy–Schwarz. On positive ranks the first row has sum at most $\sqrt{(1-p_s)(1-p_S)}\le 1-p_s/2$. Thus, for the submatrix $R_+$ on positive ranks, the total mass lost from a unit input bounds
$$
             \frac{p_s}2\sum_{m\ge 0}(R_+^m)_{11}\le 1 .
$$
This is simply the telescoping loss of total mass, also valid for any finite cutoff. The weight used for absorption at each such visit is $\sqrt{p_s p_S}$. Therefore the absolute overlap is at most $2\sqrt{p_S/p_s}$, proving (X6) without any assumption on a transfer-matrix spectral gap. For $s$ running over $1,2,4,\ldots,2^{m-1}$ this implies
$$
 \left\|\sum_{k=0}^{m-1} b_k (Z_i^{2^k})^{\rm odd}\right\|_2^2
                  \le C'\sum_{k=0}^{m-1}|b_k|^2                    \tag{X8}
$$
by summability of $2^{-|k-k'|}$. The estimate applies equally to the reversed chain.
