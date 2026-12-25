# Sum rules for the contact spectrum

Use the open spin-half chain and the conventions of [the contact calculation](baths.md). Write $Q=\sum_{i<j}\mathbf S_i\times\mathbf S_j$, $s=\mathbf S_1-\mathbf S_N$, $P=\sum_i\mathbf S_i$. Vector formulas hold componentwise. Pairings, norms and the variational constraint always refer to one fixed spin component $a$. In particular $Y_0=8 Q^a$ and $DQ=s/2$, with $D=i[H,\cdot]$. Keep $g=B_1+B_N$, $\chi=1/4$. Define
$$
 m_p=\sum_{\kappa_i>0}w_i\kappa_i^p
$$
for the spectrum in (B6). For $N\ge3$ we obtain the exact identities and bounds
$$
 \boxed{\begin{aligned}
 m_0&=16(N-2),\\
 m_1&=\begin{cases}2&N=3,\\8(N-3)&N\ge4,\end{cases}\\
 m_{-1}&=64(N-1)(N-2),\\
 256(N-1)^2(N-2)&\le m_{-2}\le128(N-1)(N-2)(7N-17).
 \end{aligned}}                                                  \tag{W1}
$$
For $N=2$ all weights vanish. The weak-contact derivative is $F_N'(0+)=-m_{-1}$ in the variable $x=\Gamma^2$. In particular, the exact slope scales as $N^2$. These results need no assumption about degeneracies of the Hamiltonian.

## 1. Working on the quotient

Use the homogeneous space
$$
 \mathcal U=\{Z\ \text{traceless even}: DZ\in\operatorname{ran}g,\ 
                              \langle Z,j_1\rangle=0\}.
$$
Here even refers to the number of nonidentity factors. Put $\mathcal N=\mathcal U\cap\ker g$, and on $\mathcal U$ use the bilinear forms
$$
 A(Z,Z')=\langle Z,gZ'\rangle,\qquad
 K(Z,Z')=\langle DZ,g^+DZ'\rangle .
$$
Select in each coset modulo $\mathcal N$ the representative minimizing $K(Z,Z)$. It is unique, since $K$ is positive definite on $\mathcal N$ by the scalar-kernel argument in the contact calculation. The representatives form the linear space $\mathcal U_*$ defined by $K(Z,\mathcal N)=0$. On this space $A$ is positive definite. Use an $A$-orthonormal basis $E_i$ diagonalizing $K$ with eigenvalues $\kappa_i\ge0$. Put $v_i=A(Y_0,E_i)$. As in (B6), $w_i=v_i^2$ for $\kappa_i>0$, and $\sum_i v_i^2=16(N-2)$ including zero modes.

For a vector $X$ transforming as a spin under $P$, define
$$
 (\mathcal C X)^a=\tfrac12\sum_{bc}\epsilon_{abc}\{X^b,P^c\}
                 =(X\times P)^a-i X^a .
$$
The second equality follows from the rotation commutator. Since $DP=0$, $\mathcal C$ commutes with $D$. Counting both endpoints of an ordered pair separately gives
$$
 gQ=\mathbf S_1\times P+P\times\mathbf S_N-i(\mathbf S_1+\mathbf S_N)
    =\mathcal C s .
$$
In particular, for $A_1=16(\mathcal C Q)^a$ one has
$$
                           DA_1=gY_0 .                           \tag{W2}
$$
Consequently $v_i=-\langle A_1,DE_i\rangle$ vanishes whenever $\kappa_i=0$. This proves $m_0$ with no missing weight.

## 2. The first positive moment

Let $Y_\infty$ be the trial of (B9). Its difference from $Y_0$ lies in $\mathcal U$ and has quotient coordinates $-v_i$ since $Y_\infty$ minimizes $A$ on the affine space. We claim that $Y_\infty-Y_0$ already belongs to $\mathcal U_*$. It then follows that
$$
 m_1=K(Y_\infty-Y_0,Y_\infty-Y_0)=C(Y_\infty),
$$
as evaluated in (B9).

For the claim take $Z\in\mathcal N$. It acts only on the interior $[2,N-1]$. Write $D_I$ for the interior derivation and $D_l,D_r$ for the single-bond derivations at the left and right ends. Then $D_I Z=0$ by the constraint on $DZ$, which contains only $D_l Z+D_r Z$, with $g=1$ on each term. Also $\langle DZ,s^a\rangle=0$ by the zero-flux constraints. Thus it suffices to prove $\langle DZ,DY_\infty\rangle=0$. For $N=3$ there are no traceless even words on the one interior site. Take $N\ge4$ below.

For $Q_I$ the interior ordered charge we have
$$
 \langle DZ,D Q_I^a\rangle
        =\tfrac12\langle Z,(B_2+B_{N-1})Q_I^a\rangle=0 .
$$
Indeed the two distinct ends give orthogonal terms. For the left end $D_l Z=\sum_b S_1^b\,i[S_2^b,Z]$, and the analogous formula holds for $Q_I^a$. Contracting site 1 gives $\chi\sum_b[S_2^b,[S_2^b,\cdot]]=2\chi B_2$, by the Pauli algebra. The right end works in the same way. The last equality follows from (W2) on the interior and $D_I Z=0$.

Finally
$$
 Dj_1=\tfrac12(S_1^a-S_2^a)+(\mathbf j_2\times\mathbf S_1)^a .
$$
The one-spin terms are orthogonal to $DZ$, since $D_l Z$ has a nonidentity letter at both 1 and 2. The triple pairs only with $D_l Z$, giving
$$
 \langle D_l Z,(\mathbf j_2\times\mathbf S_1)^a\rangle
  =-\chi\left\langle Z,\sum_{bc}\epsilon_{abc} i[S_2^c,j_2^b]\right\rangle
  =-\chi\langle Z,j_2\rangle=0 .
$$
The contraction uses $\mathbf j_2=\mathbf S_2\times\mathbf S_3$. The last zero follows also from $j_2=-D_I S_2^a$. Reflection gives the corresponding result for $j_{N-1}$. This proves the claim.

## 3. The inverse moment from a four-site identity

For three ordered sites $i<j<k$ write
$$
 X_{ijk}=(\mathbf S_i\times\mathbf S_j)\times\mathbf S_k,\quad
 Y_{ijk}=(\mathbf S_j\times\mathbf S_k)\times\mathbf S_i,\quad
 L_{ijk}=X_{ijk}+Y_{ijk}
 =\mathbf S_k(\mathbf S_i\cdot\mathbf S_j)-\mathbf S_i(\mathbf S_j\cdot\mathbf S_k).
$$
Expanding the anticommutator in $A_1$ gives
$$
 A_1=8\sum_{i<j}(S_j^a-S_i^a)+A_3,\qquad
 A_3=32\sum_{i<j<k}L_{ijk}^a .                                   \tag{W3}
$$
A repeated site contributes using $\{S^b,S^c\}/2=\chi\delta_{bc}$. For three distinct sites the three choices of the original pair give $2L_{ijk}$. The single-spin part of $A_1$ after applying $g$ is $-8(N-1)s^a$. Since $DZ$ is supported on words touching an end and has zero endpoint spin overlaps for $Z\in\mathcal U$,
$$
             A(Y_0,Z)=-\langle A_3,DZ\rangle .                   \tag{W4}
$$

For $i<j<k<l$ put $\mathbf C_{ij}=\mathbf S_i\times\mathbf S_j$ and
$$
 T_{ijkl}=-\mathbf C_{ik}(\mathbf S_j\cdot\mathbf S_l)
          -\mathbf C_{il}(\mathbf S_j\cdot\mathbf S_k)
          -\mathbf C_{jl}(\mathbf S_i\cdot\mathbf S_k).
$$
The needed homogeneous vector is
$$
 Z_1=128\left[\sum_{i<j<k<l} T_{ijkl}^a
            -2\chi\sum_{i<j}(j-i-1)C_{ij}^a\right].
$$
It is orthogonal to every nearest-neighbor current. We will verify
$$
                         DZ_1=gA_3 .                              \tag{W5}
$$

For clarity let $A_b^{\rm fuse}$ contract the $b$-th and $(b+1)$-st ordered tensor indices $p,q$ using $\epsilon_{cpq}$, replacing both by the new index $c$. The action of a bond with both letters present is $\chi$ times this contraction, with the letter at the left site minus the letter at the right. On $T$ the three contractions are respectively
$$
                    L,\qquad Y-X,\qquad -L.
$$
These follow by inserting the coefficient
$-\epsilon_{a p r}\delta_{q s}-\epsilon_{a p s}\delta_{q r}-\epsilon_{a q s}\delta_{p r}$
and contracting each successive pair using $\sum_b\epsilon_{bij}\epsilon_{bkl}=\delta_{ik}\delta_{jl}-\delta_{il}\delta_{jk}$. When summing the uniform four-site tensor, every bond with just one letter present cancels against the choice of that letter on the other side of the same bond. For an output triple $i<j<k$, the first fusion has signed multiplicity $\mathbf1_{j>i+1}-\mathbf1_{i>1}$, the second $\mathbf1_{k>j+1}-\mathbf1_{j>i+1}$, the third $\mathbf1_{k<N}-\mathbf1_{k>j+1}$. Thus
$$
 D\sum_{i<j<k<l} T_{ijkl}
 =\chi\sum_{i<j<k}
 \big[(\mathbf1_{i=1}+\mathbf1_{k=N})L_{ijk}
    -2\mathbf1_{j=i+1} X_{ijk}-2\mathbf1_{k=j+1} Y_{ijk}\big].
$$
In $D\sum_{i<j}(j-i-1)\mathbf C_{ij}$ the bond with two occupied sites has zero weight. The other bonds give exactly
$-\sum_{i<j<k}(\mathbf1_{j=i+1}X_{ijk}+\mathbf1_{k=j+1}Y_{ijk})$
by taking differences of the separation weight. This proves (W5), including the case of consecutive triples. In particular $Z_1\in\mathcal U$.

By (W4)–(W5) one has
$$
 K(Z_1,Z)=\langle A_3,DZ\rangle=-A(Y_0,Z)
                                    \qquad (Z\in\mathcal U).
$$
Taking $Z\in\mathcal N$ shows $Z_1\in\mathcal U_*$. Its coordinates on the positive modes are $-v_i/\kappa_i$. Consequently
$$
 m_{-1}=K(Z_1,Z_1)=\langle A_3,gA_3\rangle .
$$
For each triple $L^a$ contains four mutually orthogonal words with coefficients of modulus one, each of squared norm $\chi^3$. Distinct triples are orthogonal. Counting endpoint hits with multiplicity gives $2\binom{N-1}2$ triples, each contributing $32^2\cdot4\chi^3=64$. This proves the exact inverse moment in (W1).

## 4. Second inverse moment and a band of forced weight

In the metric $A$ let $\Pi_0$ be the projection onto the zero modes in $\mathcal U_*$. Then
$$
 m_{-2}=A(Z_1,Z_1)-A(\Pi_0 Z_1,\Pi_0 Z_1).
 \tag{W6}
$$
The second term is retained because the equation for $Z_1$ specifies only its positive-mode coordinates. For example, if the open Hamiltonian has simple spectrum in each fixed magnetization sector, this term vanishes. Take $a=3$ by rotation. The operator $gZ_1$ preserves magnetization and is odd under spatial reflection, since each of $T$ and $\mathbf C$ changes sign on reversing the site order. Under the stated simplicity assumption each joint energy-magnetization eigenvector is a reflection eigenvector, so all diagonal entries vanish. It follows that $gZ_1$ is orthogonal to every operator commuting with $H$. We do not need this spectral assumption.

For a four-site support the squared norm of $T^a$ is $26\chi^4$. Indeed the three terms have six nonzero unit coefficients each, the first and second share two with the same sign, as do the second and third, and the first and third have disjoint coefficient supports. To see the latter, $q=s$ and $p=r$ from the two Kronecker symbols would force a zero Levi-Civita coefficient. Thus
$$
 \begin{aligned}
 A(Z_1,Z_1)
 &=128^2\cdot26\chi^4\,2\binom{N-1}3
     +64^2\cdot\tfrac18\,2\sum_{d=1}^{N-1}(d-1)^2\\
 &=128(N-1)(N-2)(7N-17).
 \end{aligned}
$$
This proves the upper bound in (W1). The lower bound is $m_{-1}^2/m_0$ by Cauchy–Schwarz.

Normalize the weights $w_i$ by $m_0$, and denote expectation and probability under these normalized weights by $\mathbb E$ and $\Pr$. The variable $X=1/[4(N-1)\kappa_i]$ satisfies
$$
 \mathbb E X=1,\qquad \mathbb E X^2\le K_N=
                  \frac{7N-17}{2(N-1)}<7/2 .
$$
For $0<\theta<1<L$,
$$
 \Pr\left\{\frac1{4(N-1)L}\le\kappa_i
                \le\frac1{4(N-1)\theta}\right\}
       \ge \frac{(1-\theta)^2}{K_N}-\frac{K_N}{L^2}.
 \tag{W7}
$$
Indeed $\mathbb E[X\mathbf1_{X\ge\theta}]\ge1-\theta$, so Cauchy–Schwarz bounds this event's probability from below, and $\Pr(X>L)\le K_N/L^2$. In particular for every $\epsilon>0$ some $0<c<C$ independent of $N$ put at least a fraction $2/7-\epsilon$ of the spectral weight in $[c/N,C/N]$. This band alone contributes only order one to the fixed-rate sum in (B7).

## 5. The weak-contact window

Let $a_*=4(N-1)x$ with $x=\Gamma^2$. The normalized transform satisfies
$$
 \frac1{1+a_*}\ \le\ \frac{F_N(x)-16}{16(N-2)}
  =\mathbb E\frac1{1+a_*X}
  \ \le\ 1-\frac{a_*}{1+K_Na_*}.
 \tag{W8}
$$
The lower bound is Jensen's inequality. For the upper one use
$\mathbb E[X/(1+a_*X)]\ge(\mathbb E X)^2/\mathbb E[X(1+a_*X)]$
and subtract $a_*$ times this quantity from one. The identity
$1/(1+y)=1-y+y^2/(1+y)$ also gives a uniform remainder estimate
$$
 0\le F_N(x)-16(N-1)+64(N-1)(N-2)x
            \le128(N-1)(N-2)(7N-17)x^2.
 \tag{W9}
$$
Thus for $N\Gamma^2\to0$, the steady current derivative of (B2) obeys
$$
 j=\frac{\Gamma}{4}
 \left[1-2(N-1)\Gamma^2+
       4(N-1)(3N-5)\Gamma^4+O((N\Gamma^2)^3)\right].
$$
The error is uniform by (B3) and (W9). For fixed $N$ the positive moment in (W1) gives the opposite expansion
$F_N(x)=16+m_1/x+O_N(x^{-2})$ as $x\to\infty$.

## 6. The second positive moment and the strong-contact band

The four-site identity on the *interior* chain yields another exact moment,
$$
 m_2=\begin{cases}
 0 & N=2,\\
 1/4 & N=3,\\
 13/2 & N=4,\\
 8(N-3)^2-4(N-3)+2 & N\ge5 .
 \end{cases}                                                     \tag{W10}
$$
In addition $m_3\le (28+o(1))N^3$. The details below account for both the projection in the variational principle and the overlap of the two ends at small sizes.

### A representative for the second moment

Take $N\ge4$, $I=[2,N-1]$. The subscript $I$ on a construction means to perform it on this shorter chain, including the corresponding $g_I=B_2+B_{N-1}$. Write $E$ for partial trace over sites $1,N$ with identities restored. Let
$$
 U=Y_\infty-Y_0,\qquad u=DU,\qquad
 W=\tfrac12 A_{1,I}+2s_I^a,\qquad H_b=D(u+W).
$$
Here $H_b$ is an operator in the trial calculation. In particular it is distinct from the Hamiltonian. We have $gu=u$ and $E H_b=0$. To check the latter, apply the interior pairings of Section 2 with an arbitrary interior operator. The incoming boundary-crossing terms of $u$ are $8(D_l+D_r)Q_I^a$ plus the two triples $8(\mathbf j_2\times\mathbf S_1)^a$ and $8(\mathbf j_{N-2}\times\mathbf S_N)^a$. These are all of $u$ by (B9) and reflection. Thus
$$
 E D u=-4g_I Q_I^a+2(j_2+j_{N-2})=-D_I W ,
$$
using (W2). For $Z\in\mathcal U$, $W$ pairs to zero with $DZ$, so
$$
              K(U,Z)=-\langle H_b,Z\rangle .
$$
Let $R$ be $-g^+H_b$ with its orthogonal projections onto $j_1,j_{N-1}$ removed. This preserves the pairing $A(R,Z)=K(U,Z)$ for all $Z\in\mathcal U$. If $R$ admits an interior correction $R_I$ such that $R+R_I\in\mathcal U$, then
$$
                           m_2=A(R,R).                           \tag{W11}
$$
Indeed the quotient coordinates of $U$ are $-v_i$. Those of $R+R_I$ are consequently $-\kappa_i v_i$.

### Checking the correction and computing the cost

Here are explicit terms for verifying (W11). The single-site part of $W$ gives just the removable or interior terms under $D$. For $N\ge5$, write $H_b$ after dropping its end-current components as a sum of terms touching the left end only, the negative spatial reflections of those terms, and one term touching both ends. The left two-spin part is
$$
                         4\sum_{k=3}^{N-1} C_{1k}^a .
$$
For a four-site support $1,2,j,k$ with $3\le j<k\le N-1$, abbreviate the four spins in order by $a_1,a_2,a_3,a_4$ and put $b=a_1\times a_2$, $c=a_3\times a_4$. Define
$$
\begin{aligned}
 M&=2[a_4(b\cdot a_3)-b(a_3\cdot a_4)],\\
 L'&=[(a_2\times a_3)\times a_1]\times a_4,\\
 P'&=b\times c+a_1(a_2\cdot c)-c(a_1\cdot a_2).
\end{aligned}
$$
The term there is
$$
             8\left[M+\mathbf1_{j=3} L'
                         +\mathbf1_{j=3,k=4}P'\right]^a .
$$
The term hitting both ends is $-16(\mathbf j_1\times\mathbf j_{N-1})^a$.

To derive the list, $D_l W$ on its degree-three input gives $8M$ since $D_l\mathbf S_2=\mathbf j_1$. For $Du$ the left input divided by 8 is
$L_{123}+\mathbf j_1\times\sum_{k=4}^{N-1}\mathbf S_k$.
The internal bonds in the derivative of $L_{123}$ give
$\chi(2\mathbf C_{13}-\mathbf j_1-\mathbf j_2)$.
Its final bond to the next site supplies $a_1(a_2\cdot c)-c(a_1\cdot a_2)$ on $1,2,3,4$. In the other summand apply the formula for $D\mathbf j_1$ in Section 2 and the continuity relation on $[4,N-1]$. These give the remaining pair terms, $L'$, $b\times c$ on $1,2,3,4$, and $-\mathbf j_1\times\mathbf j_{N-1}$. The two ends contribute equally to this last term.

We next use this list to remove the interior obstruction. The two-site terms in $R$ give zero under $ED$ since site 2 is absent on the left, and the term hitting both ends gives zero as well. For the displayed four-site terms use
$$
 \begin{aligned}
 E D_l M&=-L_{2jk},\\
 E D_l L'&=\chi\,\mathbf j_2\times\mathbf S_k
                                        &&(j=3),\\
 E D_l P'&=\chi\,\mathbf j_3\times\mathbf S_2
                                        &&(j=3,\ k=4).
 \end{aligned}
$$
The first uses $E D_l\mathbf j_1=-\mathbf S_2/2$. The second uses the same contraction as for the triple in Section 2. In the third the first term contributes $\tfrac12\mathbf j_3\times\mathbf S_2$, the second $-\chi\,\mathbf j_3\times\mathbf S_2$ and the third zero. Remembering the minus in $R$ and summing both ends gives
$$
 E D R=\tfrac14 g_I A_{3,I}-\tfrac14 u_I+2D_I C_{2,N-1}^a,
 \qquad u_I=D_I U_I .
$$
Indeed the extra spectator at the opposite interior endpoint gives
$-2(\mathbf j_2\times\mathbf S_{N-1}+\mathbf j_{N-2}\times\mathbf S_2)^a
 =2D_I C_{2,N-1}^a$. When $N=5$ the two interior triples coincide. Each end gives the full triple sum there, and $2D_I C_{2,4}^a=-u_I/4$, giving the same formula. By (W5) on the interior, the required correction is
$$
               R_I=-Z_{1,I}/4+U_I/4-2C_{2,N-1}^a .              \tag{W12}
$$
It satisfies $E D(R+R_I)=0$, and the end-current constraint was imposed already. Thus (W11) applies.

The Gram matrix for the selected components of $8(M,L',P')$ is
$$
 \begin{pmatrix}
 8&-1&-1\\ -1&2&-1/2\\ -1&-1/2&2
 \end{pmatrix}.
$$
For an elementary way to evaluate this and the small-size contractions below, substitute all $3^4$ choices of unit Cartesian vectors into the four slots and sum the products of the two selected components, multiplying by $8^2\chi^4=1/4$ before including any factor 8 in the vectors. This is the orthogonality formula for distinct sites. Thus the cost per left four-site support is 8 except for $j=3,k=4$ where it is 7. The two ends together cost $2(8\binom{N-3}2-1)$ on these supports. The two-site terms add $4(N-3)$, and the term touching both ends adds $4$ after division of its squared norm by $g=2$. This proves (W10) for $N\ge5$.

For $N=4$ the two-site list still applies, and the only four-site term before applying $-g^+$ is
$8[a_1(a_2\cdot c)-c(a_1\cdot a_2)+a_4(b\cdot a_3)-b(a_3\cdot a_4)]^a$.
Its squared norm is 5, so the cost is $4+5/2$. Here $E D R=0$ directly. For $N=3$, $U=-8C_{13}^a$, $u=8L_{123}^a$ and $g u=2u$. Thus the representative is obtained from $-g^+ D(u/2)$ by removing the two end currents, giving $R=-C_{13}^a$. It is feasible in the homogeneous space and costs $1/4$.

### Strong-contact consequences

The quotient norm of the representative under $K$ is $m_3$, so
$$
                       m_3\le K(R+R_I,R+R_I).
$$
The norm of $R$ is $O(N)$ by (W10)–(W11). The derivation on words of degree at most four has bounded norm independent of $N$, since each word has boundedly many incident bonds and the adjoint has the same bounded multiplicity on the output degrees. Thus $DR$ costs $O(N)$ in norm. The $U_I$ and $C_{2,N-1}^a$ terms in (W12) cost at most this much too. Also $\|D_I Z_{1,I}\|_2=O(N)$ by (W5) and (W1). Only the two crossing bonds acting on $Z_{1,I}/4$ remain. Their squared norm is $A_I(Z_{1,I},Z_{1,I})/32$ by the partial-trace calculation of Section 2. Using $g^+\le1$ and the explicit norm in Section 4 proves
$$
                          m_3\le (28+o(1))N^3 .
$$

In particular, under the probability weights $\kappa_iw_i/m_1$, the variable $\kappa_i/N$ has mean tending to one and second moment bounded by $7/2+o(1)$. The proof of (W7) gives, for every $\epsilon>0$ and all sufficiently large $N$, at least a fraction $2/7-\epsilon$ of this **reweighted** mass at $cN\le\kappa_i\le CN$ for suitable fixed $c,C>0$. The original weights of that band sum to order one. Also $0\le16+m_1/x-F_N(x)\le m_2/x^2$, a uniform strong-contact expansion. These two endpoint bands leave the intermediate scales in the fixed-rate criterion (B7) undetermined.
