# A three-spin multiplier for the current

Take $h_r=J\sinh^2\kappa/\sinh^2(\kappa r)$ with $0<\kappa<\infty$, $\chi=1/4$, $C_{ij}=S_i\times S_j$, and $L=[H,\cdot]$ on translation sums. Thus $iL$ is the time derivative. In this calculation only, use $W(r)=\coth(\kappa r)$ for signed nonzero integers $r$ and $W(0)=0$. Throughout this argument a sum over all translates stands for a vector in the trace Hilbert space per site, with norm $\|\cdot\|$. The per-site space is defined in [the fiber construction](drude.md). The thermodynamic limit is taken before the long-time limit. Constants may depend on $\kappa,J$ and on the fixed smooth cutoff.

Choose an even $\theta\in C_c^\infty(\mathbb R)$ with $0\le\theta\le1$, equal to one on $[-1,1]$ and zero outside $(-2,2)$. Write
$$
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),&
 \Phi_R(i,j,k)&=\Phi\big((j-i)/R,(k-i)/R\big),\\
 \Psi(u,v)&=-(\partial_u+\partial_v)\Phi(u,v),&
 \Delta_{x,r}(y,z)&=\Phi_R(x+r,y,z)-\Phi_R(x,y,z).
 \end{aligned}
$$
In particular $\Phi_R$ is symmetric in all three sites. For $R\ge1$ put
$$
 T_R=\sum_{i,j,k}'\Phi_R(i,j,k)\,W(j-i)\,S_i^1S_j^2S_k^2,
 \qquad
 j^1=\sum_x\sum_{r\ge1}r h_r C_{x,x+r}^1 ,
$$
where the prime means pairwise distinct sites. The cubic operator comes from the part of the Yangian times the total second spin component involving three separate sites. The cutoff is applied symmetrically. This proposition supplies the operator identity for [the quantitative upper bound](upper.md). We prove
$$
 \boxed{\quad \|T_R\|\le C R,\qquad
             iL T_R=2\chi j^1 + U_R+E_R,\qquad
                 \|E_R\|\le C R^{-1/2}.\quad}                    \tag{T1}
$$
The error bound holds at fixed $\kappa$ with no time averaging. Write $d(l,m)=\min(|l|,|m|,|m-l|)$. The entire leading error is
$$
 \begin{aligned}
 U_R={}&\sum_x\sum_{r\ge1}\sum_{l,m\ :\ d(l,m)>4r}
       \frac{r h_r}{R}
       \bigg[
       F_{122}(l/R,m/R)\, C_{x,x+r}^1 S_{x+l}^2 S_{x+m}^2\\
 &\hspace{49mm}
       +F_{212}(l/R,m/R)\, C_{x,x+r}^2 S_{x+l}^1 S_{x+m}^2
       \bigg],\\
 F_{122}(u,v)={}&\operatorname{sgn}(u)\,\Psi(u,v),\\
 F_{212}(u,v)={}&\big[\operatorname{sgn}(v-u)-\operatorname{sgn}(u)\big]\Psi(u,v).
 \end{aligned}                                                   \tag{T2}
$$
Both functions are supported in $1\le\max(|u|,|v|,|v-u|)\le2$ and are restrictions of fixed smooth functions on each of the six open ordering regions determined by $0,u,v$. In (T2) all four sites are distinct.

We use a simple norm bound. For sums over distinct sites of fixed spin components, the squared norm per site is bounded by a constant times the sum of the squared coefficients with one position anchored. Indeed the centered products are multiples of orthonormal Pauli words, and each support and labeling can arise from at most a fixed permutation multiplicity. This also applies to the bounded number of terms in a cross product. It yields the claimed bound for $T_R$ from $O(R^2)$ triples per anchor. Below, the same bound is always applied after any coefficients with a free, unobserved site have been summed. In particular the two-site terms require separate treatment.

## 1. The two-site terms

A bond acting on two occupied sites of a triple can reduce it to two sites. Using the spin-half anticommutator $\{S^a,S^b\}=2\chi\delta_{ab}$ gives
$$
 i[S_i\cdot S_j,S_i^1 S_j^2]=\chi(S_i^3-S_j^3),
 \qquad i[S_j\cdot S_k,S_j^2 S_k^2]=0 .
$$
Thus the total from such bonds is
$$
 \chi\sum_{i,j,k}' h_{|j-i|}\Phi_R(i,j,k)
              \big[W(j-i)+W(k-i)\big]\, (S_i^3-S_j^3)S_k^2 ,
$$
where symmetry combines the two possible partners of $i$. For $x\ne0$ the coefficient of $S_i^3 S_{i+x}^2$ is consequently
$$
 b_R(x)=\chi\sum_{r\ne0,x} h_{|r|}\Phi_R(i,i+r,i+x)
                \big[2W(r)+W(x)-W(x-r)\big].
$$
Replacing $\Phi_R(i,i+r,i+x)$ by $\Phi_R(i,i,i+x)$ changes this coefficient by $O(1/R)$, since the bracket is bounded and $\sum |r|h_{|r|}<\infty$. Both expressions vanish for $|x|>2R$. Hence the norm error is $O(R^{-1/2})$.

For the unweighted sum use the addition formulas
$$
 h_{|r|}\big[W(x)-W(x-r)\big]=-h_{|x|}\big[W(r)+W(x-r)\big].
$$
The sum of $W(r)+W(x-r)$ over $r\ne0,x$ is $2x-2W(x)$. Indeed the summand decays exponentially at both ends. Over all integers the sign parts sum to $2x$, and the two absolutely summable odd remainders sum to zero. Removing $r=0,x$ gives the claim. The sum of $2h_{|r|}W(r)$ over $r\ne0,x$ is $-2h_{|x|}W(x)$. Thus the replacement above yields $-2\chi x h_{|x|}\Phi_R(i,i,i+x)$. The cutoff may be dropped at exponentially small norm cost since it is one for $|x|\le R$. Combining $x>0$ and $x<0$ gives exactly $2\chi j^1$.

## 2. The four-site terms

The remaining bonds meet exactly one site of the triple. In the following sums all displayed physical sites are distinct.

First let the bond act on the last spin $S_k^2$. For a bond $(x,x+r)$ write the other sites as $y=i,z=j$. Combining $k=x$ and $k=x+r$ gives
$$
   \sum_{x\in\mathbb Z,r>0,y,z}^{*} h_r W(z-y)\Delta_{x,r}(y,z)
                      C_{x,x+r}^2 S_y^1 S_z^2 .                 \tag{T3}
$$
In starred sums $x$ ranges over the whole chain, $r$ over positive bond lengths and $x,x+r,y,z$ are distinct. In particular $|\Delta_{x,r}|\le Cr/R$.

For bonds acting on one of $i,j$ group those two sites as $i<j$, replacing $W(j-i)S_i^1 S_j^2$ summed over both orders by $W(j-i) C_{ij}^3$. Keep the spectator $k$ fixed. For three ordered sites $u<v<w$ different from $k$, let $a=v-u$, $b=w-v$ and denote $\Phi_R(i,j,k)$ by $\phi_{ij}$. The coefficients of
$$
   (C_{uv}\times S_w)^3 S_k^2,\qquad
   (C_{vw}\times S_u)^3 S_k^2,\qquad
   (C_{wu}\times S_v)^3 S_k^2
$$
are respectively
$$
 \begin{aligned}
       &h_a\big(W(b)\phi_{vw}-W(a+b)\phi_{uw}\big),\\
       &h_b\big(W(a)\phi_{uv}-W(a+b)\phi_{uw}\big),\\
       &h_{a+b}\big(W(a)\phi_{uv}+W(b)\phi_{vw}\big).
 \end{aligned}
$$
These signs follow from $i[S_i\cdot S_j,S_i]=-C_{ij}$ and the opposite sign for $S_j$. If all three cutoff values are set equal to $\phi_{uw}$, the three coefficients coincide by
$$
 h_a(W(b)-W(a+b))=h_b(W(a)-W(a+b))=h_{a+b}(W(a)+W(b)).
$$
The three spin products sum to zero by the vector triple product identity, so this common-cutoff term can be subtracted. With $\Delta_1=\phi_{vw}-\phi_{uw}$ and $\Delta_2=\phi_{uv}-\phi_{uw}$ the coefficients become
$$
      h_a W(b)\Delta_1,\qquad h_b W(a)\Delta_2,\qquad
      h_{a+b}\big[W(a)\Delta_2+W(b)\Delta_1\big] .
$$

The last term can be discarded at norm cost $O(R^{-1/2})$. Indeed $|\Delta_1|\le Ca/R$ and $|\Delta_2|\le Cb/R$, and for each $a,b$ at most $O(R)$ values of $k-u$ contribute. Thus its norm squared is bounded by
$C R^{-1}\sum_{a,b\ge1}(a+b)^2 h_{a+b}^2$.
In the first two terms replace $W(b),W(a)$ by one at the same cost, using
$\sum_{a,b\ge1}a^2 h_a^2 |W(b)-1|^2<\infty$ and its counterpart. In (T3) replace $W(z-y)$ by $\operatorname{sgn}(z-y)$ with norm error $O(R^{-1/2})$. For given $r$ and $z-y$ only $O(R)$ choices of $y-x$ contribute, and $W(n)-\operatorname{sgn}(n)$ decays exponentially.

In the first remaining triple product put $x=u$, $r=a$, $y=w$, $z=k$. In the second put $x=v$, $r=b$, $y=u$, $z=k$. Then $\Delta_1=\Delta_{x,r}(y,z)$ in the first and $\Delta_2=-\Delta_{x,r}(y,z)$ in the second. Together they give
$$
 \sum_{\substack{x\in\mathbb Z,r>0,y,z\\y\notin[x,x+r]}}^{*}
   h_r\operatorname{sgn}(y-x)\Delta_{x,r}(y,z)
                    (C_{x,x+r}\times S_y)^3 S_z^2 .             \tag{T4}
$$

## 3. Separation and smooth coefficients

In (T3) after the sign replacement and in (T4), put $l=y-x$ and $m=z-x$. Discard terms with $d(l,m)\le 4r$. For each $r$ the support in $(l,m)$ is contained in two squares of side $4R$ centered at $(0,0)$ and $(r,r)$, respectively. Its intersection with any of the three strips of width $O(r)$ contains $O(rR)$ lattice points for $R,r\ge1$. Thus the discarded norm squared is at most
$$
                 C R^{-1}\sum_{r\ge1} r^3 h_r^2 .
$$
On the remaining terms the restriction $y\notin[x,x+r]$ is automatic. Replace
$$
 \Delta_{x,r}(y,z)=\frac rR\,\Psi(l/R,m/R)+O(r^2/R^2)
$$
by its leading term. For each $r$ the difference is supported in the same two squares and costs at most $C R^{-2}\sum_{r\ge1}r^4 h_r^2$ in squared norm. Finally expand $(C_{x,x+r}\times S_y)^3=C_{x,x+r}^1 S_y^2-C_{x,x+r}^2 S_y^1$. Adding (T3) yields exactly (T2). This proves (T1).
