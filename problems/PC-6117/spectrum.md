# Two relaxation regimes with an exact reduction of the generator

Take continuous time at **rate one per available undirected flip**, so the positive operator is the combinatorial Laplacian. Its equilibrium law on a connected move graph is uniform. It is also the sum over unordered adjacent pairs of $(|x\rangle-|y\rangle)(\langle x|-\langle y|)$ in the dimer basis. A normalization by total proposal rate would change the time scale.

For the diamond family of [D3](diamonds.md) use fixed integers $d\ge3$ and $k\ge12$ and let $m$ grow. We prove
$$
\begin{array}{c|cc}
 &\text{diameter}&\text{spectral gap}\\ \hline
 12\le k<6d &\Theta(m^2)&\Theta(m^{-2})\\
 k\ge6d &\Theta(m)&\Theta(1).
\end{array} \tag{8}
$$
Constants can depend on $d,k$. The transition occurs when a complete layer can be flipped. The proof gives lower bounds on the gaps as well as variational upper bounds.

## S1. An exact block decomposition for any diamond graph

Write $L$ for the positive generator on core matchings with each alternating cycle $C$ of length at most $\lfloor k/3\rfloor$ given rate $2^{|C|/2}$. There are this many choices of entering labels. The projected walk has exactly this generator by D1. Use signs for the labels. For an edge set $S$ contained in some matching, consider functions
$$
 {\bf1}_{S\subset M}\,g(M)\prod_{e\in S}\sigma_e .
$$
These spaces for distinct $S$ are orthogonal and complete by the Fourier basis on each cube of signs. For $k\ge4$ the positive labeled generator on this space is
$$
 2|S|\,I+ L[\{M:S\subset M\}], \tag{9}
$$
where brackets mean a principal submatrix **retaining the original diagonal**. Label flips give the scalar. A projected jump preserving $S$ preserves all its signs. A jump removing any of $S$ sees zero at the destination, and a jump into the set from outside averages to zero by at least one fresh sign. This proves (9). In particular, if the core walk is connected and nontrivial, the labeled gap lies between $\min(2,{\rm gap}(L))$ and ${\rm gap}(L)$. For a uniform upper bound in the family, use the sign on an edge present with probability at least $1/4$, extended by zero. Such an edge exists at a given core vertex by its degree bound. The variance is at least $1/4$, and only boundedly many moves of bounded rate can affect it for fixed $k$.

It remains to study the core. All face rates are at least one, while every available rate is bounded in terms of $k$.

## S2. The short-cycle obstruction

Use the volume $V(M)=\sum_f h_{M,N}(f)$ with a fixed reference and exterior root. A simple cycle shorter than $2d$ encloses only $O_d(1)$ faces. If it avoids added rungs, its winding about the inner disk is zero since a nonzero winding would require at least $2d$ angular edges. It lies in a bounded number of bands, and both deeper and more exterior faces lie outside it, apart from possible faces in those bands. If it uses a rung it stays within bounded distance of the inner end. Thus each move changes $V$ by a bounded amount and the total rate is $O_{d,k}(m)$ by the degree bound. The extremal pair in D3 gives the quadratic diameter lower bound. The face geodesic and label adjustment give the matching upper bound.

For the variance, represent a matching as $m$ rows. A cut state $X_i$ is the subset of angular positions occupied by radial dimers from layer $i$ to $i+1$, with $X_0=X_m=\varnothing$. A row records two consecutive cuts and a matching of the remaining ring sites, also allowing ladder rungs in the last row. Ordinary row multiplicities define the symmetric transfer matrix $T(X,Y)$, zero for overlapping cuts. Restrict to the component of $\varnothing$ under positive entries. Every occurring cut belongs to it, and $T$ is primitive there by its loop at the empty cut. The end weight $b(X)$ counting last-row choices has $b(\varnothing)>0$.

For any ordinary layer $i$, the stationary probability that both cuts are empty is
$$
 \frac{(T^{i-1})_{\varnothing,\varnothing}\,2\,
 (T^{m-1-i} b)_{\varnothing}}{(T^{m-1} b)_{\varnothing}} .
$$
This is bounded below in the middle third uniformly as $m$ grows, by the finite primitive matrix theorem. Conditional on the cuts, the rows are independent. Each such empty-to-empty row has a fair ring choice and switching it changes volume by the number of enclosed faces, of order $m$ in the middle third. Volume is linear in the occupations up to a constant by (3). Hence its variance is at least a constant times $m^3$ by conditional variance. The Dirichlet quotient proves the upper bound $O(m^{-2})$ for the gap below the winding threshold.

## S3. A reference heat bath

For a large constant $B$, give rate one to resampling all rows in each intersection of $[1,m]$ with a length-$B$ integer interval meeting it, counting multiplicities. Keep the exterior data and boundary cuts fixed. This uniform conditional heat bath has gap bounded below independently of $m$.

Here are details. Take $r$ with $T^r$ strictly positive on the chosen component. Measure distance by the number of rows whose full records differ. Couple the same block updates. If the exterior cuts agree, draw identical words. With a different left cut and common right condition, expose groups of $r$ ordinary rows from the left. The next cut has probabilities proportional to
$$
 (T^r)_{xz}w_z
$$
where the continuation counts $w_z$ are common and nonnegative. Each distribution dominates the distribution proportional to $w$ times $\min T^r/\max T^r>0$ (entrywise extrema). Thus the cuts coalesce with a uniformly positive chance at each group, and after coalescence the rest agrees. The expected discrepancies are bounded by a constant, including any final short remainder and special row. With common left and changed right, reverse the exposure. Such a changed right cut is possible only away from the special end. If both cuts differ, interpolate via the bridge with one cut from each, feasible for ordinary blocks of length at least $r$, using the triangle inequality for coupled expected distance. Short blocks cost at most their length.

Each differing row is erased by $B$ clocks. A differing boundary cut can introduce a bounded expected number of new discrepancies for at most two clocks, and there are at most as many differing cuts as differing rows. The coupled drift of distance is thus at most $-(B-C_d)$ times distance, for $C_d$ independent of $B$. Take $B>C_d$. Exponential contraction implies the gap bound by applying it to a nonconstant eigenfunction, which has finite Lipschitz constant on this finite space. This also proves irreducibility.

## S4. Local rewriting at fixed winding

Index angular positions modulo $2d$ by $0,\ldots,2d-1$. For ordinary rows of a block $[a,b]$ with $b<m$ define
$$
 q_j=\sum_{t=a}^b(-1)^{t+j}{\bf1}_{\{j,j+1\}\text{ used on row }t},\qquad q=q_0.
$$
When two words have the same boundary cuts the changes of all $q_j$ agree. Indeed $q_j-q_{j+1}$ sums the horizontal occupancy at position $j+1$ with alternating signs, so internal radial contributions cancel and only the length, parity and end cuts remain. Equivalently the change of $q$, up to sign, is the height change across the block along a fixed angular seam.

For a bounded-length rewrite preserving $q$, heights of the difference vanish both outside and inside the block. The unchanged edges connect all faces up to band $a-1$ to the exterior in the dual, and connect band $b$ to the inner end, with the seam giving zero difference between them. By H1 this rewrite uses only boundedly many face flips in bands $a,\ldots,b-1$. Their number is bounded by the number of these faces times the block length up to a constant, by (3). For any bounded terminal block ending at $m$ the same localization holds without a winding restriction, now including the cap. These statements concern paths of matchings, so no orientation choices outside the block are needed.

## S5. Transporting a winding difference to the end

We compare the heat bath with face moves alone. At each cut state $X$ form an ordinary return word $R_X(c)$ of fixed even length $D=2r+2B$ with any desired $q=c$, $|c|\le B$. Go from $X$ to the empty cut in $r$ rows, insert $2B$ empty-to-empty rows, then reverse the initial rows including their ring choices. Mirror contributions cancel by parity. The central rows can realize any required value by choosing independently whether the seam edge occurs. Fix such words also as a function of starting parity.

Let $p=m-D-r-1$. Assume $m$ sufficiently large, as smaller cases are finite and connected. For an update of $[i,j]$ with $j\le p$ first rewrite the last $D+r+1$ rows, placing $R_{X_p}(0)$ immediately after cut $p$ followed by $r$ rows to the empty cut and a final closure. Then move the return word outward to just after $j$. One step exchanges
$$
 (X\longrightarrow Y)\ R_Y(0)
 \quad\longleftrightarrow\quad
 R_X(0)\ (X\longrightarrow Y).
$$
The displaced row keeps its ring choice and shifts by the even number $D$. Hence this preserves $q$. Rewrite the desired block and the adjacent return word together, setting its new value to old block $q$ minus new block $q$. This has modulus at most $B$. Move the word inward with that fixed value using the same exchange, choosing the appropriate parity each time. Finally restore the original tail after $p$. Each operation is a bounded local rewrite by S4. If $j>p$ use a bounded terminal rewrite directly.

To make the comparison explicit, use any deterministic local geodesics in these rewrites. A path has length $O_d(m)$. For a given directed face step, the current rewrite must be within bounded distance of that face, including for a tail step. There are $O_d(m)$ possible requested block locations. Fix one location, the phase of the construction and the current rewrite position, of which there are only constantly many possibilities for that location and step. Outside the old and new block, the terminal segment, and the current rewrite window, the initial data are read directly from the current matching, shifting back the known interval of displaced rows by $D$. The omitted data, desired block and local step index have boundedly many possibilities since these regions have bounded total length. Thus a directed step occurs with multiplicity $O_d(m)$ over all such paths, counting repeated visits.

All matching weights are equal. Expand each squared heat-bath difference along its path by Cauchy–Schwarz. Heat-bath transition rates for each block are at most one. The two bounds above give
$$
 {\cal E}_{\rm bath}\le C_d m^2\,{\cal E}_{\rm faces}.
$$
Together with S3 this gives the required lower bound below the winding threshold.

## S6. When full layers can flip

Now $k\ge6d$. Increase $B$ if needed so $B>8dr$. For a full block of $B$ ordinary rows, maximize $q$ with the prescribed end cuts. This also maximizes $\sum_j q_j$ by S4. Each row contributes at most $d$ to that sum, with equality precisely for a whole ring matched in the positive direction. A word using $r$ rows at each end to reach and leave the empty cut, and positive rings between, attains at least $dB-4dr$. Hence any maximizer has at least $B-4dr$ positive rings. Each can reverse independently, decreasing $q$ by one. A minimizer has at least as many negative rings by the opposite argument. The total range of $q$ is at most $B$. The two intervals therefore overlap. Within each fixed value S4 connects all words, and the full ring flips bridge the values. All paths here have bounded length by the fixed block size. Short exterior updates can be included in a longer ordinary block, and bounded terminal updates already follow from S4.

Every bath step now has a bounded path inside a bounded neighborhood. At any given move the block location has only boundedly many possibilities and all data outside that neighborhood are unchanged. The same comparison gives ${\cal E}_{\rm bath}\le C_d{\cal E}_{L}$. This and (9) prove the constant gap.

For the linear diameter, write target ordinary rows in order from the outside, using the next $r$ ordinary rows as a bridge from the new cut to the old suffix. This is possible by strict positivity of $T^r$. Each rewrite can be included in a block of length $B$ or a bounded terminal block. Finish the last bounded suffix directly, then set the remaining labels. The two opposite ring matchings differ on a linear number of edges and each move changes at most $k$, proving the lower bound. This concludes (8).
