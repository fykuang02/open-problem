## Independent checks for separated triples and directional pairing

The two scripts use the pinned input files directly. They import neither the upstream measurement software nor the main analysis.

~~~sh
python -IBO audit_distance.py PATH_TO_NEURALHUBBARD
python -IBO audit_pairs.py PATH_TO_NEURALHUBBARD PATH_TO_NEURAL_GPEPS/data
~~~

### Separated triples

In audit_distance.py, sites are decoded with $xL+y$ ordering and the first spin block up. Work with integer spin $s=n_\uparrow-n_\downarrow$ and integer charge $c=8(n_\uparrow+n_\downarrow)-7$ before normalization. For a row use the two polynomials with coefficients $s,c$ and exponents $7x+8y,2x$ respectively. Their values at $\zeta=\exp(i\pi/8)$ give the spin and conjugate charge row sums, since $-14\equiv 2\bmod 16$. Reduce the **individual** row polynomials by $\zeta^8=-1$ and encode each degree-seven polynomial at the integer $R=2^{32}$.

Enumerate each unordered pair of spin rows $i<j$. Retain a charge row $k$ only if every pair of rows has cyclic distance at least $L/4$. This directly gives 15 spin pairs per charge row at $L=16$ and 45 at $L=32$. Multiply the three encoded rows and sum across the triples. Their unreduced product has degree at most 21. Its summed coefficient 1-norm is bounded for each configuration by $9L^3$ times the number of retained triples, at most $424673280< R/2$. Signed base-$R$ decoding therefore recovers every coefficient exactly. Only then reduce the product by $\zeta^8=-1$. All operations on the encoded values use Python integers. The real-part normalization before averaging over configurations is $32L^3$ times the triple count. This incorporates both factors of $1/2$ in the spin and the $1/8$ in the charge. Apply the same calculation to the transposed configuration.

The real part requires only $1$ and the first three positive cosines of $j\pi/8$. At scale $Q=2^{100}$, use integer bisection with $v=4x^2-2Q^2$. For nonnegative $x$, the statements $x\le Q\cos(j\pi/8)$ for $j=1,2,3$ are equivalent to $v\le \sqrt2 Q^2$, $v\le 0$, $v\le-\sqrt2 Q^2$, respectively. Check the inequalities using sign tests and squaring. Each resulting interval has width $1/Q$.

For the separated difference $d_i-d'_i$ on configuration $i$ and threshold $t$, minimize $\sum_i h_i(d_i-d'_i-t)$ with the **same** weights in the two orientations. Each summand uses the smaller of the endpoint products with $361,961$. Monotonicity allows lower endpoints of the intervals to certify strict positivity and upper endpoints to certify strict negativity. The checker brackets all 16 means in the stated units of $10^{-15}$ and all five worst-case differences between consecutive multiples of $10^{-9}$. These are deterministic bounds for finite records, independent of Markov chain mixing.

### Directional pairing

In audit_pairs.py, verify the exact ordering of the measured terms, reduce the four spin orderings in the raw bond tensor, and translate each full displacement grid by the difference of the two lower bond offsets. Assemble the normal product from the corresponding endpoint Green functions, shifting only missing left anchors to the origin. Recompute the nonlinear subtraction after explicitly deleting every contiguous block at the four block lengths. This reproduces the 16-square directional contrasts and both narrow-strip pooled values to their reported precision. At width 16 and $N_v=4$ the inversion-symmetrized pair map and its pointwise errors agree with S15 within $10^{-15}$. At width 32 only the S18 map and marginal error envelope are checked. No joint covariance or thermodynamic limit is inferred.
