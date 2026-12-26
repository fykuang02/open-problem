# PC-9394 · Local derivation

I checked the nonzero microwave term and the synthetic neighbor condition in the primary model, and the finite synthetic ring thermal observations in the QMC study. Those data probe fixed level counts. A separate question accessible by rigorous estimates is whether a latent heat scale appears as the number of levels increases.

The key difficulty is that different spatial pieces using the same colors need not be dynamically connected. The trial mixture uses independent pair choices on connected parts. The upper estimate instead labels components by the set of all bonds that can ever swap in a finite tile. It is essential to take each tile smaller in volume than the synthetic ring, then allow it to grow, to handle odd rings too. The binary model alone has the needed reflection positivity with a third, static vacancy state.

The small-box computation uses complete enumeration of color words and exact block diagonalization to test the upper comparison and lower entropy estimate. The auxiliary binary star spectra and product-state expectations are computed independently. These checks are insensitive to thermodynamic coexistence. The outstanding finite-q question cannot be answered by interchanging the limits.

A second argument removes the finite-cluster maximization. I first located the separate plane and strip bounds with sparse eigensolvers, then replaced that exploration by explicit rational inequalities. The strip is a reflection of a tile with unequal occupancies. Its upper bound uses overlapping positive six-rung operators. The plane trial is a product of reflected clusters with a local field lower bound across cuts. The two numbers barely suffice at 36 sites. Below that threshold a sum of adjacent half-star bounds pays for the missing bonds. The final test checks the rational comparisons with positive vectors and the plane Rayleigh quotient with exact scalar products. No extrapolation of a computed eigenvalue was used.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
