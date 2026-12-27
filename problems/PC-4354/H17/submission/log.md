# H17 research log

Selected steps from 27 December 2026, in UTC. The [trace](trace/session.jsonl) contains public progress messages and exploratory tool calls with outputs. Some messages concern intermediate bounds or other directions that were left out of this submission. The final statements and constants are in the linked proofs.

* 05:28–05:42. In the marked-path comparison a moving internal site changes both adjacent weights. We accounted for both ratios and obtained a monotone link recursion on the full torus. Testing the unrestricted kernel and the two endpoint gaps helped check the signs. The final adjacent-sector estimate applies to induced regions for $U\ge18$.
* 05:43–05:54. We isolated a charge measurement at fixed positive density and derived a spectral exclusion from the thermodynamic chord cost. Initial floating-point threshold searches lost too much to the conversion of a pair of singles into a double and an empty site. Weighting by the number of empty neighbors, bounding the star of singlet projections and canceling the intercept improved the result. At $U=12220$ a trial density $1/125$ gave a negative lower estimate. The successful choice $1/124$ has a certified bound for $J(x)/x$ whose product with $10^{12}$ rounds down to 571114.
* 05:55–06:17. We compared the fixed-coupling question with the claim in Goel’s preprint, then tested an independent route through pressure and open-square witnesses. At $U=1024$ the explicit product family succeeds through 560 in steps of eight and fails at 568. Accounting for the field rounding and then combining two lower bounds gave existence through 868. The sufficient estimate fails at 869. The polarized mixture has a positive bulk excess at the chosen field, so increasing the side alone cannot finish this construction.
* Preparation. We separated the independent proofs from conditional applications, checked the references and repeated the finite tests. We excluded other projects, private session data and the preprint audit from the public package.

## Commands in this directory

~~~sh
python -I -B -S check_endpoint.py
python -I -B -S check_kernel.py
python -I -B -S check_pressure.py
python -I -B -S verify_all.py
~~~

[Output](check_output.txt) includes 15 strict thresholds, nine kernel runs and 65,536 boundary subsets. The script records a sufficient inequality at side 868 with slack $2125857053/172229957508$. No unbounded sequence of successes at fixed parameters has been obtained.
