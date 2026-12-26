# Work log · PC-5044

- Read the exact mixing hypothesis, the transfer-channel literature and the comparison with higher alternating moments. Checked the related perfect-tensor masking construction.
- A permutation reference already obstructs asymptotic freeness, but a deformation by phases alone would remain dual-unitary. A tensor product with an independent perturbation would leave an obvious spectator. Used a two-vector rotation conditioned on the flag inputs instead and examined the rank of the defect under space reshuffling.
- Ran `python -B -I -X utf8 check.py`. The nonzero angles all gave rank four. Evolution of the linear form retained both outer coefficients at all 200 tested depths in both parities. The first six moments were 0, 4, 4, 36, 100 and 484. See [output](check_output.txt). No general conclusion for the stability of arbitrary two-point probes was needed.
