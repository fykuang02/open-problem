# Work log · PC-3537

- Read the information-complexity and frozen-state formulations and checked the loss-network construction for contours. Independent Ising planes do give a linear label count but plane flips then identify all labels.
- Used a vertical mixed sign in the conditional horizontal bond law. Open rows have constant partition factors. A finite excitation now tests a sign parity along a line. Independent strengths allow the energy increments to be read term by term. Included a converse for transformations that do not respect locality and a second obstruction using positive-temperature local uncertainty.
- Tested the signs and trace by running `python -B -I -X utf8 check.py`. All 16 parity tests and 512 row weights passed. The ancestor and surrounding estimates were respectively 0.000974789 and 0.017544296 to nine decimal places. See [output](check_output.txt).
- Checked the almost-sure self and mutual overlap limits by grouping plane averages. The scope is a special finite-range law with a planar marginal and local energy symmetries.
