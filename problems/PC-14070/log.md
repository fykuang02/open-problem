# Work log · PC-14070

- Checked the problem, prior issues and accepted list. Read the nested character formula, two-body diffusion expression and scalar scaling argument.
- Separated the spectator fugacity on either side of one. Comparing only the total densities left the two-body displacement undetermined. In the partially decoupled kernel equation, moving the hole factor onto the unknown and multiplying by a positive row matrix produced a coercive difference operator.
- Checked the inverse diagonal bound, the source factor two and the Fourier Jacobian before taking the compact-window integral. The argument does not control escape through the boundaries of these windows.
- Ran `python -B -I -X utf8 check.py`. The active density ratios were 0.8334635 and 0.4441321 at the smallest field. Both kernel ratios were 0.9995196. [All results](check_output.txt) use a finite numerical cutoff independent of the analytic proof.

In review I clarified that the extension of the two-particle formula to nested species is an input. Its compact-window comparison is independent of the further extrapolation to all modes.
