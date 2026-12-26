# Work log · PC-15453

- Read the all-magnitudes conjecture, the proof on series-parallel networks and the sign-averaged cavity inequality in Pei's survey.
- Direct comparison of a shortest path to every other term was poor for strongly unequal edges. Bounding the correlation by an edge-set polynomial first allowed coordinatewise concavity to reduce the electrical comparison to constant-or-zero conductances.
- Used Python to explore square-lattice endpoint counts over several common conductances. The count must distinguish one from two available shortest paths at distance two. The threshold 0.15 also leaves room for the conditional terminal-bond estimate. Checked its cleared numerator using SymPy.
- Ran `python -B -I -X utf8 check.py`. The worst of the finite certificate ratios was 0.86047940, and the terminal squared bound was 243/368. All comparisons were done by integer or rational arithmetic. [Output](check_output.txt). The unrestricted background remains open.
