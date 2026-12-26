# PC-5046 research record

Compared Fig. 5 of the original Floquet paper with issue 7616. Sorted the gates to a staircase by isospectral cyclic moves. The binary carry closes by adjoining a parity bit, and its phase becomes a classical function of spins modulo complementation. First-order projection then reduces to flips at majority sites with opposite neighbors. Rechecked the counting by conditioning on the chosen majority site before sampling neighbors. An initial count treating the remaining populations as unequal was corrected by the independent trace calculation. Matrix tests use a direct brickwork implementation with both specified irrational couplings. A gap threshold of one times the squared angle and a Taylor-order classification differ. The analysis leaves the nonperturbative question open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
