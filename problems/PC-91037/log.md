# PC-91037 research record

* Read the [official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091037/), [proposal #9252](https://github.com/OpenRSI-Foundation/physics-commons/issues/9252) (the only same-ID GitHub result at this check) and [Zhang and Cui's linked note](https://github.com/DelicateNorman/chiral-bead-torque/blob/2d9596f44cb740def1f6accb6681845f36260fd5/proof.tex). Their §§4–12 reduce the physical limit to two maxima. They optimize the angular upper relaxation in the axial geometry and leave open whether the actual maxima inherit its symmetry.
* Compared with [Sarnitsky et al.](https://arxiv.org/abs/2612.33431) on shadowing and multiple reflections for a helicoid and searched for a four-sphere half-turn torque comparison in collisionless flow. I found no such axial rigidity theorem in the sources screened.
* The first calculation was to integrate the angular envelope in the log-radius variable. The new formula makes a uniform angular cap easy to test. The envelope bounds alone only force near equality of the two outer gaps. A variation in one gap transports the original disk and gives a boundary sign test. A radial scaling argument then removes small transverse offsets using the integrated deficit.
* Checked the signs of both circular distances, the Jacobian and determinant powers under the variation, the switched radial sectors in the deficit, and the integer enclosures for zero lengths and vanishing sine. Ran `python -I -B -X utf8 check.py` with NumPy. The certificate uses rational arithmetic, verified integer square roots and closed cell bounds. See [output](check_output.txt) for the residual margins.
* The new derivative sign holds above the stated threshold. Applying it to the physical optimization uses the original limiting reduction and the [symmetric trial lower certificate](https://github.com/DelicateNorman/chiral-bead-torque/blob/2d9596f44cb740def1f6accb6681845f36260fd5/verify.py) as inputs. My own verifier checks the new bounds only. External review is needed. Equal transverse radii and the requested limiting equality remain unresolved.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
