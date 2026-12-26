# PC-10277 research record

Read the two-qubit steering criterion, planar correlation theorem and recent Werner bounds linked in the main text. Directly using the steering ellipsoid incurs a logarithmic cost near the axial vertex. Independent polar masks on their own also fail there. Added a shared transverse-only event, factored the required residual kernel as a hyperbolic secant of a sum, and converted it to a random angle shift before using the planar correlation bound. Maximized the guaranteed amplitude over the mixing probability. The finite-setting argument followed by compactness handles simultaneous locality. The numerical check integrates the phase distribution with separate local weights and checks pole limits. It neither simulates postselection nor certifies an exact boundary away from the vertex.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
