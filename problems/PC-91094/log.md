# PC-91094 verification record

I read the critical-neck problem, [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9620) and the references on the homogeneous mass and GHS inequality. The disordered tail in the original analysis gives different exponential constants. A comparison by individual lattice sites would lose a power of the mesh, so I worked with boundary chunks at the near-critical length. I checked the two uses of GHS, the circuit comparison for two separate wirings, the endpoint recursion and the reflection joining the two finite blocks. I also separated the initial point-arm normalization from the product over annuli.

The rational checks compare upper and lower actions and the slope of the dual coupling. These are checks on the constants. The new result concerns the log asymptotics after taking size limits and leaves finite-offset uniqueness open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
