# PC-14065 · Follow-up verification

The [review on the earlier issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/8728#issuecomment-8096821780) correctly flagged the response-dependent memory kernel. The earlier first-order convolution is credited in the new text to the papers the reviewer identified. The projection formalism is standard. The purpose of this supplement is to isolate the missing small-wave-number condition as a variational estimate.

The real-basis transpose parity is useful at nonzero momentum where a Fourier mode is complex. The projected generator enters the Schur complement, while the full current resolvent controls the weighted transfer integral. The coefficient in that integral is fixed by both the susceptibility and the scaled time. The finite-volume checks use complex operator space and compare the two resolvents independently with direct density evolution. They also verify saturation of the variational bounds and the cut normalization at all nonzero ring momenta.

Run python -I -B -X utf8 supplement.py with NumPy. The reproduced output matched supplement_output.txt on 2026-12-27. No optimization of the trial operators in the thermodynamic limit has been completed. The initial manuscript and post remain unchanged.
