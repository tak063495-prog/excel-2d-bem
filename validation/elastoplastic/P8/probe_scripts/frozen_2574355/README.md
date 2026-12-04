# Archived diagnostic scripts

These scripts were executed against detached numerical source `2574355aa01f83407ee158c9f41d4ecc249b4c00` on Windows. Original local paths are deliberately retained as execution provenance; configure the `FROZEN` path before rerunning elsewhere. They are diagnostics, not production algorithms or phase gates. Their failed root attempts do not establish collapse or an Fs bracket.

The large private operator cache is not committed. `p8_homotopy_runner.py` constructs it from the saved model; only use a cache generated locally from trusted code. Reconstructing operators is required on a new machine. Unaccepted solver iterates are initial guesses and carry no physical acceptance.

For a portable radial refinement experiment, use `../p8_radial_refinement.py`. For the independent static slope, use `../../reference/run_slope.py` with an isolated source checkout. The MC point law is shared explicitly.
