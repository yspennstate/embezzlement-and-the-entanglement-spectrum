# Embezzlement of entanglement and the variance of the entanglement spectrum

PDF: [main.pdf](main.pdf)

Yitzchak Shmalo

A shared entangled state can be used to create a second entangled state without communication, while it is itself returned almost unchanged. We show that the error is governed by the variance sigma^2 of the entanglement spectrum of the shared state. For a target of entropy S it is at least S^2/(8(sigma+C)^2) for every shared state, with a constant C that depends on the target. For many copies of a generic state this is known to be the exact leading order. We prove the same for a block of l sites of a free fermion chain, where the error is asymptotic to 3S^2/(8 ln l), and for the entanglement spectra of conformal field theory, where it determines the central charge. For n entangled pairs of qubits we find the smallest error to leading order. Random states and ground states of gapped chains have narrow spectra and are useless for embezzlement.

## Files

- `main.tex`, `main.pdf`: the paper; `figs/` holds the figures as TikZ files.
- `rate_check.py`: the best overlap for given shared states, among them blocks of the free fermion chain.
- `copies_check.py`, `lattice_check.py`: many copies of one state, and states whose levels lie on a lattice, with exact counts.
- `pairs_check.py`, `pairs_check_lib.py`, `design_check.py`: partially entangled qubit pairs as the shared state, and the best spacing of their levels.
- `fh_check.py`: levels of a free fermion block against the Fisher-Hartwig phase.
- `gapped_square.py`: the variance of the spectrum for a square region of a gapped Chern band.
- `fig_data.py`, `make_figs.py`: the numbers behind the figures and the table, and the TikZ files drawn from them.
- `rate_check.log`, `copies_check.log`, `lattice_check.log`, `pairs_check.log`, `design_check.log`: the output of the five checks of the same name, which `make_figs.py` reads.
- `fh_check.log`, `gapped_square.log`: the output of those two programs, quoted in the text.
- `fig_data.json`: the output of `fig_data.py`.

## Running

Python 3 with NumPy. Each script says at its top what it computes. To rerun a check write its output to its log, for example `python rate_check.py > rate_check.log`; `python fig_data.py` and then `python make_figs.py` redraw the figures and the tables. Random seeds are fixed in the scripts.
