# Energy barriers protect quantum memories against perturbations of the Hamiltonian

Paper: [main.pdf](main.pdf)

Yitzchak Shmalo

For a stabilizer code on a lattice with local topological order, a weak local perturbation of the
Hamiltonian leaves the storage time at least as long as the Arrhenius law with the energy barrier of
the unperturbed code predicts. This holds when the number of checks is at most exponential in the
inverse temperature, and for storage times below an exponential of the length scales of the code.
For Haah's cubic code the storage time is at least L^(c beta) on tori of side L in the stated range.
The precise statements are Theorems 1.3 and 1.5 of the paper.

- `main.pdf`, `main.tex`, `figs/`: the paper and its figures.
- `code/`: the programs for the numerical section and their output. They need `numpy` and `scipy`.
  `code/run_rates.sh` computes the decay rates, and `code/figures.py` writes the data figures from
  the stored output. The proofs do not depend on any computation.
