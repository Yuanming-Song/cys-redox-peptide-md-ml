# nhm/ — network Hamiltonian model of a sequence

`run_sequence.sh` fits the paper's NHM (exponential-family random graph model with forward term selection) to the
monomer and dimer networks of one sequence.

```
nhm/run_sequence.sh --seq CAS                                   # runs/CAS/network/edgelists -> runs/CAS/nhm
nhm/run_sequence.sh --seq CAS --submit                          # one Slurm job per state (8 CPUs, 48 h limit)
nhm/run_sequence.sh --seq CAS --edgelist-dir results/CAS/edgelists --out results/CAS/nhm --state dimer
```

Input: `monomer/<S_E_Q>.rda` and `dimer/<S_E_Q>_single_node.rda` from `network/run_sequence.sh`.
Output: `<out>/{monomer,dimer}/<S_E_Q>_nhm_parameters.csv`. The final row holds the selected model: one column per
candidate term (coefficient, 0 when the term is not selected) and the fit diagnostics.

The fit (`fit/sequence_nhm_analysis.R`, functions in `fit/peptide_nhm_functions.R`) uses the second half of the
frames, splits them into training and held-out sets, and adds terms by forward selection while the held-out
deviance improves. A fit of one state takes about 20 min on 8 CPUs for a
tripeptide. `analysis/` holds the population-wide NHM summaries used in the paper.
