# Agent guide

Read `.claude/skills/cys-peptide-paper/SKILL.md` before working in this repository.

To run the workflow on a user's peptide, use the entry points in this order: `md/run_sequence.sh` (or
`md/run_list.sh`), `network/run_sequence.sh`, `nhm/run_sequence.sh`, `ml/predict.py`; `run_pipeline.sh` chains them.
Each folder README lists the options and the paper defaults. Run every script from the repository root and run heavy
work through Slurm with the account in `config/paths.local.yml`.
