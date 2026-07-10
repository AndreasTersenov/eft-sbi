#!/bin/bash
#SBATCH --account=def-lplevass
#SBATCH --job-name=eftsbi-phase05
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=log/slurm-phase05-%j.out
cd "$SLURM_SUBMIT_DIR"
exec .venv/bin/python scripts/run_phase05.py
