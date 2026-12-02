#!/bin/bash -l

#SBATCH --job-name=homogeneisation
#SBATCH --partition=CPU_Compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

# 100 simulations, maximum 10 simultanément
#SBATCH --array=1-100%10

#SBATCH --time=2-00:00:00
#SBATCH --output=logs/slurm_%A_%a.out
#SBATCH --error=logs/slurm_%A_%a.err
#SBATCH --mail-type=FAIL

echo "----------------------------------------"
echo "Simulation numéro : $SLURM_ARRAY_TASK_ID"
echo "Job ID : $SLURM_JOB_ID"
echo "Array Job ID : $SLURM_ARRAY_JOB_ID"
echo "----------------------------------------"

# Répertoire de travail
cd "$SLURM_SUBMIT_DIR"

# Chargement des modules
module purge
module load EasyBuild Anaconda3

# Environnement Python
source activate latest_fedoo

# Lancement de la simulation
python fea_RandCell_elastic.py

conda deactivate