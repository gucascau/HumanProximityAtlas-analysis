#!/bin/bash
#SBATCH --job-name=dis_pred
#SBATCH --partition=general
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=1:00:00
#SBATCH --output=Results/BaitInteractomes/logs/dis_pred_%j.log
# Rerun 6_applications/disease/disease_candidate_prediction.py (fixed seed, same results) to also write the ROC curves (roc_curves.tsv.gz).
cd ${HPA_CODE:-$PWD}
${PYTHON:-python3} 6_applications/disease/disease_candidate_prediction.py
