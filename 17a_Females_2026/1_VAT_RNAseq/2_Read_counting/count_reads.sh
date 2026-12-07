#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --time=1:00:00
#SBATCH --mem-per-cpu=20GB
#SBATCH --account=bbenayou_34
module purge
module load gcc/8.3.0
/project/bbenayou_34/mcgill/subread-2.0.2-source/bin/featureCounts -O -p -M -a /project/bbenayou_34/mcgill/mm39_refGene.gtf -o SAD_visceral_counts.txt E3Con1Aligned.sortedByCoord.out.bam E3Con2Aligned.sortedByCoord.out.bam E3Con3Aligned.sortedByCoord.out.bam E317a1Aligned.sortedByCoord.out.bam E317a2Aligned.sortedByCoord.out.bam E317a3Aligned.sortedByCoord.out.bam E317a4Aligned.sortedByCoord.out.bam E4Con1Aligned.sortedByCoord.out.bam E4Con2Aligned.sortedByCoord.out.bam E4Con3Aligned.sortedByCoord.out.bam E4Con4Aligned.sortedByCoord.out.bam E417a1Aligned.sortedByCoord.out.bam E417a2Aligned.sortedByCoord.out.bam E417a3Aligned.sortedByCoord.out.bam E417a4Aligned.sortedByCoord.out.bam
