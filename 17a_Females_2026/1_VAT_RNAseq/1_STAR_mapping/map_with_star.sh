#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --time=48:00:00
#SBATCH --mem-per-cpu=60GB
#SBATCH --account=bbenayou_34

module purge
module load gcc/8.3.0
module load star/2.7.0e


WorkDir="/project/bbenayou_34/mcgill"

cd $WorkDir;

export GENIN="/project/bbenayou_34/mcgill/index"

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD1_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD1_R2_paired.fq.gz --readFilesCommand zcat --alignEndsProtrude 15 ConcordantPair --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --outFileNamePrefix E4Con1

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD2_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD2_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E3Con1

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD3_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD3_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E417a1

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD4_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD4_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E417a2

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD5_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD5_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E4Con2

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD6_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD6_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E417a3

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD7_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD7_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E4Con3

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD8_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD8_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E4Con4

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD9_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD9_R2_paired.fq.gz --readFilesCommand zcat --runThreadN  2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E417a4

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD12_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD12_R2_paired.fq.gz --readFilesCommand zcat --runThreadN 2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E317a1

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD13_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD13_R2_paired.fq.gz --readFilesCommand zcat --runThreadN 2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E317a2

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD14_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD14_R2_paired.fq.gz --readFilesCommand zcat --runThreadN 2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E3Con2

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD21_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD21_R2_paired.fq.gz --readFilesCommand zcat --runThreadN 2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E317a3

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD35_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD35_R2_paired.fq.gz --readFilesCommand zcat --runThreadN 2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E3Con3

STAR --genomeDir $GENIN --readFilesIn /project/bbenayou_34/mcgill/FASTQ/SAD36_R1_paired.fq.gz /project/bbenayou_34/mcgill/FASTQ/SAD36_R2_paired.fq.gz --readFilesCommand zcat --runThreadN 2 --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 --outFilterMismatchNmax 2 --outFilterMultimapNmax 50 --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMtype BAM SortedByCoordinate --alignEndsProtrude 15 ConcordantPair --outFileNamePrefix E317a4



