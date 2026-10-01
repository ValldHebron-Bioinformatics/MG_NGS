#!/usr/bin/env bash
START_TIME=$(date +%s)
set -Eeuo pipefail
trap 'echo "[ERROR] LINE $LINENO"' ERR

if [ $# -ne 1 ]; then
    echo "USAGE: $0 <PROJECT_FOLDER>"
    exit 1
fi

cd "$1" || {
  echo "ERROR: FOLDER '$1' NOT FOUND"
  exit 1
}

# PROJECT must contain "REF" folder with amplicons and genome reference data
echo "============================================================================="
echo "1/ PREPARING ENVIRONMENT"


PROJECT_DIR=$(pwd)
REF="$PROJECT_DIR/REF/ncbi_dataset/ncbi_dataset/data/GCF_000027325.1/GCF_000027325.1_ASM2732v1_genomic.fna"
MGPB_REF="$PROJECT_DIR/REF/DATA/REGIONS/mgpB_ref.fasta"
GENES_BED="$PROJECT_DIR/REF/DATA/REGIONS/genes.bed"
AMPLICONS_BED="$PROJECT_DIR/REF/DATA/REGIONS/amplicons.bed"
TRIMMOMATIC_ADAPTERS="$CONDA_PREFIX/share/trimmomatic-0.39-2/adapters/TruSeq3-PE.fa"

REQUIRED_TOOLS=(
  bwa
  samtools
  bcftools
  bedtools
  blastn
  fastqc
  multiqc
  seqkit
  ivar)

for tool in "${REQUIRED_TOOLS[@]}"; do
  command -v "$tool" >/dev/null || {
      echo "$tool not found"; exit 1;
      }
done && echo "PACKAGES FOUND"

mkdir -p \
OUTPUT/{ALIGNMENT,COVERAGE,DEPTH,VARIANTS,FINAL_RESULTS,QC} \
OUTPUT/MGPB_TYPING/{STs,ALIGNMENT,CLEANED,METRICS,CONSENSUS_SEQ} \
SAMPLE/{RAW_READS,TRIMMOMATIC}

cd READS

for f in Mycoplasma-*R[12]*.fastq.gz; do
  new=$(echo "$f" | sed -E 's/(_S[0-9]+_L[0-9]+)//; s/_001//')
  [[ "$f" != "$new" ]] && mv "$f" "$new"
done

mv Mycoplasma-*R[12]*.fastq.gz ../SAMPLE/RAW_READS/
cd ../SAMPLE/RAW_READS

numbers=($(find . -name "*R1*.fastq.gz" | sed -E 's#.*/Mycoplasma-([0-9]+)_R1.*#\1#' | sort -u))

echo "Detected samples:"
printf '%s\n' "${numbers[@]}"

END_TIME_PREP=$(date +%s)
PREPARATION_TIME=$(($END_TIME_PREP - $START_TIME))
echo "ENVIRONMENT PREPARED AT $PREPARATION_TIME SECONDS" > logfile.txt
echo "============================================================================="
echo "2/ QC TRIMMING"
cd ../..

for n in "${numbers[@]}"; do
	echo "Trimming sample Mycoplasma-${n}..."

	trimmomatic PE \
	-threads 4 \
    SAMPLE/RAW_READS/Mycoplasma-${n}_R1.fastq.gz SAMPLE/RAW_READS/Mycoplasma-${n}_R2.fastq.gz \
    SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R1_paired.fastq.gz SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R1_unpaired.fastq.gz \
    SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R2_paired.fastq.gz SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R2_unpaired.fastq.gz \
    ILLUMINACLIP:${TRIMMOMATIC_ADAPTERS}:2:30:10 \
    LEADING:5 TRAILING:5 SLIDINGWINDOW:4:20 MINLEN:100

	echo "Trimming sample ${n} finished"
done

fastqc SAMPLE/TRIMMOMATIC/*_paired.fastq.gz \
  --threads 4 \
  -o OUTPUT/QC

multiqc OUTPUT/QC -o OUTPUT/QC

END_TIME_QC=$(date +%s)
QC_TIME=$(($END_TIME_QC - $START_TIME))
echo "QUALITY CONTROL FINISHED AT $QC_TIME SECONDS" >> logfile.txt

echo "============================================================================="
echo "3/ ALIGNMENT OF SAMPLES TO REFERENCE"
START_TIME_2=$(date +%s)
for n in "${numbers[@]}"; do
  bwa mem -t 4 \
    ${REF} \
    SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R1_paired.fastq.gz \
    SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R2_paired.fastq.gz \
  | samtools view -bS - \
  | samtools sort -@ 4 -o OUTPUT/ALIGNMENT/Mycoplasma-${n}.bam
done

for n in "${numbers[@]}"; do
  samtools index OUTPUT/ALIGNMENT/Mycoplasma-${n}.bam
done
END_TIME_ALN=$(date +%s)
ALN_TIME=$(($END_TIME_ALN - $START_TIME))
echo "ALIGNMENT FINISHED AT $ALN_TIME SECONDS" >> logfile.txt

END_TIME_2=$(date +%s)
TOTAL_ALIGNMENT_TIME=$(($END_TIME_2 - $START_TIME_2))
echo "ALIGNMENT TOOK $TOTAL_ALIGNMENT_TIME SECONDS" >> logfile.txt

echo "------------------------------------------------------------------------------"
echo "3.1/ STATS ANNOTATION"
samtools merge -o OUTPUT/ALIGNMENT/merged_file.bam OUTPUT/ALIGNMENT/*.bam
samtools flagstats OUTPUT/ALIGNMENT/merged_file.bam

samtools view -h -F 2048 OUTPUT/ALIGNMENT/merged_file.bam -o OUTPUT/ALIGNMENT/processed_reads.bam
TOTAL_READS=$(samtools view -c OUTPUT/ALIGNMENT/processed_reads.bam)
echo "TOTAL PROCESSED READS: $TOTAL_READS" >> logfile.txt

samtools view -h -F 4 OUTPUT/ALIGNMENT/processed_reads.bam -o OUTPUT/ALIGNMENT/mapped_reads.bam  
TOTAL_ALIGNED_READS=$(samtools view -c OUTPUT/ALIGNMENT/mapped_reads.bam)  
echo "TOTAL ALIGNED READS: $TOTAL_ALIGNED_READS" >> logfile.txt

END_TIME_STATS=$(date +%s)
STATS_TIME=$(($END_TIME_STATS - $START_TIME))
echo "STATS FINISHED AT $STATS_TIME SECONDS" >> logfile.txt

echo "============================================================================="
echo "4/ SNPs ANALYSIS"
echo "------------------------------------------------------------------------------"
echo "4.1/ VARIANT CALLING"
for n in "${numbers[@]}"; do
  bcftools mpileup -Ou -f ${REF} OUTPUT/ALIGNMENT/Mycoplasma-${n}.bam | \
  bcftools call -mv --ploidy 1 -Oz -o OUTPUT/VARIANTS/Mycoplasma-${n}.vcf.gz  
  bcftools filter -s LOWQUAL -e 'QUAL<30 || DP<10' OUTPUT/VARIANTS/Mycoplasma-${n}.vcf.gz -Oz \
  -o OUTPUT/VARIANTS/Mycoplasma-${n}.filtered.vcf.gz         
done

END_TIME_SNP=$(date +%s)
SNP_TIME=$(($END_TIME_SNP - $START_TIME))
echo "VARIANT CALLING FINISHED AT $SNP_TIME SECONDS" >> logfile.txt

echo "------------------------------------------------------------------------------"
echo "4.2/ SNPs ANNOTATION"

echo "Sample,Pos_1based,Ref,Mut,Gene,Pos_in_gene,Mutation" > OUTPUT/FINAL_RESULTS/SNPs.csv

for n in "${numbers[@]}"; do

  bcftools view -H OUTPUT/VARIANTS/Mycoplasma-${n}.filtered.vcf.gz | 
  awk 'BEGIN{OFS="\t"} 
    {print $1,$2-1,$2,$4,$5}' |
  bedtools intersect \
    -a stdin \
    -b ${GENES_BED} \
    -wa -wb |
    awk -v SAMPLE="$n" 'BEGIN{OFS=","} {
      Pos_1based=$3
      Ref=$4
      Alt=$5
      Gene=$9
      Gstart_0based=$7
      Pos_in_gene=Pos_1based-Gstart_0based
      Mutation=Ref Pos_in_gene Alt

      print SAMPLE,Pos_1based,Ref,Alt,Gene,Pos_in_gene,Mutation}' >> OUTPUT/FINAL_RESULTS/SNPs.csv 
done

echo "------------------------------------------------------------------------------"
echo "4.3/ COVERAGE  and DEPTH ANNOTATION"

echo "Sample,Gene,Depth" > OUTPUT/FINAL_RESULTS/all_depth.csv
echo "Sample,Gene,Covered_bases,Length,Coverage_fraction" > OUTPUT/FINAL_RESULTS/all_coverage.csv

for n in "${numbers[@]}"; do
  bedtools coverage \
    -a ${AMPLICONS_BED} \
    -b OUTPUT/ALIGNMENT/Mycoplasma-${n}.bam \
    -bed -mean |
    awk -v S="$n" 'BEGIN{OFS=","}
      {print S,$4,$NF}' >> OUTPUT/FINAL_RESULTS/all_depth.csv

  bedtools coverage \
    -a ${AMPLICONS_BED} \
    -b OUTPUT/ALIGNMENT/Mycoplasma-${n}.bam |
    awk -v S="$n" 'BEGIN{OFS=","} 
      {print S,$4,$(NF-2),$(NF-1),$NF}' >> OUTPUT/FINAL_RESULTS/all_coverage.csv
done

END_TIME_SNPA=$(date +%s)
SNPA_TIME=$(($END_TIME_SNPA - $START_TIME))
echo "SNPs ANNOTATION FINISHED AT $SNPA_TIME SECONDS" >> logfile.txt

echo "============================================================================="
echo "5/ MGPB TYPING"
echo "5.1/ MGPB ALIGNMENT TO REFERENCE GENOME"
for n in "${numbers[@]}"; do
  bwa mem -t 4 \
    ${MGPB_REF} \
    SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R1_paired.fastq.gz \
    SAMPLE/TRIMMOMATIC/Mycoplasma-${n}_R2_paired.fastq.gz \
  | samtools sort -@ 4 -o OUTPUT/MGPB_TYPING/ALIGNMENT/Myco-${n}.mgpB.bam
  samtools index OUTPUT/MGPB_TYPING/ALIGNMENT/Myco-${n}.mgpB.bam
done
echo "------------------------------------------------------------------------------"
echo "5.2/ MGPB CONSENSUS SEQUENCE"
for n in "${numbers[@]}"; do
  samtools mpileup -A -d 0 -Q 0 \
    -f ${MGPB_REF} \
    OUTPUT/MGPB_TYPING/ALIGNMENT/Myco-${n}.mgpB.bam \
  | ivar consensus \
      -p OUTPUT/MGPB_TYPING/CONSENSUS_SEQ/Mycoplasma-${n}.mgpB \
      -t 0.6 -m 10
done
echo "------------------------------------------------------------------------------"
echo "5.3/ MGPB CONSENSUS SEQUENCE TRIMMING"
for q in OUTPUT/MGPB_TYPING/CONSENSUS_SEQ/*.fa; do
  base=${q##*/}
  seqkit seq -w 0 "$q" \
  | awk '/^>/{print;next}{sub(/^[Nn]+/,""); sub(/[Nn]+$/,""); print}' \
  | seqkit seq -w 60 \
  > OUTPUT/MGPB_TYPING/CLEANED/${base%.fa}.trimN.fa
done

END_TIME_MGPB=$(date +%s)
MGPB_TIME=$(($END_TIME_MGPB - $START_TIME))
echo "MGPB ANALYSIS FINISHED AT $MGPB_TIME SECONDS" >> logfile.txt

echo "------------------------------------------------------------------------------"
echo "5.4/ MGPB ST ANNOTATION"

echo -e "Sample\tST\tPercentage_identity\tSubject_coverage\tEvalue\tLength\tQlen\tSlen" > OUTPUT/FINAL_RESULTS/MGPB_STs.tsv

for n in "${numbers[@]}"; do
  seq="OUTPUT/MGPB_TYPING/CLEANED/Mycoplasma-${n}.mgpB.trimN.fa"
  
  blastn -query "$seq" \
    -db REF/DATA/BLAST_DB/mgpB_db \
    -outfmt '6 saccver pident qcovs evalue length qlen slen' \
    -num_alignments 5 | 
      awk -v SAMPLE="$n" 'BEGIN{
      FS="\t"; OFS="\t"
      }
        NR==1{
          Subject_coverage= sprintf("%.2f",$5/$7*100)

          print SAMPLE,$1,$2,Subject_coverage,$4,$5,$6,$7
          FOUND=1
          }
        END{
          if (!FOUND)
            print SAMPLE,"NA","NA","NA","NA","NA","NA","NA" }' >> OUTPUT/FINAL_RESULTS/MGPB_STs.tsv
done
cat OUTPUT/MGPB_TYPING/CLEANED/*.fa > OUTPUT/FINAL_RESULTS/sequences.txt

END_TIME_MGPBA=$(date +%s)
MGPBA_TIME=$(($END_TIME_MGPBA - $START_TIME))
echo "MGPB ANNOTATION FINISHED AT $MGPBA_TIME SECONDS" >> logfile.txt

echo "------------------------------------------------------------------------------"
END_TIME=$(date +%s)
TOTAL_EXECUTION_TIME=$(($END_TIME - $START_TIME))
echo "TOTAL EXECUTION TIME: $TOTAL_EXECUTION_TIME SECONDS" >> logfile.txt

