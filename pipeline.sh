#!/usr/bin/env bash
START_TIME=$(date +%s)
set -Eeuo pipefail
trap 'echo "ERROR: LINE $LINENO - command: $BASH_COMMAND"' ERR

INPUT_DIR=""
OUTPUT_DIR=""

while [[ $# -gt 0 ]]; do
	case "$1" in
		--input)
			[[ $# -ge 2 ]] || {
				echo "ERROR: --input path missing"
				exit 1
			}
			INPUT_DIR="$2"
			shift 2
			;;
		--output)
			[[ $# -ge 2 ]] || {
				echo "ERROR: --output path missing"
				exit 1
			}
			OUTPUT_DIR="$2"
			shift 2
			;;
		*)
			echo "ERROR: Unknown argument '$1'"
			echo "USAGE: $0 --input <READS_FOLDER> --OUTPUT <OUTPUT_FOLDER>"
			;;
	esac
done

if [[ -z "$INPUT_DIR" ]]; then
	echo "ERROR: --input is required"
	exit 1
fi
if [[ -z "$OUTPUT_DIR" ]]; then
	echo "ERROR: --output is required"
	exit 1
fi
if [[ ! -d "$INPUT_DIR" ]]; then
	echo "ERROR: INPUT FOLDER '$INPUT_DIR' NOT FOUND"
fi

INPUT_DIR=$(realpath "$INPUT_DIR")
OUTPUT_DIR=$(realpath "$OUTPUT_DIR")

mkdir -p "$OUTPUT_DIR"

echo "INPUT: $INPUT_DIR"
echo "OUTPUT: $OUTPUT_DIR"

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
"$OUTPUT_DIR/ALIGNMENT" \
"$OUTPUT_DIR/VARIANTS" \
"$OUTPUT_DIR/FINAL_RESULTS" \
"$OUTPUT_DIR/QC" \
"$OUTPUT_DIR/READS/RAW_READS" \
"$OUTPUT_DIR/READS/TRIMMED_READS" \
"$OUTPUT_DIR/MGPB_TYPING/ALIGNMENT" \
"$OUTPUT_DIR/MGPB_TYPING/CLEANED" \
"$OUTPUT_DIR/MGPB_TYPING/CONSENSUS_SEQ" \

for f in "$INPUT_DIR"/Mycoplasma-*R[12]*.fastq.gz; do
	filename=$(basename "$f")
	new=$(echo "$filename" | sed -E 's/(_S[0-9]+_L[0-9]+)//; s/_001//')
	OUT="$OUTPUT_DIR/READS/RAW_READS/$new"
	if [[ -s "$OUT" ]]; then
		echo "$new" "catched"
	else
		cp "$f" "$OUT"
	fi
done

numbers=($(find "$OUTPUT_DIR/READS/RAW_READS" -name "*R1*.fastq.gz" | sed -E 's#.*/Mycoplasma-([0-9]+)_R1.*#\1#' | sort -g))

echo "Detected samples: ${numbers[@]}"

END_TIME_PREP=$(date +%s)
PREPARATION_TIME=$(($END_TIME_PREP - $START_TIME))
echo "ENVIRONMENT PREPARED AT $PREPARATION_TIME SECONDS" > $OUTPUT_DIR/logfile.txt
echo "============================================================================="
echo "2/ QC TRIMMING"
echo "2.1/ TRIMMING"
for n in "${numbers[@]}"; do
	R1_PAIRED="$OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R1_paired.fastq.gz"
    R1_UNPAIRED="$OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R1_unpaired.fastq.gz"
    R2_PAIRED="$OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R2_paired.fastq.gz"
    R2_UNPAIRED="$OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R2_unpaired.fastq.gz"

	if [[ -s "$R1_PAIRED" &&
		-s "$R1_UNPAIRED" &&
		-s "$R2_PAIRED" &&
    	-s "$R2_UNPAIRED" ]]; then
        echo "Mycoplasma-${n}: catched"
        continue
    fi
	echo "Trimming sample Mycoplasma-${n}..."
	trimmomatic PE \
	-threads 4 \
    $OUTPUT_DIR/READS/RAW_READS/Mycoplasma-${n}_R1.fastq.gz $OUTPUT_DIR/READS/RAW_READS/Mycoplasma-${n}_R2.fastq.gz \
    $R1_PAIRED $R1_UNPAIRED \
    $R2_PAIRED $R2_UNPAIRED \
    ILLUMINACLIP:${TRIMMOMATIC_ADAPTERS}:2:30:10 \
    LEADING:5 TRAILING:5 SLIDINGWINDOW:4:20 MINLEN:100

	echo "Trimming sample ${n} finished"
done
echo "2.2/ QC"
fastqc $OUTPUT_DIR/READS/TRIMMED_READS/*_paired.fastq.gz \
  --threads 4 \
  -o $OUTPUT_DIR/QC > /dev/null

multiqc $OUTPUT_DIR/QC -o $OUTPUT_DIR/QC

END_TIME_QC=$(date +%s)
QC_TIME=$(($END_TIME_QC - $START_TIME))
echo "QUALITY CONTROL FINISHED AT $QC_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

echo "============================================================================="
echo "3/ ALIGNMENT OF SAMPLES TO REFERENCE"
START_TIME_2=$(date +%s)
for n in "${numbers[@]}"; do
	BAM="$OUTPUT_DIR/ALIGNMENT/Mycoplasma-${n}.bam"
	if [[ -s "$BAM" ]]; then
        echo "Mycoplasma-${n}: catched"
        continue
    fi
	echo "Aligning sample Mycoplasma-${n}..."
	bwa mem -t 4 \
    ${REF} \
    $OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R1_paired.fastq.gz \
    $OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R2_paired.fastq.gz \
	| samtools view -bS - \
	| samtools sort -@ 4 -o $BAM
	echo "Mycoplasma-${n} aligned"
done

for n in "${numbers[@]}"; do
  samtools index $OUTPUT_DIR/ALIGNMENT/Mycoplasma-${n}.bam
done

END_TIME_ALN=$(date +%s)
ALN_TIME=$(($END_TIME_ALN - $START_TIME))
echo "ALIGNMENT FINISHED AT $ALN_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt
END_TIME_2=$(date +%s)
TOTAL_ALIGNMENT_TIME=$(($END_TIME_2 - $START_TIME_2))
echo "ALIGNMENT TOOK $TOTAL_ALIGNMENT_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

echo "------------------------------------------------------------------------------"
echo "3.1/ STATS ANNOTATION"
MERGED="$OUTPUT_DIR/ALIGNMENT/merged_file.bam"
if [[ -s "$MERGED" ]]; then
	echo "Merged.bam file catched"
else
	samtools merge -o "$MERGED" $OUTPUT_DIR/ALIGNMENT/*.bam
fi
samtools flagstats $OUTPUT_DIR/ALIGNMENT/merged_file.bam

PROCESSED="$OUTPUT_DIR/ALIGNMENT/processed_reads.bam"
if [[ -s "$PROCESSED" ]]; then
	echo "Processed_reads.bam file catched"
else
	samtools view -h -F 2048 $OUTPUT_DIR/ALIGNMENT/merged_file.bam -o "$PROCESSED"
fi

TOTAL_READS=$(samtools view -c $OUTPUT_DIR/ALIGNMENT/processed_reads.bam)
echo "TOTAL PROCESSED READS: $TOTAL_READS" >> $OUTPUT_DIR/logfile.txt

MAPPED="$OUTPUT_DIR/ALIGNMENT/mapped_reads.bam"
if [[ -s "$MAPPED" ]]; then
	echo "mapped_reads.bam file catched"
else
	samtools view -h -F 4 $OUTPUT_DIR/ALIGNMENT/processed_reads.bam -o "$MAPPED"
fi
TOTAL_ALIGNED_READS=$(samtools view -c $OUTPUT_DIR/ALIGNMENT/mapped_reads.bam)
echo "TOTAL ALIGNED READS: $TOTAL_ALIGNED_READS" >> $OUTPUT_DIR/logfile.txt

END_TIME_STATS=$(date +%s)
STATS_TIME=$(($END_TIME_STATS - $START_TIME))
echo "STATS FINISHED AT $STATS_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

echo "============================================================================="
echo "4/ SNPs ANALYSIS"
echo "------------------------------------------------------------------------------"
echo "4.1/ VARIANT CALLING"
for n in "${numbers[@]}"; do
	VCF_F="$OUTPUT_DIR/VARIANTS/Mycoplasma-${n}.filtered.vcf.gz"
	if [[ -s "$VCF_F" ]]; then
        echo "Mycoplasma-${n}: catched"
        continue
    fi
	echo "Processing sample Mycoplasma-${n}..."

	bcftools mpileup -Ou -f ${REF} $OUTPUT_DIR/ALIGNMENT/Mycoplasma-${n}.bam | \
	bcftools call -mv --ploidy 1 -Oz -o $OUTPUT_DIR/VARIANTS/Mycoplasma-${n}.vcf.gz  
	bcftools filter -s LOWQUAL -e 'QUAL<30 || DP<10' $OUTPUT_DIR/VARIANTS/Mycoplasma-${n}.vcf.gz -Oz -o $VCF_F
	echo "Sample Mycoplasma-${n} processed"
done

END_TIME_SNP=$(date +%s)
SNP_TIME=$(($END_TIME_SNP - $START_TIME))
echo "VARIANT CALLING FINISHED AT $SNP_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt
echo "------------------------------------------------------------------------------"
echo "4.2/ SNPs ANNOTATION"

echo "Sample,Pos_1based,Ref,Mut,Gene,Pos_in_gene,Mutation,Filter" > $OUTPUT_DIR/FINAL_RESULTS/SNPs.csv

for n in "${numbers[@]}"; do
  bcftools view -H $OUTPUT_DIR/VARIANTS/Mycoplasma-${n}.filtered.vcf.gz | 
  awk 'BEGIN{OFS="\t"} 
    {print $1,$2-1,$2,$4,$5,$7}' |
  bedtools intersect \
    -a stdin \
    -b ${GENES_BED} \
    -wa -wb |
    awk -v SAMPLE="$n" 'BEGIN{OFS=","} {
      Pos_1based=$3
      Ref=$4
      Alt=$5
	  Filter=$6
      Gene=$10
      Gstart_0based=$8
      Pos_in_gene=Pos_1based-Gstart_0based
      Mutation=Ref Pos_in_gene Alt

      print SAMPLE,Pos_1based,Ref,Alt,Gene,Pos_in_gene,Mutation,Filter}' >> $OUTPUT_DIR/FINAL_RESULTS/SNPs.csv 
done

echo "------------------------------------------------------------------------------"
echo "4.3/ COVERAGE  and DEPTH ANNOTATION"

echo "Sample,Gene,Depth" > $OUTPUT_DIR/FINAL_RESULTS/all_depth.csv
echo "Sample,Gene,Covered_bases,Length,Coverage_fraction" > $OUTPUT_DIR/FINAL_RESULTS/all_coverage.csv

for n in "${numbers[@]}"; do
	bedtools coverage \
    -a ${AMPLICONS_BED} \
    -b $OUTPUT_DIR/ALIGNMENT/Mycoplasma-${n}.bam \
    -bed -mean |
    awk -v S="$n" 'BEGIN{OFS=","}
      {print S,$4,$NF}' >> $OUTPUT_DIR/FINAL_RESULTS/all_depth.csv

  bedtools coverage \
    -a ${AMPLICONS_BED} \
    -b $OUTPUT_DIR/ALIGNMENT/Mycoplasma-${n}.bam |
    awk -v S="$n" 'BEGIN{OFS=","} 
      {print S,$4,$(NF-2),$(NF-1),$NF}' >> $OUTPUT_DIR/FINAL_RESULTS/all_coverage.csv
done

END_TIME_SNPA=$(date +%s)
SNPA_TIME=$(($END_TIME_SNPA - $START_TIME))
echo "SNPs ANNOTATION FINISHED AT $SNPA_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

echo "============================================================================="
echo "5/ MGPB TYPING"
echo "5.1/ MGPB ALIGNMENT TO REFERENCE GENOME"
for n in "${numbers[@]}"; do
	BAM2="$OUTPUT_DIR/MGPB_TYPING/ALIGNMENT/Myco-${n}.mgpB.bam"
	if [[ -s "$BAM2" && -s "${BAM2}.bai" ]]; then
        echo "Mycoplasma-${n}: catched"
        continue
    fi
	echo "Processing sample Mycoplasma-${n}..."
	
	bwa mem -t 4 \
    ${MGPB_REF} \
    $OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R1_paired.fastq.gz \
    $OUTPUT_DIR/READS/TRIMMED_READS/Mycoplasma-${n}_R2_paired.fastq.gz \
	| samtools sort -@ 4 -o $BAM2
	samtools index $BAM2
	echo "Sample Mycoplasma-${n} processed"
done
echo "------------------------------------------------------------------------------"
echo "5.2/ MGPB CONSENSUS SEQUENCE"
for n in "${numbers[@]}"; do
	CONS="$OUTPUT_DIR/MGPB_TYPING/CONSENSUS_SEQ/Mycoplasma-${n}.mgpB.fa"
	if [[ -s "$CONS" ]]; then
        echo "Mycoplasma-${n}: catched"
        continue
    fi
	echo "Processing sample Mycoplasma-${n}..."
	samtools mpileup -A -d 0 -Q 0 \
    -f ${MGPB_REF} \
    $OUTPUT_DIR/MGPB_TYPING/ALIGNMENT/Myco-${n}.mgpB.bam \
	| ivar consensus -p "${CONS%.fa}" -t 0.6 -m 10
	echo "Sample Mycoplasma-${n} processed"
done
echo "------------------------------------------------------------------------------"
echo "5.3/ MGPB CONSENSUS SEQUENCE TRIMMING"
for n in "${numbers[@]}"; do
	CONS="$OUTPUT_DIR/MGPB_TYPING/CONSENSUS_SEQ/Mycoplasma-${n}.mgpB.fa"
	TRIM="$OUTPUT_DIR/MGPB_TYPING/CLEANED/Mycoplasma-${n}.mgpB.trimN.fa"
	if [[ -s "$TRIM" ]]; then
        echo "Mycoplasma-${n}: catched"
        continue
    fi
	echo "Processing sample Mycoplasma-${n}..."
	
	seqkit seq -w 0 "$CONS" \
	| awk '/^>/{print;next}{sub(/^[Nn]+/,""); sub(/[Nn]+$/,""); print}' \
	| seqkit seq -w 60 > $TRIM
	echo "Sample Mycoplasma-${n} processed"
done

END_TIME_MGPB=$(date +%s)
MGPB_TIME=$(($END_TIME_MGPB - $START_TIME))
echo "MGPB ANALYSIS FINISHED AT $MGPB_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

echo "------------------------------------------------------------------------------"
echo "5.4/ MGPB ST ANNOTATION"

echo -e "Sample,ST,Percentage_identity,Subject_coverage,Evalue,Length,Qlen,Slen" > $OUTPUT_DIR/FINAL_RESULTS/MGPB_STs.csv

for n in "${numbers[@]}"; do
  seq="$OUTPUT_DIR/MGPB_TYPING/CLEANED/Mycoplasma-${n}.mgpB.trimN.fa"
   if ! awk '!/^>/ && /[^[:space:]]/ { found=1; exit }
   	END { exit !found }' "$seq"; then
    	echo "$seq EMPTY FASTA FILE. ASSIGNING NA"
		echo "$n, NA, NA, NA, NA, NA, NA, NA" >> $OUTPUT_DIR/FINAL_RESULTS/MGPB_STs.csv
		continue
	fi
  blastn -query "$seq" \
    -db REF/DATA/BLAST_DB/mgpB_db \
    -outfmt '6 saccver pident qcovs evalue length qlen slen' \
    -num_alignments 5 |
      awk -v SAMPLE="$n" 'BEGIN{FS="\t"; OFS=","
      }
        NR==1{
          Subject_coverage= sprintf("%.2f",$5/$7*100)

          print SAMPLE,$1,$2,Subject_coverage,$4,$5,$6,$7
          FOUND=1
          }
        END{
          if (!FOUND)
            print SAMPLE,"NA","NA","NA","NA","NA","NA","NA" }' >> $OUTPUT_DIR/FINAL_RESULTS/MGPB_STs.csv
done
cat $OUTPUT_DIR/MGPB_TYPING/CLEANED/*.fa > $OUTPUT_DIR/FINAL_RESULTS/sequences.txt

END_TIME_MGPBA=$(date +%s)
MGPBA_TIME=$(($END_TIME_MGPBA - $START_TIME))
echo "MGPB ANNOTATION FINISHED AT $MGPBA_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

echo "------------------------------------------------------------------------------"
END_TIME=$(date +%s)
TOTAL_EXECUTION_TIME=$(($END_TIME - $START_TIME))
echo "TOTAL EXECUTION TIME: $TOTAL_EXECUTION_TIME SECONDS" >> $OUTPUT_DIR/logfile.txt

