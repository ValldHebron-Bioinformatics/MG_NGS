# MG_NGS
This **Bash-based** pipeline is intended for **antimicrobial resistance** analysis and **molecular typing** of _Mycoplasma genitalium_ samples from NGS FASTQ files. The mission of this project is to integrate both resistance and sequence typing into one **single workflow**, to obtain all necessary data for _M. genitalium_ epidemiological surveillance. Therefore, it is designed to perform sequence analysis of _gyrA_, _gyrB_, _mgpB_ _parC_, _parE_, _rplD_, _rplV_ and _rrl_ amplicons. 

## Software
The bioinformatic tools listed below are used within the pipeline:
- Trimmomatic v0.39
- FastQC v0.12.1
- MultiQC v1.28
- BWA-MEM v0.7.18
- SAMtools v1.21
- BEDtools v2.31
- BCFtools v1.21
- iVar v1.4.4

All necessary tools are provided within the conda environment provided. 

## 📥Installation
### 1. Clone the repository
```bash
git clone https://github.com/ValldHebron-Bioinformatics/MG_NGS.git
cd MG_NGS
```
### 2. Set up and activate conda environment
```bash
conda env create -f environment.yml
conda acativate mg_ngs
```
### 3. Prepare input data
The pipeline supports FASTQ files with .fastq or .fastq.gz extensions generated through Illumina MiSeq sequencing. A path to the folder containing the reads should be provided as the first argument.

## 🚀Run
The run can be performed by typing on the command line the following command: 
```bash
bash pipeline.sh --input <INPUT_FOLDER> --output <OUTPUT_FOLDER>
```
## Citation
A research article about this workflow is currently in progress. In the meantime, please cite this GitHub repository. 
