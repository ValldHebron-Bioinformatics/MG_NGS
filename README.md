# MG_NGS
This Bash-based pipeline is intended for antimicrobial resistance analysis and molecular typing of _Mycoplasma genitalium_ samples from NGS FASTQ files. The mission of this project is to integrate both resistance and squence typing into one single workflow, to obtain all necessary data for _M. genitalium_ epidemiological surveillance. Therefore, it is designed to perform sequence analysis of _gyrA_, _gyrB_, _parC_, _parE_, _rplD_, _rplV_ and _rrl_ amplicons. 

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
```
git clone 



conda env create -f environment.yml
conda acativate mg_ngs


PROJECT FOLDER must contain READS folder with FASTQ files

bash pipeline.sh PROJECT FOLDER
