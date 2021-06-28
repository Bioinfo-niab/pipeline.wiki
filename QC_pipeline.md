## 1. Creation of project ##############
	#mkdir -p -v Raw Trim FastQC/FastQC_Raw FastQC/FastQC_Trim   		# FastQC
	#mkdir -p -v MultiQC/MultiQC_Raw MultiQC/MultiQC_Trim 			# multiQC
	#mkdir -p -v Assembly/Assem_run1 Assembly/Assem_run2			# Assembly
	#mkdir -p -v Analysis/Blast_Analysis/Pfam Analysis/KEGG Analysis/GO	# annotation



## 2. Download data from EBI/NCBI ###########
	#wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR358/001/SRR3588711/SRR3588711_1.fastq.gz -P Raw
	#wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR358/001/SRR3588711/SRR3588711_2.fastq.gz -P Raw
	# For large data download: create a file url and put all download link in file (one url in one line) and use option -f -i
	#wget -i url.txt -P Raw



## 3. Qaulity assessment  ################

	# FastQC of data (Check fastqc availbility from terminal just typing fastqc)
	#fastqc -o FastQC/FastQC_Raw Raw/*.gz -t 24 #  use -t: number of processer

	# To generate summary file by MultiQC tool (Check fastqc availbility from terminal just typing fastqc)
	#multiqc FastQC/FastQC_Raw -o MultiQC/MultiQC_Raw

	# Check FastQC and MultiQC summary files in respective folders


## 4. rRNA sorting Control ########### 
	: <<'END_COMMENT'
	# Quality control by trimmomatics software
	mkdir SortmeRNA
	find Raw/ -name "*_001.fastq.gz"|sort|while read FW 
	do 
		read RV 
		FILEBASE=$(basename "${FW%_1.fastq.gz}")
		Sample=$(echo $FILEBASE|cut -d "_" -f 1-2)
		echo -e "R1="$FW"\tR2="$RV "\t" $FILEBASE "\t Sample name=" $Sample
		bash ./sortmerna.sh $FW $RV ;
	done


## 5a. noncoding RNA Control ########### 
	# bowtie2-build Plant_noncodingRNA1.txt Noncoding
	 mkdir Mapping Unmapped FilteredRead_mRNA FilteredRead_SRNA

	find SortmeRNA/ -name "*.fq.gz"|grep -v "hits\|log"|sort|while read FW
	do
		read RV
		echo -e "R1="$FW"\tR2="$RV
		FILEBASE=$(basename "${FW%_1.fq.gz}")

		## Read mapping by bowtie2
		echo -e "bowtie2 -x Noncoding -1 $FW -2 $RV -S Mapping/$FILEBASE".sam" -p 20 --local  2>"$FILEBASE-bowtie2""
		bowtie2 -x Noncoding -1 $FW -2 $RV -S Mapping/$FILEBASE".sam" -p 10 --local  2>"$FILEBASE-bowtie2"


		## SAM TO BAM
		echo "samtools view -S Mapping/$FILEBASE".sam" -f 4 -b -o Unmapping/$FILEBASE".bam""
		samtools view -S Mapping/$FILEBASE".sam" -f 4 -b -o Unmapped/$FILEBASE".bam"
		samtools view -S Mapping/$FILEBASE".sam" -F 4 -b -o SRNA/$FILEBASE".bam"
		rm Mapping/$FILEBASE".sam"


		## BAM TO filter unmapped BAM
		#echo "samtools view -bS Mapping/$FILEBASE".sam" -f 4 Unmapped/$FILEBASE".bam""
		#samtools view  Mapping/$FILEBASE".bam" -f 4 Unmapped/$FILEBASE".bam"

		
		# Fastq read extraction from unmapped read
		echo "samtools fastq Unmapped/$FILEBASE".bam" -1 FilteredRead_SRNA/$FILEBASE"_R1.fq" -2 FilteredRead_SRNA/$FILEBASE"_R2.fq" "
		samtools fastq Unmapped/$FILEBASE".bam" -1 FilteredRead_mRNA/$FILEBASE"_R1.fq" -2 FilteredRead_mRNA/$FILEBASE"_R2.fq" 
		samtools fastq SRNA/$FILEBASE".bam" -1 FilteredRead_SRNA/$FILEBASE"_R1.fq" -2 FilteredRead_SRNA/$FILEBASE"_R2.fq" 

	done
	## 
	
## 5b formatting of reads 
	mkdir FilteredRead_mRNA_reads
	find FilteredRead_mRNA -name "*R1*"|while read file; do FILEBASE=$(basename "${file%.fq}");  echo $FILEBASE; cat $file|paste - - - -|sed 's/\t/ 1:N:0:TAATGCGC+CAGGACGT\t/;s/\t/\n/g'>FilteredRead_mRNA_reads/$FILEBASE".fq";done 

	find FilteredRead_mRNA -name "*R2*"|while read file; do FILEBASE=$(basename "${file%.fq}");  echo $FILEBASE; cat $file|paste - - - -|sed 's/\t/ 2:N:0:TAATGCGC+CAGGACGT\t/;s/\t/\n/g'>FilteredRead_mRNA_reads/$FILEBASE".fq";done 


## 4. Qaulity Control ########### 

	# Quality control by trimmomatics software
	find FilteredRead_mRNA_reads/ -name "*.fq.gz"|sort|while read FW 
	do 
		read RV 
		FILEBASE=$(basename "${FW%-sortmerna_R1.fq.gz}")
		Sample=$(echo $FILEBASE|cut -d "_" -f 1-2)
		echo -e "R1="$FW"\tR2="$RV "\t" $FILEBASE "\t Sample name=" $Sample
		java -jar /bioinfo/Trimmomatic-0.36/trimmomatic-0.36.jar PE $FW $RV \
		"Trim1/$Sample-SortmeRNAtrim_1.fq.gz" "Trim1/$Sample-SortmeRNAtrim-unpaired_1.fq.gz" \
      		"Trim1/$Sample-SortmeRNAtrim_2.fq.gz" "Trim1/$Sample-SortmeRNAtrim-unpaired_2.fq.gz"  \
      		ILLUMINACLIP:"/bioinfo/Trimmomatic-0.36/adapters/TruSeq3-PE-2.fa":2:30:10 \
      		SLIDINGWINDOW:5:20 MINLEN:50 2> "$Sample-timmomatic.log"
	done

	mkdir -p Trim1 FastQC1/FastQC_Trim MultiQC1/MultiQC_Trim
	# Comprehensive report generation for trim reads
	fastqc -o FastQC1/FastQC_Trim Trim1/*.gz -t 24 #  use -t: number of processer
	multiqc FastQC1/FastQC_Trim -o MultiQC1/MultiQC_Trim


## Assembly ###
	LEFT=$(find Trim1/ -name "*trim_1*"|tr "\n" ","|sed 's/,$//')
        RIGHT=$(find Trim1/ -name "*trim_2*"|tr "\n" ","|sed 's/,$//')
	echo -e $LEFT"\n"$RIGHT

 	/bioinfo/trinityrnaseq-Trinity-v2.5.0/Trinity --seqType fq --left $LEFT --right $RIGHT --CPU 24 --max_memory 256G  --full_cleanup
       /bioinfo/trinityrnaseq-Trinity-v2.5.0/Trinity --seqType fq --left $LEFT --right $RIGHT --CPU 24 --max_memory 256G --min_kmer_cov 2              --full_cleanup 
	
 ## Assembly QC
	mv trinity_out_dir.Trinity.fasta Trinity.fasta
	mv trinity_out_dir.Trinity.fasta.gene_trans_map Trinity.fasta.gene_trans_map

## Statiscs
	/bioinfo/trinityrnaseq-Trinity-v2.5.0/util/TrinityStats.pl Trinity.fasta >Trinity.stats
       /bioinfo/trinityrnaseq-Trinity-v2.5.0/util/TrinityStats.pl Assembly/Assem_run1/Trinity.fasta >Assembly/Assem_run1/Trinity.stats

	mv trinity_out_dir.Trinity.fasta Assembly/Assem_run1/Trinity.fasta
	mv trinity_out_dir.Trinity.fasta.gene_trans_map Assembly/Assem_run1/Trinity.fasta.gene_trans_map


## Busco assembly completness
############### Solanace B
/bioinfo/BUSCO/busco/scripts/run_BUSCO.py -i Trinity.fasta -o BuscoSolaAssem2 -l /bioinfo/BUSCO/busco/v1_lineage_sets/solanaceae_odb10 -m genome -c 10

############# Whole Plant set 
/bioinfo/BUSCO/busco/scripts/run_BUSCO.py -i Trinity.fasta -o BuscoEDmbryoAssem2 -l /bioinfo/BUSCO/busco/v1_lineage_sets/embryophyta_odb10  -m genome -c 10


## SortmeRNA.sh Script ###############################
#!/bin/bash

#SORTMERNADIR="/bioinfo/sortmerna-2.1b/"
SORTMERNA_DB="/bioinfo/sortmerna-2.1b/rRNA_databases/silva-bac-16s-id90.fasta,/bioinfo/sortmerna-2.1b/index/silva-bac-16s-db:/bioinfo/sortmerna-2.1b/rRNA_databases/silva-bac-23s-id98.fasta,/bioinfo/sortmerna-2.1b/index/silva-bac-23s-db:/bioinfo/sortmerna-2.1b/rRNA_databases/silva-arc-16s-id95.fasta,/bioinfo/sortmerna-2.1b/index/silva-arc-16s-db:/bioinfo/sortmerna-2.1b/rRNA_databases/silva-arc-23s-id98.fasta,/bioinfo/sortmerna-2.1b/index/silva-arc-23s-db:/bioinfo/sortmerna-2.1b/rRNA_databases/silva-euk-18s-id95.fasta,/bioinfo/sortmerna-2.1b/index/silva-euk-18s-db:/bioinfo/sortmerna-2.1b/rRNA_databases/silva-euk-28s-id98.fasta,/bioinfo/sortmerna-2.1b/index/silva-euk-28s:/bioinfo/sortmerna-2.1b/rRNA_databases/rfam-5s-database-id98.fasta,/bioinfo/sortmerna-2.1b/index/rfam-5s-db:/bioinfo/sortmerna-2.1b/rRNA_databases/GtRNAdb-all-tRNAs.fasta,/bioinfo/sortmerna-2.1b/index/GtRNAdb-all-tRNAs"

	READ_FW="$1"
    	READ_RV="$2"
    
    	echo -e "\n ### 1. File for unzip : $READ_FW $READ_RV "
 	FILEBASE=$(basename "${READ_FW/_001.fastq.gz/}")

	#FILEBASE=$(basename "${FW%_001.fastq.gz}")
		Sample=$(echo $FILEBASE|cut -d "_" -f 1-2)


    	echo "Uncompressing FASTQ data of $Sample"
    	gunzip "$READ_FW" "$READ_RV"
  
 	READ_FW="${READ_FW%.gz}"
    	READ_RV="${READ_RV%.gz}"

    
    	echo -e "\n ### 2. Files for merged pair: $READ_FW $READ_RV for $Sample"

    	/bioinfo/sortmerna-2.1b/scripts/merge-paired-reads.sh "$READ_FW" "$READ_RV" "${Sample}_interleaved.fq"
    
    	echo -e "### 3. Running SortMeRNA for $Sample"
    	sortmerna --ref $SORTMERNA_DB --reads "${Sample}_interleaved.fq" --aligned \
    	SortmeRNA/"${Sample}-rRNA-hits" --other  "${Sample}-sortmerna" --log -a 30 -v --paired_in --fastx
    
    	echo -e "\n ### 4. Unmerging SortMeRNA filtered pairs for $Sample"
    	/bioinfo/sortmerna-2.1b/scripts/unmerge-paired-reads.sh "${Sample}-sortmerna.fq" SortmeRNA/"${Sample}-sortmerna_1.fq" SortmeRNA/"${Sample}-sortmerna_2.fq"
    
    	echo -e "\n ### 5. Doing cleanup for $Sample"
    	gzip "$READ_FW" "$READ_RV" SortmeRNA/"${Sample}-sortmerna_1.fq" SortmeRNA/"${Sample}-sortmerna_2.fq" SortmeRNA/"${Sample}-rRNA-hits.fq"
   	rm "${Sample}_interleaved.fq" "${Sample}-sortmerna.fq"

	echo -e "\n ### Ribosomal RNA sorting completed for $Sample ### \n"

