```
#!/bin/bash
### 1. Genome Indexing
       ### Variables for running
	SLEN=74 #(1 - read length :if read 2 x 100 PE, this value is 99)
               # length of the genomic sequence around the annotated junction to constructing the splice-junctions database
	GTF="BosIndicus_003369695.gtf"             #gtf annotation file
	FNA="BosIndicus_003369695.fna"            #full path to genome fasta
	THREAD=20                                    #(Number of threads)
	INDEX="GENOME_data"                          #(Genome index folder name)
     	READS="Trim"
	MAPPING="StarMapping_RG"
	### Runing
        #mkdir -p $INDEX/star
        #STAR --runMode genomeGenerate -runThreadN $THREAD --sjdbGTFfile $INDEX/$GTF --genomeDir $(pwd)/$INDEX/star --genomeFastaFiles $INDEX/$FNA

#### 2. Rsem reference preparation 
	#mkdir -p $INDEX/rsem
	#rsem-prepare-reference --gtf $INDEX/$GTF $INDEX/$FNA $INDEX/rsem/rsem

#### 3. Read mapping with STAR (2-pass mode)
	mkdir $MAPPING
	## TO run first pass mapping 
	for i in $READS/*_R1.fq.gz
	do 
          Basename=$(basename "${i%_R1.fq.gz*}"); R1=$i; R2=$READS/$Basename"_R2.fq.gz"; echo $Basename $R1 $R2
	  STAR --genomeDir $INDEX/star --sjdbGTFfile $INDEX/$GTF --readFilesIn $R1 $R2 --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate \
	  --outFilterMultimapNmax 10 --outSAMunmapped Within --quantMode TranscriptomeSAM GeneCounts --twopassMode Basic --runThreadN $THREAD \
	  --outFileNamePrefix $MAPPING/$Basename --sjdbOverhang 100 --outSAMattrRGline ID:$Basename PL:illumina PU:$Basename"-201710" LIB:KAPA SM:$Basename LB:Basename"-3RNAseq"
	done
<<Comment

#### 4. Estimate expression from pre-computed STAR alignments
	# $1 == STAR alignments bam file # $2 == name of STAR index
	
	## To run RSEM
	#for i in $MAPPING/*Aligned.toTranscriptome.out.bam
	#do 
	#  Basename=$(basename "${i%Aligned.toTranscriptome.out.bam}"); echo $Basename $i
	#  mkdir -p RSEM/$Basename
        #  rsem-calculate-expression --bam --no-bam-output -p $THREAD --paired-end --forward-prob 1 $i $INDEX/rsem/rsem RSEM/$Basename/resem >&RSEM/$Basename/rsem.log
	#done

### 5. Renaming of files
	cd RSEM
	rm *.results *.out
	ls|while read folder; do echo $folder; cp $folder/resem.genes.results $folder".genes.results"; \
        cp $folder/resem.isoforms.results $folder".isoforms.results"; done

## 6. Gene and isoform matrix generation
	GeneSamples=`ls|grep "genes.results"|tr "\n" " "`;
	IsoformsSamples=`ls|grep "isoforms.results"|tr "\n" " "`;

	echo "Gene data matrix construction start "
	rsem-generate-data-matrix $GeneSamples >RSEM_genes_results1.out
	rsem-generate-data-matrix $IsoformsSamples >RSEM_isoforms_results1.out
	
	`cat RSEM_genes_results1.out|head -n 1|sed 's/.genes.results"//g;s/"//g;s/^\t/Genes\t/' >GeneHeader.txt`
	`cat RSEM_isoforms_results1.out|head -n 1|sed 's/.isoforms.results"//g;s/"//g;s/^\t/Transcripts\t/' >IsoformHeader.txt`

	cat GeneHeader.txt RSEM_genes_results1.out|grep -v ".results"|sed 's/"//g' >RSEM_genes_results.out
        cat IsoformHeader.txt RSEM_isoforms_results1.out|grep -v "results"|sed 's/"//g' >RSEM_isofroms_results.out

	rm RSEM_genes_results1.out RSEM_isoforms_results1.out GeneHeader.txt IsoformHeader.txt

Comment

### Variant calling
ls StarMapping_RG/*Aligned.sortedByCoord.out.bam >Bam.list
freebayes -f BosIndicus_003369695.fna -C 5 -L Bam.list >Jersey_Kashmiri.vcf



#--genomeDir   # path to the directory where genome files are stored.
#--sjdbGTFfile # path to the GTF file with annotations.
#--readFilesIn # paths to files that contain input read1 (and read2 if PE sequencing).
#--readFilesCommand # command line to execute for each of the input file. For example: zcat to uncompress .gz files.
#--outSAMtype # type of output, i.e. SAM or BAM.
#--outFilterMultimapNmax # max number of multiple alignments allowed for a read: if exceeded, the read is considered unmapped。 Default is 10.
#--outSAMunmapped # output of unmapped reads in the SAM format, None or Within SAM file.
#--quantMode # types of quantification requested, i.e. GeneCounts(output ReadsPerGene.out.tab) or TranscriptomeSAM(output Aligned.toTranscriptome.out.bam). The counts from **'GeneCounts'** coincide with those produced by htseq-count with default parameters.
#--twopassMode # 2-pass mapping mode. In the first pass, the novel junctions are detected and inserted into the genome indices. In the second pass, all reads will be re-mapped using annotated (from the GTF file) and novel (detected in the first pass) junctions. While this doubles the run time, it significantly increases sensitivity to novel splice junctions.
#--runThreadN # number of threads to run STAR.
#--outFileNamePrefix # output files name prefix.
#--sjdbOverhang 100 # read length - 1

```



cd $RNA_HOME/expression/kallisto

paste */abundance.tsv | cut -f 1,2,5,10,15,20,25,30 > transcript_tpms_all_samples.tsv

ls -1 */abundance.tsv | perl -ne 'chomp $_; if ($_ =~ /(\S+)\/abundance\.tsv/){print "\t$1"}' | perl -ne 'print "target_id\tlength$_\n"' > header.tsv

cat header.tsv transcript_tpms_all_samples.tsv | grep -v "tpm" > transcript_tpms_all_samples.tsv2

mv transcript_tpms_all_samples.tsv2 transcript_tpms_all_samples.tsv

rm -f header.tsv