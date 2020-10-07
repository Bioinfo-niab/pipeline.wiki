##1. Peptide prediction from transcriptome
#TransDecoder.LongOrfs -t target_transcripts.fasta
#TransDecoder.Predict -t target_transcripts.fasta 

## gff to gtf
#gffread Kerno_Transcriptome/Kernotranscripts.fa.transdecoder.gff3 -T -o Kerno_Transcriptome/Kernotranscripts.fa.transdecoder.gtf


## Hisat2 genome indexing
#hisat2 -p 8 Transciprtome.fa index_name

## Hisat2 mapping
find Trim/ -name "*.fq.gz"|grep "R1"|sort|while read FW 
 do 
	RV=$(echo $FW|sed 's/_R1_/_R2_/'); 
	FILEBASE=$(basename "${FW%R1_001.fastq.gz}")
	Sample=$(echo $FILEBASE|cut -d "-" -f 1)
	echo -e "R1="$FW"\tR2="$RV"\t"SampleName:$Sample
	hisat2 --phred33 -p 8 --qc-filter -x Kerno_Transcriptome/KernoTranscriptome -1 $FW -2 $RV |samtools view -@ 8 -bS - |samtools sort -@ 8 -O BAM -o Mapping/$Sample"_sorted.bam"
done 

## Hisat2 mapping statistics
samstat Mapping/*.bam >SAMstat.out 2>&1

## Quantification of samples
featureCounts -T 6 -t CDS -g transcript_id -F GTF -a Kerno_Transcriptome/Kernotranscripts.fa.transdecoder.gtf -o Kerno_featureCounts.txt Mapping/*.bam 2>&1 



#####################################################################################################################
Differential Expression analysis
There are plenty of R Bioconductor tools available for differential expression (DE) analysis (eg., edgeR, DESeq2, DEGSeq, EBSeq etc.,). Here we are going to use classic DE tool edgeR.
Preparing files for DE
Prepare design matrix: Prepare a plain text file with,
1) First column (samples) containing infromation about the column/samples names from the quantification file we generated using featureCounts.
2) Next column (labels) in design matrix can be optional or just have some extra infromation.
3) Third column (condition) containing name of sample groups. Example, 'WT_1' and 'WT_2' we are going to use as one group called 'control'. This column is very important because you are going to tell edgeR that which samples belong to which group.

```		
samples	labels	condition
WT_1	control1	control
WT_2	control2	control
DEANR1KD_1	DEANR1KD1	DEANR1
DEANR1KD_2	DEANR1KD2	DEANR1
FOXA2KD_1	FOXA2KD1	FOXA2
FOXA2KD_2	FOXA2KD2	FOXA2		
```		

Prepare quantification table: From the quantification table, we will have lot of information which will not be required in next steps. We have to remove those extra columns and just create a matrix with the required information.

	
$$ cat /data1/santhilal/rnaseq_analysis/quantification/hg38_ensembl_GRCh38.87_counts.txt | grep -v "^#" | cut -f1,7,8,9,10,11,12 | sed '1d' | sed '1i\Geneid\tWT1_1\tWT1_2\tDEANR1KD_1\tDEANR1KD_2\tFOXA2KD_1\tFOXA2KD_2' > /data1/santhilal/rnaseq_analysis/quantification/hg38_ensembl_GRCh38.87_counts.matrix
	

Prepare annotation table: Make a gene-wise table from downloaded GTF ('/data1/santhilal/rnaseq_analysis/annotation/Homo_sapiens.GRCh38.87.gtf') as explained in the Main assignment 2 and save it to the directory '/data1/santhilal/rnaseq_analysis/annotation/' with name 'Homo_sapiens.GRCh38.87_gene_annotation.txt'.

edgeR analysis
Now we are ready for performing differential expression analysis. To start with, we first need to start R session from your terminal and, install and load edgeR package as shown below. Since edgeR is an bioconductor package, we need to follow installation instructions from bioconductor repository.
Instruction: You need to just copy paste the command between '<<' and '#'. Example form the below command, the portion maked in red is the actual command you have to copy and paste it in your R terminal. The text after '#' is just description of the command for your understanding.


$$ R
## try http:// if https:// URLs are not supported
>> source("https://bioconductor.org/biocLite.R") # Connecting repository
>> biocLite("edgeR") # Installing
>> library("edgeR") # Loading installed edgeR libraries

Load your design matrix to a variable 'mydesign' and your quantification table in 'x' variable. Remember we prepared an annotation table using GTF, load that into 'dbs' variable. Final thing is specifying the path where your outputs from edgeR to be saved (in this case the 'outpath' will have path stored in the variable). In the following commands,

- header=T means, header is TRUE and it takes first line from the file as header/table-header. Alternate representation is header=TRUE.
- sep="\t" means, in the file each columns are separated with TAB delimitation.
- row.names=1 means, considering first column as rownames (Require to mention for edgeR analysis).



>> mydesign <- read.table("/data1/santhilal/rnaseq_analysis/DE/exp_design.txt", header=T, sep="\t")
>> x <- read.table("./data1/santhilal/rnaseq_analysis/quantification/hg38_ensembl_GRCh38.87_counts.matrix", header=T, sep="\t", row.names=1)
>> dbs <- read.table("/data1/santhilal/rnaseq_analysis/annotation/Homo_sapiens.GRCh38.87_gene_annotation.txt", header=T, sep="\t")
>> outpath <- "/data1/santhilal/rnaseq_analysis/DE/"

Check if the above variables are created properly by using 'ls()'. Next check the contents of the variables just by typing the variables names you created above (if the variable has huge data, do not print everything instead you can just print first ten entries using head).


>> ls()
>> mydesign
>> head(x)
>> head(dbs)
>> outpath

Give information about the groups to edgeR along with loaded counts matrix.


>> group <- factor(mydesign$condition)
>> d <- DGEList(counts=x, group=group)

Normalizing reads to counts per million (CPM) and filtering the genes by keeping only the genes with CPM > 5 in atleast one sample (prominantly expressed in atleast one sample). We should be carefull in choosing this because if you are analyzing for non-coding RNAs, this value (cpm>5) is too high. Since our aim in this exercise is to get only top significantly expressed protein-coding genes, we are using more stringent criteria.



>> dim(d)
>> keep <- rowSums(cpm(d)>5) >= 1
>> d <- d[keep,]
>> dim(d)
>> d$samples$lib.size <- colSums(d$counts)

Dispersion estimates between samples (even within group) and between groups. This estimate is important for edgeR to calculate the differential expression because it gives information about how close or how variable the samples or groups. Read more about dispersion on page 44 of edgeR user guide.



>> d <- calcNormFactors(d)
>> d1 <- estimateCommonDisp(d, verbose=T)
>> d1 <- estimateTagwiseDisp(d1)

## Plotting correlation of samples with normalized counts

	
>> png(paste0(outpath,"sample_correlation.png"))
>> pheatmap(cor(log2(cpm(d)+1)), main="SampleCorrelation")
>> dev.off()

## Plotting library sizes of samples (Total number of sequenced reads assigned to all genes from the GTF file)


>> png(paste0(outpath,"sample_librarySizes.png"))
>> barplot(d$samples$lib.size,las=2,names=colnames(d),cex.names=0.6,horiz=T,main="LibrarySizes")
>> dev.off()

## Differential expression between WT and DEANR1



>> et <- exactTest(d1, pair=c("control","DEANR1")) # Testing for differential expression betwee groups
>> res <- topTags(et, n=length(et)) # Extracting differentially expressed genes (if you just specify, topTags(et) will give you first ten DEGs)
>> res$table[,"Geneid"] <- rownames(res$table) # making rownames of the results to be first column of the results with column name 'Geneid' (easy for saving) 
>> colnames(res$table) # Checking the columns of results
>> resF <- res$table[,c("Geneid","logFC","logCPM","PValue","FDR")]  # Storing selective columns to a variable 'resF'

Annotating significant genes
We are now ready to merge our 'dbs' with information from GTF and DE results. The resulting table will have all information about genes from GTF with staus of differential expression (statistics generated by edgeR).


>> annotated <- merge( dbs, resF, by='Geneid')

Saving DE results
## Saving complete DE analysis without any filtering. Usually the DE analysis is filtered based on 'FDR' and 'logFC' cutoff.



>> write.table(annotated,paste0(outpath,"DEANR1/DEANR1_DEGs_annotated.txt"), sep="\t", quote=F,row.names=F)

## Saving normalized read counts (counts per million) for all samples

	
	
>> nc <- cpm(d1$counts, normalized.lib.sizes=FALSE) # Normalization
>> nc <- cbind(rownames(nc),nc) # converting rownames ('Geneid') into first column of 'nc', it will be useful for annotation.
>> colnames(nc)[1] <- "Geneid" # Naming the first column as 'Geneid'
>> nc_annotated <- merge( dbs, nc, by='Geneid') # Merging 'dbs' and 'nc' by matching column 'Geneid' 
>> write.table(nc_annotated,paste0(outpath,"normalized_cpm.txt"), sep="\t", quote=F,row.names=FALSE)

Filtering significant gene list
Now we try to filter the differentially expressed genes using log2fold change >= 1 and FDR<=0.05. In case of log2fold change we also need to get negative fold change values (downregulated genes). To achieve this we are going to tell R to convert the values in column 'annotated$logFC' to absolute values (abs) and then filter the genes having >=1 absolute log2fold change. In this way you will get all up- and downregulated genes.
Note: In simple term absolute value means converting all values to positive, abs(-1)=1 and abs(+1)=1. # Filtered with log-fold change >=1 and FDR < 0.05 (all classes of genes and transcripts)



>> annotated_filt <- subset(annotated,abs(annotated$logFC)>=1 & annotated$FDR<=0.01)
>> write.table(annotated_filt,paste0(outpath,"DEANR1/DEANR1_DEGs_annotated_filtered_all.txt"), sep="\t", quote=F,row.names=F)

# Filtered with log-fold change >=1 amd FDR < 0.05 (only protein coding)



>> annotated_filt_pc <- subset(annotated,abs(annotated$logFC)>=1 & annotated$FDR<=0.01 & annotated$Class=="protein_coding")
>> write.table(annotated_filt_pc,paste0(outpath,"DEANR1/DEANR1_DEGs_annotated_filtered_PC.txt"), sep="\t", quote=F,row.names=F)

Differential Expression summary


>> summary(annotated_filt$Class)




