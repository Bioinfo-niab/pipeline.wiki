```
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

```


bowtie -q -v 0 -p 30 -S -a -m 50 --sam-RG ID:Cr-Bc_C1_Uniq_for_CR_FG