### Run ShortStack for mapping and denovo miRNA prediction

```
## Botrytis_cinerea.ASM83294v1.dna_rm.toplevel.fa
BeforeContact=`ls /home/sandeep/Mukesh/Uniq_FQ_Id_BC|grep "fq"|grep "Cr-Bc"|grep -v "_AC"|while read line; do echo "/home/sandeep/Mukesh/Uniq_FQ_Id_BC/"$line; done|tr "\n" " "`
AfterContact=`ls /home/sandeep/Mukesh/Uniq_FQ_Id_BC|grep "fq"|grep "Cr-Bc"|grep "_AC"|while read line; do echo "/home/sandeep/Mukesh/Uniq_FQ_Id_BC/"$line; done|tr "\n" " "`
perl ShortStack --readfile $BeforeContact --genomefile Genome/Botrytis_cinerea.ASM83294v1.dna_rm.toplevel.fa --mismatches 0 --foldsize 1000 --dicermin 18 --dicermax 35 --pad 200 --mincov 5.0rpmm --outdir BeforeContact_BC --bowtie_cores 30 --sort_mem 100G
perl ShortStack --readfile $AfterContact --genomefile Genome/Botrytis_cinerea.ASM83294v1.dna_rm.toplevel.fa --mismatches 0 --foldsize 1000 --dicermin 18 --dicermax 35 --pad 200 --mincov 5.0rpmm --outdir AfterContact_BC --bowtie_cores 30 --sort_mem 100G

### CrosV2genome.fasta
BeforeContact=`ls /home/sandeep/Mukesh/Uniq_FQ_Id_ForCR|grep "fq"|grep "Cr-Bc"|grep -v "_AC"|while read line; do echo "/home/sandeep/Mukesh/Uniq_FQ_Id_ForCR/"$line; done|tr "\n" " "`
AfterContact=`ls /home/sandeep/Mukesh/Uniq_FQ_Id_ForCR|grep "fq"|grep "Cr-Bc"|grep "_AC"|while read line; do echo "/home/sandeep/Mukesh/Uniq_FQ_Id_ForCR/"$line; done|tr "\n" " "`
perl ShortStack --readfile $BeforeContact --genomefile Genome/CrosV2genome.fasta --mismatches 0 --foldsize 1000 --dicermin 18 --dicermax 35 --pad 200 --mincov 5.0rpmm --outdir BeforeContact_CR --bowtie_cores 30 --sort_mem 200G
perl ShortStack --readfile $AfterContact --genomefile Genome/CrosV2genome.fasta --mismatches 0 --foldsize 1000 --dicermin 18 --dicermax 35 --pad 200 --mincov 5.0rpmm --outdir AfterContact_CR --bowtie_cores 30 --sort_mem 200G

```
### Reference based prediction of small RNA through gff coordinates
```` 
1. Coordinate generation  for genomes 
#!/usr/bin/bash
Genome="Botrytis_cinerea.ASM83294v1.dna_rm.toplevel.fa"
Gff="Botrytis_cinerea.ASM83294v1.46.gff3"
base=`echo $Gff|cut -d "." -f 1`

## Removing  old files
rm *bed *loci

## extract chromosome-wise genome size extraction
cat $Genome|grep \>|cut -d ":" -f 4-6|sed 's/:/\t/g' >$base"_ChromSizes.bed"

## sorting of gff file on the basiis of column 1 4,5
cat $Gff| grep -v "Rothamsted Research\|chromosome"|awk '$1 ~ /^#/ {print $0;next} {print $0 | "sort -k1,1 -k4,4n -k5,5n"}' > $base"_sorted.gff"
cat $base"_sorted.gff"|cut -f 3|sort|uniq|grep -v "#"|egrep "CDS|exon|RNA|UTR" >$base"_feature.txt"
cat $base"_feature.txt"|sort|while read line; do echo $line;  cat $base"_sorted.gff"|awk -v a="$line" '{if($3==a) print $0}'|cut -f 1,4,5,9|sed 's/\t/:/;s/\t/-/' >$base"_"$line".loci"; done

## Extraction of intergenic coordinates
bedtools complement -i  $base"_sorted.gff" -g $base"_ChromSizes.bed"|sed 's/\t/:/;s/\t/-/' >$base"_intergenic_sorted.bed"

## Extraction of exon coordinates
cat $base"_sorted.gff"|awk '$1 ~ /^#/ {print $0;next} {if ($3 == "exon") print $1, $4-1, $5}'|grep -v "#" >$base"_exon_sorted.bed"

# sorting of exon and intergenic region
cat $base"_exon_sorted.bed" $base"_intergenic_sorted.bed" |sort -k1,1 -k2,2n|sed 's/  */\t/g' >$base"_exon_intergenic_sorted.bed"

# extraction of intron cordinate
bedtools complement -i $base"_exon_intergenic_sorted.bed" -g $base"_ChromSizes.bed" |sed 's/\t/:/;s/\t/-/' >$base"_intron_sorted.bed"

rm -rf $base"_Feature"
mkdir $base"_Feature"
cat $base"_lnc_RNA.loci" $base"_snRNA.loci" $base"_snoRNA.loci" $base"_lnc_RNA.loci" $base"_ncRNA_gene.loci" \
$base"_RNase_MRP_RNA.loci" $base"_RNase_P_RNA.loci" $base"_SRP_RNA.loci" > $base"_Feature"/$base"_noncoding.loci"

mv $base"_intron_sorted.bed" $base"_Feature"/$base"_intron.loci"
mv $base"_intergenic_sorted.bed" $base"_Feature"/$base"_intergenic.loci"
mv $base"_"CDS".loci" $base"_"exon".loci" $base"_"five_prime_UTR".loci" $base"_"three_prime_UTR".loci" $base"_Feature"
mv $base"_"tRNA".loci" $base"_"rRNA".loci" $base"_Feature"

rm *loci
rm $base"_exon_intergenic_sorted.bed" $base"_ChromSizes.bed" $base"_sorted.gff" $base"_feature.txt" $base"_exon_sorted.bed"


2. Running of shortStack with reference loci 
#!/usr/bin/bash
rm -rf CDS exon five_prime_UTR intergenic intron noncoding rRNA three_prime_UTR tRNA Summary.txt
ls |grep "loci"|while read line; do
base=`echo $line|sed 's/.loci//'|cut -d "_" -f 3-`; echo -e $line"\t"$base;
perl ../ShortStack --bamfile merged_alignments.bam --genomefile ../Genome/Fusarium_graminearum.RR1.dna_rm.toplevel.fa --mismatches 0 --foldsize 1000 --dicermin 18 \
--dicermax 35 --pad 200 --mincov 5.0rpmm --outdir $base --locifile $line;
done

find  -name "Results.txt"|while read file; do base=`echo $file|cut -d "/" -f 2`; echo -e $file"\t"$base;
cat $file|awk '{if(($13 !~/N1/) && ($13 !~ /N9/) && ($13 !~ /N10/) && ($13 !~ /N2/)) print $0}' >$base"_Results.txt"
count=`cat $base"_Results.txt"|grep -v "#"|wc -l`
echo -e $file"\t"$count >>Summary.txt;
done

 ```