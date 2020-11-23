### Kraken installation
```
wget http://github.com/DerrickWood/kraken2/archive/v2.0.8-beta.tar.gz
tar -xvzf v2.0.8-beta.tar.gz
cd /kraken2-2.0.8-beta
./install_kraken2.sh /home/sandeep/bin/  
```

### Database generation
```
Kraken requires a database that stores the information about the known sequences that you’re querying against. A Kraken database is a directory containing at least 4 files:

    database.kdb: Contains the k-mer to taxon mappings
    database.idx: Contains minimizer offset locations in database.kdb
    taxonomy/nodes.dmp: Taxonomy tree structure + ranks
    taxonomy/names.dmp: Taxonomy names


#standard database
kraken-build --standard --db $DBNAME ;Note: requires 400 GB space

# Custome library e.g. fungi
kraken-build --download-taxonomy --db $DBNAME
kraken2-build --download-taxonomy --db fungi

kraken2-build --download-library fungi --db Fungi --threads 10
kraken2-build --build --db Fungi : Fungi folder contains library  taxonomy sub-folder

```
### Running Kraken
kraken2 --paired Trim/Cr-Cr_AC1_R1_trim.fq Trim/Cr-Cr_AC1_R2_trim.fq --db /data/DATABASE/minikraken2_v2_8GB_201904/ --classified-out Cr-Cr_AC1#.fq --output Cr-Cr_AC


https://learn.gencore.bio.nyu.edu/metgenomics/shotgun-metagenomics/taxonomic-classification/

kraken --threads 4 \
--preload \
--fastq-input \
--output kraken.out.txt \
--db minikraken_20141208 \
kneaddata_output/SRR5813385.subset_kneaddata.trimmed.fastq

ktImportTaxonomy -o kraken.krona.html -t 3 -s 4 kraken.out.txt
You can specify which columns hold the identifier and the score, using the ‘-t’ and ‘-s’ respectively. 