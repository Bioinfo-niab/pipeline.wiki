### Kraken installation
```
wget http://github.com/DerrickWood/kraken2/archive/v2.0.8-beta.tar.gz
tar -xvzf v2.0.8-beta.tar.gz
cd /kraken2-2.0.8-beta
./install_kraken2.sh /home/sandeep/bin/  
```

### Database generation
```
#standard database
kraken-build --standard --db $DBNAME ;Note: requires 400 GB space

# Custome library e.g. fungi
kraken-build --download-taxonomy --db $DBNAME
kraken2-build --download-taxonomy --db fungi

kraken2-build --download-library fungi --db Fungi --threads 10
kraken2-build --build --db Fungi --threads 10

```
kraken2 --paired Trim/Cr-Cr_AC