# How to download scRNA-seq data from Wu et al. 2021
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl/GSE176078%5FWu%5Fetal%5F2021%5FBRCA%5FscRNASeq%2Etar%2Egz \
&& tar -xzf GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz && \
md5sum GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz > checksums.md5