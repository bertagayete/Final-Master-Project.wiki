## 1. Downloading open data from SRA

We downloaded genomic data from two different projects: [PRJNA612486](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA612486) (endometriosis cases) and [PRJNA728520](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA728520) (controls). We used the [SRA Toolkit](https://github.com/ncbi/sra-tools/wiki/02.-Installing-SRA-Toolkit) to download the data from SRA. 

```bash
prefetch <RUN ID>
cd <RUN ID>
fastq-dump --gzip <RUN ID>.sra . --split-files
```
The data was downloaded in FASTQ format.

The selected samples were:
<html>
<body>
<!--StartFragment--><google-sheets-html-origin><!--td {border: 1px solid #cccccc;}br {mso-data-placement:same-cell;}-->

STATUS | RUN ID | Age
-- | -- | --
Control | SRR14478011 | 33
Control | SRR14478014 | 31
Control | SRR14478018 | 40
Control | SRR14478020 | 32
Control | SRR14478026 | 27
Control | SRR14478041 | 36
Control | SRR14478042 | 32
Control | SRR14478044 | 29
Control | SRR14478047 | 42
Control | SRR14478050 | 41
Control | SRR14478053 | 40
Control | SRR14478054 | 41
Control | SRR14478062 | 36
Control | SRR14478068 | 36
Control | SRR14478072 | 34
Endometriosis | SRR11304582 | 31
Endometriosis | SRR11304583 | 25
Endometriosis | SRR11304584 | 29
Endometriosis | SRR11304585 | 32
Endometriosis | SRR11304586 | 34
Endometriosis | SRR11304587 | 26
Endometriosis | SRR11304589 | 30
Endometriosis | SRR11304590 | 27
Endometriosis | SRR11304591 | 35

<!--EndFragment-->
</body>
</html>

## 2. Variant calling

We used the software GINO, which performs the alignment using the Burrows-Wheeler Alignment Tool and the variant calling using the HaplotypeCaller of GATK.

The bed file used for the endometriosis samples was the SureSelect Human All Exon V7 (Agilent). XXXXXXX

```bash
docker run --rm -v /media/sequentia/sdb1/visitor12/gino/:/gino/ \
-v /media/sequentia/sdb1/visitor12/REFERENCE/hg19/:/task/in/reference/\ 
-v /media/sequentia/sdb1/visitor12/SRRXXXX/:/task/out/ -v /media/sequentia/synology_backup/asquitieri/:/task/NAS/ \
-v /media/sequentia/synology_backup/asquitieri/SNP/:/task/in/SNP/ \
-v /media/sequentia/sdb1/visitor12/bed_files/:/task/bed/ f465d27ce9bd \
python3 /gino/germline/gino.py calling -f /task/out/SRRXXXXXX.fastq.gz /task/out/SRRXXXXXX_2.fastq.gz \
--bed /task/bed/XXXXXXXXX.bed --bed-annot /task/bed/XXXXXXXXXXXX.bed   --genome hg19 --sequencing TS -p MACROGEN
```

## 3. PRS Calculation

```bash
# Convert vcf to plink binary files (.bim/.bed/.fam)
for folder in "${folders[@]}"; do .././plink --vcf ./$folder/$folder.vcf --keep-allele-order --make-bed --out ./$folder/"$folder"; done

# Fill missing values
for folder in "${folders[@]}"; do .././plink --bfile ./$folder/"$folder" --set-missing-var-ids @:# --make-bed --keep-allele-order --out ./$folder/"$folder"_filled; done

# Calculate allele frequencies
for folder in "${folders[@]}"; do .././plink2 --bfile ./$folder/"$folder"_filled --freq --out ./$folder/freq; done

# Match variants
for folder in "${folders[@]}"; do match_variants -d "$folder"_filled -s /media/sequentia/sdb1/visitor12/PRS_Results/PGS001866_combined.txt -t ./$folder/"$folder"_filled.bim --min_overlap 0.00 --outdir ./$folder/PGS001866/; done

# Calculate score
for folder in "${folders[@]}"; do .././plink2 --score ./$folder/PGS001866/"$folder"-filled_ALL_additive_0.scorefile.gz --bfile ./$folder/"$folder"_filled --read-freq ./$folder/freq.afreq --out ./$folder/PGS001866/plink2; done
```


## 4. PCA

To perform a PCA, first we need to merge all the vcf files of all the samples
```bash
bgzip -c SRRXXXXXXX.vcf > SRRXXXXXXXXXX.vcf.gz 
bcftools index SRRXXXXXXXXXX.vcf.gz

# To obtain the list of files to merge
ls *.vcf.gz | split - files
cat filesaa |tr '\n' ' '

bcftools merge <list_of_files_to_be_merged> > merged.vcf
.././plink --vcf merged.vcf --keep-allele-order --make-bed --out merged
../.././plink --bfile merged --genome --out merged_GIBD
../.././plink --bfile merged --cluster --read-genome merged_GIBD.genome --mds-plot 4 --K 2 --out strat
```

```r
strat <- read.table("PCA.txt", header=T)
strat$pheno<-c(rep("endo",9),rep("control",15))
ggplot(strat, aes(x=C1, y=C2)) + geom_point(aes(colour = factor(pheno))) + 
  xlab("PC1") + ylab("PC2") + theme_classic() +
  scale_color_manual(values = c("salmon","coral4"), name = "Status", labels = c("Control", "Endo"))
```
