## Table of contents
- [Workflow overview](#workflow-overview)
- [1. Downloading open data from SRA](#1-downloading-open-data-from-sra)
- [2. Variant calling](#2-variant-calling)
- [3. Polygenic risk score (PRS) calculation](#3-polygenic-risk-score-prs-calculation)
- [4. Principal Component Analysis (PCA)](#4-principal-component-analysis-pca)
- [5. Manuscript Figures](#5-manuscript-figures)
- [6. Translating polygenic scores onto the absolute scale](#6-translating-polygenic-scores-onto-the-absolute-scale)

## Workflow overview 

![image](https://github.com/bertagayete/Final-Master-Project/assets/125295867/78cad25e-1347-45df-ac98-4a7c32ba4fd4)

In brief, data was downloaded from Sequence Read Archive (SRA) in FASTQ format and the scoring files were downloaded from the PGS Catalog. Variant calling files were obtained from FASTQ files and matched with the scoring files. Finally, polygenic risk scores were calculated for each sample.

## 1. Downloading open data from SRA

All data used in this project was obtained from the online and public repository SRA.

We downloaded genomic data from two different projects: [PRJNA612486](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA612486) (endometriosis cases) and [PRJNA728520](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA728520) (controls). We used the [SRA Toolkit](https://github.com/ncbi/sra-tools/wiki/02.-Installing-SRA-Toolkit) to download the data from SRA. 

```bash
export PATH=$PATH:$PWD/sratoolkit.3.0.1-ubuntu64/bin

prefetch <RUN ID>
cd <RUN ID>
fastq-dump --gzip <RUN ID>.sra . --split-files

# This step was performed for each of the 24 samples with each of the RUN IDs
```
The data was downloaded in FASTQ format.

The selected samples were:
<html>
<body>
<!--StartFragment--><google-sheets-html-origin><!--td {border: 1px solid #cccccc;}br {mso-data-placement:same-cell;}-->

STATUS | RUN ID | Age
:--: | :--: | :--:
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

We used the software GINO from Sequentia Biotech, Barcelona, to perform the alignment and the variant calling. GINO performs the alignment using the Burrows-Wheeler Alignment (BWA) Tool and the variant calling using the HaplotypeCaller of GATK.

The bed file used for the endometriosis samples was the Agilent SureSelect Human All Exon V7 modified by adding the genomic positions of the score. Besides, the bed file used for the control samples was the Agilent SureSelect Human All Exon V6.

```bash
# Download GINO image from a repository
docker pull gino:latest

# Run docker and gino.py by providing the FASTQ files, the bed file, and reference genome files
# This step was performed for each of the 24 samples
docker run --rm -v /path/to/gino/:/gino/ \
-v /path/to/REFERENCE/:/task/in/reference/\ 
-v /path/to/FASTQ:/task/out/ 
-v /path/to/backup/:/task/NAS/ \
-v /path/to/DATABASES/:/task/in/SNP/ \
-v /path/to/bed_files/:/task/bed/ f465d27ce9bd \
python3 /gino/germline/gino.py calling -f /task/out/SRRXXXXXX.fastq.gz /task/out/SRRXXXXXX_2.fastq.gz \
--bed /task/bed/XXXXXXXXXXX.bed --bed-annot /task/bed/XXXXXXXXXXXX.bed   --genome hg19 --sequencing TS -p MACROGEN

# Put all the vcf files in the same folder
mkdir PRS_Results
cp /path/to/calling_output/SRRXXXXX_tmp/SRRXXXXXX.vcf /path/to/PRS_Results/
```

## 3. Polygenic risk score (PRS) calculation

First, the PRS scorefiles must be downloaded from the PGS catalog through the [PGS Catalog utilities](https://github.com/PGScatalog/pgscatalog_utils). Scoring files were downloaded by its PGS ID (accession) in genome build GRCh37.

```bash
# Downloading scoring files using the PGS Catalog API
download_scorefiles --pgs PGS001866,PGS002077 --build GRCh37 --outdir /path/to/PRS_Results/

# Obtain the long format of the score files
cd /path/to/PRS_Results/

combine_scorefiles --scorefiles PGS001866_hmPOS_GRCh37.txt.gz --target_build GRCh37 --outfile PGS001866_combined.txt
combine_scorefiles --scorefiles PGS002077_hmPOS_GRCh37.txt.gz --target_build GRCh37 --outfile PGS002077_combined.txt
```

Then, the scoring file variants must be matched against the variants in the target dataset. Target variants must be in plink binary format (bfile: .bim/.bed/.fam). Thus, before performing the match, vcf files must be converted to plink binary format using [PLINK 1.9](www.cog-genomics.org/plink/1.9/). Previously, PLINK 1 must be installed. 

```bash
# Generate an array with all the samples names
folders=("SRR14478014" "SRR14478020" "SRR14478026" "SRR14478042" "SRR14478011" "SRR14478018" "SRR14478041" 
"SRR14478044" "SRR14478047" "SRR14478050" "SRR14478053" "SRR14478054" "SRR14478062" "SRR14478068" "SRR14478072" 
"SRR11304582" "SRR11304583" "SRR11304584" "SRR11304585"  "SRR11304589" "SRR11304586"  "SRR11304590" "SRR11304587"  "SRR11304591")

# Convert vcf to plink binary files (.bim/.bed/.fam)
for folder in "${folders[@]}"; do 
  plink --vcf $folder.vcf --keep-allele-order --make-bed --out "$folder"
done

# Fill missing values
for folder in "${folders[@]}"; do 
  plink --bfile "$folder" --set-missing-var-ids @:# --make-bed --keep-allele-order --out "$folder"_filled
done

# Calculate allele frequencies
for folder in "${folders[@]}"; do 
  plink2 --bfile "$folder"_filled --freq --out "$folder"_freq
done

# Match variants
for folder in "${folders[@]}"; do 
 match_variants -d "$folder"_filled -s PGS001866_combined.txt -t "$folder"_filled.bim --min_overlap 0.00 --outdir ./$folder/PGS001866/
done

for folder in "${folders[@]}"; do 
  match_variants -d "$folder"_filled -s PGS002077_combined.txt -t "$folder"_filled.bim --min_overlap 0.00 --outdir ./$folder/PGS002077/
done
```
Once the matching step is over, the PRS of each sample can be assessed using [PLINK 2.0](www.cog-genomics.org/plink/2.0/) `--score` function. The score is calculated following the next formula:
> ![image](https://github.com/bertagayete/Final-Master-Project/assets/125295867/e76a5f8a-f587-4c82-88b1-e5af61f71f29),
>
> where _β_<sub>i</sub> is the effect size of SNP _i, dosage<sub>ij</sub>_ is the number of effect alleles observed in the sample _j_,
> _P_ is the ploidy of the individual (2 in case of humans), and _M<sub>j</sub>_ is the number of non-missing SNPs observed for individual _j_.    

```bash
# Calculate PRS for each sample
for folder in "${folders[@]}"; do 
  plink2 --score ./$folder/PGS001866/"$folder"-filled_ALL_additive_0.scorefile.gz --bfile "$folder"_filled --read-freq "$folder"_freq.afreq --out ./$folder/PGS001866/plink2
done

for folder in "${folders[@]}"; do 
  plink2 --score ./$folder/PGS002077/"$folder"-filled_ALL_additive_0.scorefile.gz --bfile "$folder"_filled --read-freq "$folder"_freq.afreq --out ./$folder/PGS002077/plink2
done

# See PRS of each sample
for folder in "${folders[@]}"; do 
  cat ./$folder/PGS001866/plink2.sscore
done

for folder in "${folders[@]}"; do 
  cat ./$folder/PGS002077/plink2.sscore
done

# Obtain a txt file with the scores of each sample
for folder in "${folders[@]}"; do cat ./$folder/PGS001866/plink2.sscore; done | grep -v IID > PGS001866_scores.txt
for folder in "${folders[@]}"; do cat ./$folder/PGS002077/plink2.sscore; done | grep -v IID > PGS002077_scores.txt

# Obtain a txt file with all the SNPs that matched the scoring file against the target dataset, and thus, participated in the score computation
for folder in "${folders[@]}"; do zcat ./$folder/PGS001866/"$folder"-filled_ALL_additive_0.scorefile.gz; done | grep -v effect_allele > PGS01866_snps.txt
```
#### Loci of the scores sequenced in our samples
Since the two PRS were created from individual-level genome-wide genotyped data, while patients in our study were sequenced using WXS, we determined the number of genomic positions of each score that were sequenced in our samples. For controls, the intersection between the genomic positions included in the score and the bed file including 200 bp flanking each region was examined:

```bash
# Convert scoring file into a bed file
cut -f1,2 PGS001866_combined.txt | sed 's/^/chr/' | awk -v OFS='\t' '{ print $1, $2, $2 }' | awk 'FNR>1 {print}' > PGS001866.bed
cut -f1,2 PGS002077_combined.txt | sed 's/^/chr/' | awk -v OFS='\t' '{ print $1, $2, $2 }' | awk 'FNR>1 {print}' > PGS002077.bed

# Add 200 bp flanking each region of the bed file
awk -v OFS='\t' '{ $2 = $2 - 200; $3 = $3 + 200 } 1' XXXXXXXXXXX.bed > XXXXXXXXXXX_flanking.bed

# Intersect
docker run -v /path/to/bed/:/task/ -it f465d27ce9bd
cd /task/
bedtools intersect -a PGS001866.bed -b XXXXXXXXXXX_flanking.bed -u | wc -l
bedtools intersect -a PGS002077.bed -b XXXXXXXXXXX_flanking.bed -u | wc -l
```

For cases, as the bed file was previously modified by adding the genomic positions of the score, the average depth in the bam file per bed region was calculated. Then, the output file was filtered to select the genomic positions with > 2 reads using [Sambamba](https://github.com/biod/sambamba). Next, the filtrated genomic positions were intersected with the genomic positions of the score.

```bash
# Add 200 bp flanking each region to bed file
awk -v OFS='\t' '{ $2 = $2 - 200; $3 = $3 + 200 } 1' XXXXXXXXXXX.bed > XXXXXXXXXXX_flanking.bed

# Calculate average depth in bam file per bed region for each sample
for folder in SRR11304582 SRR11304583 SRR11304584 SRR11304585 SRR11304589 SRR11304586 SRR11304590 SRR11304587 SRR11304591; do 
  docker run -v /path/to/bam/:/task/ -v /path/to/bed/:/task/bed/ f465d27ce9bd \
  /sambamba-0.7.1/sambamba depth region -L /task/bed/XXXXXXXXXXX_flanking.bed \
  -F "mapping_quality > 20" --min-base-quality=11 --nthreads=30 \
  /task/"$folder"_recaled.bam > "$folder"_cov.bed 
done

# Filter positions > 2 reads
for folder in SRR11304582 SRR11304583 SRR11304584 SRR11304585 SRR11304589 SRR11304586 SRR11304590 SRR11304587 SRR11304591; do
  awk '$5 > 2' "$folder"_cov.bed > "$folder"_more2_cov.bed 
done

# Intersect
docker run -v /path/to/bed/:/task/ -it f465d27ce9bd
cd /task/
for folder in SRR11304582 SRR11304583 SRR11304584 SRR11304585 SRR11304589 SRR11304586 SRR11304590 SRR11304587 SRR11304591; do
  count=$(bedtools intersect -a PGS001866.bed -b "$folder"_more2_cov.bed -u | wc -l); echo "$folder $count" 
done

for folder in SRR11304582 SRR11304583 SRR11304584 SRR11304585 SRR11304589 SRR11304586 SRR11304590 SRR11304587 SRR11304591; do
  count=$(bedtools intersect -a PGS002077.bed -b "$folder"_more2_cov.bed -u | wc -l); echo "$folder $count" 
done
``` 

## 4. Principal Component Analysis (PCA)

To perform a PCA, first, we need to merge all the vcf files of all the samples. Then, the merged vcf must be converted into PLINK binary format to calculate the first principal components using `PLINK 1.9 --cluster` function. To merge the vcfs, the `bcftools merge` function was used.

```bash
# Run docker
docker run -v /media/sequentia/sdb1/visitor12:/task/ -it f465d27ce9bd

# The input of bcftools merge are compressed vcf files, thus, we needed to compress them
# Compression of the vcf files and creation of an index for the bgzip compressed vcf files
for folder in "${folders[@]}", do 
  bgzip -c "$folder".vcf > "$folder".vcf.gz
done 

for folder in "${folders[@]}", do 
  bcftools index "$folder".vcf.gz
done

# Obtain the list of files to merge
ls *.vcf.gz | split - files
cat filesaa |tr '\n' ' '

# Merge vcf.gz files
bcftools merge <list_of_files_to_be_merged> > merged.vcf

# vcf to plink binary format
.././plink --vcf merged.vcf --keep-allele-order --make-bed --out merged

# Calculate pairwise identity-by-state (IBS) distance metrics
../.././plink --bfile merged --genome --out merged_GIBD

# Multidimensional scaling analysis on the N x N matrix of IBS pairwise distances
../.././plink --bfile merged --cluster --read-genome merged_GIBD.genome --mds-plot 4 --K 2 --out strat
```

After all these steps, R was used to represent the two first principal components:

```r
strat <- read.table("PCA.txt", header=T)
strat$pheno<-c(rep("endo",9),rep("control",15))

library(ggplot2)
ggplot(strat, aes(x=C1, y=C2)) + geom_point(aes(colour = factor(pheno))) + 
  xlab("PC1") + ylab("PC2") + theme_classic() +
  scale_color_manual(values = c("salmon","coral4"), name = "Status", labels = c("Control", "Endo"))
```

## 5. Manuscript Figures

The graphical representation of the results and the statistical analysis were conducted using the software R-Studio version 2022.12.0+353.

First, we must open the `txt` files with the results generated in [3. Polygenic risk score (PRS) calculation](#3-polygenic-risk-score--prs--calculation):
```r
# Open datasets
# PGS001866
PGS001866 <-read.table("PGS001866_scores.txt")
colnames(PGS001866)<-c("FID","IID","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM","SCORE1_AVG")

PGS001866$status<-c(rep("control",15),rep("endo",9))

# PGS002077
PGS002077 <-read.table("PGS002077_scores.txt")
colnames(PGS002077)<-c("FID","IID","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM","SCORE1_AVG")

PGS002077$status<-c(rep("control",15),rep("endo",9))

# SNPs table
snps<-read.table("PGS01866_snps.txt", header = F)
colnames(snps)<-c("refsnp_id", "effect_allele", "weight")
```

We started by analyzing the results obtained with the PGS001866 score:

```r
# Central limit theorem verification
shapiro.test(PGS001866$SCORE1_AVG) # Data is not normally distributed

# Outliers test (as PRS are not normally distributed)
library(outliers)
grubbs.test(PGS001866$SCORE1_AVG, type = 20) # output: -0.000443926 and -0.000373224 are outliers

# Delete the two outliers samples
library(dplyr)
score2<-as.data.frame(filter(PGS001866, SCORE1_AVG != -0.000443926,SCORE1_AVG !=-0.000373224))

# Standarization of PRS
score2$scaled<-scale(score2$SCORE1_AVG)

# Density distribution plot
library(ggplot2)
mu2 <- ddply(score2, "status", summarise, grp.mean=mean(scaled)) # mean group calculation
ggplot(score2, aes(x=scaled, fill = status)) +
  geom_density(alpha = 0.5)+xlab("Standardized PRS")+ylab("Density")+ theme_classic()+
  scale_fill_manual(values = c("salmon","coral4"), name = "Status", labels = c("Control", "Endo"))+
  geom_vline(data=mu2, aes(xintercept=grp.mean, color= status), linetype = "longdash")+
  scale_color_manual(values = c("peachpuff","brown4"), name = "Status", labels = c("Control", "Endo"))+
  theme(legend.position = c(0.85, 0.9))

# Quantiles plot
## Divide PRS in 4 quantiles
four <- quantile(score2$SCORE1_AVG, probs = 0:4/4)

## Classify each sample in each quantile
score2$four <- cut(score2$SCORE1_AVG, breaks = four, include.lowest = TRUE, labels = c("1", "2", "3", "4"))

## Calculate the proportion of cases and controls in each quantile and create a plot
counts4<-table(score2$four, score2$status)

prop_cases4 <- counts4[, "endo"]
prop_controls4 <- counts4[, "control"]

four_props <- data.frame(quantile = c(levels(score2$four),levels(score2$four)),
                             status = c(rep("control",4), rep("endo",4)),
                             len = c(prop_controls4, prop_cases4),
                             yposlabel = c(rep(0.95, 4), rep(0.05, 4)))

ggplot(four_props, aes(x=quantile, y = len, fill=status)) + 
  geom_bar(position="fill", stat="identity") + theme_classic() + 
  scale_fill_manual(values = c("salmon","coral4"),name = "Status", labels = c("Control", "Endo"))+
  ylab('Proportion of individuals')+xlab('Quantiles')+
  geom_text(aes(y=yposlabel, label = len), color="black", size=3.5)

# Accuracy - ROC curve
library(pROC)
roc(score2$status, score2$SCORE1_AVG, plot = TRUE, print.auc=TRUE, ci = TRUE)
```

We annotated the SNPs that matched the scoring file against the target dataset (using BioMart and the rsID number of each SNP):
```r
# Select unique SNPs
rs2<-unique(snps$refsnp_id)

# SNPs annotation using BioMart (to GRCh38)
library(biomaRt)
ensembl_snp <- useEnsembl("snps", dataset="hsapiens_snp")
snps_ANOTTATED<- getBM(attributes = c('refsnp_id','chr_name', 'chrom_start', 'chrom_end', 'associated_gene', 'ensembl_type', 'consequence_type_tv'), 
      filters = 'snp_filter',    
      values = rs2, 
      mart = ensembl_snp)

# Number of matches per sample
PGS001866 %>%
  arrange(status,desc(ALLELE_CT)) %>%
  mutate(FID=factor(FID, levels=FID)) %>%
  ggplot(aes(x=ALLELE_CT/2, y = FID)) + geom_bar(stat="identity", aes(fill = status), position='dodge')+
    theme_bw() + scale_fill_manual(values = c("salmon","coral4"), name = "Status", labels = c("Control", "Endo")) + 
    xlab("Nº of matches/sample")+  ylab("Sample ID")
```

We continued by analyzing the results obtained with the PGS002077 score:

```r
# PGS002077

# Central limit theorem verification
shapiro.test(PGS002077$SCORE1_AVG) # Data is normally distributed

# PRS standarization
PGS002077$scaled<-scale(PGS002077$SCORE1_AVG)

# Box plot 
ggplot(PGS002077, aes(y=scaled, x = status)) + geom_boxplot(aes(fill = status))+
  xlab("Status")+ylab("Standardized PRS")+ theme_classic()+
  scale_fill_manual(values = c("salmon","coral4"), guide = "none")+
  theme(axis.text = element_text(colour = "black", size = 10.2))+
  geom_jitter(width = 0.2, alpha = 0.5)

# Number of matches per sample
PGS002077 %>%
  arrange(status,desc(ALLELE_CT)) %>%
  mutate(FID=factor(FID, levels=FID)) %>%
  ggplot(aes(x=ALLELE_CT/2, y = FID)) + geom_bar(stat="identity", aes(fill = status), position='dodge')+
    theme_bw() + scale_fill_manual(values = c("salmon","coral4"), name = "Status", labels = c("Control", "Endo")) + 
    xlab("Nº of matches/sample")+  ylab("Sample ID")
```

## 6. Translating polygenic scores onto the absolute scale

To convert a polygenic Z-score into an absolute estimate of risk, we must know the predicitve utility of the polygenic score (AUC), and the prevelance of the outcome in the general population. Then it is possible to estimate the proportion of cases within each polygenic score quantile using bivariate-normal distribution.

The code used is adapted from the one described by Pain _et al._ in https://opain.github.io/GenoPred/Absolute_Conversion.html.

```r
# Define a function that estimates case-control probabilities for different quantiles of a PRS distribution.
ccprobs.f <- function(PRS_auc, prev, n_quantile){
  
  # Convert AUC into cohen's d
  d <- sqrt(2)*qnorm(PRS_auc)
  
  # Set mean difference between cases and control polygenic scores
  mu_case <- d
  mu_control <- 0
  
  # Estimate mean and variance of polygenic scores across case and control
  varPRS <- prev*(1+(d^2) - (d*prev)^2) + (1-prev)*(1 - (d*prev)^2)
  E_PRS <- d*prev
  
  # Estimate polygenic score quantiles
  by_quant<-1/n_quantile
  p_quant <- seq(by_quant, 1-by_quant, by=by_quant)
  quant_vals_PRS <- rep(0, length(p_quant))
  quant_f_solve <- function(x, prev, d, pq){prev*pnorm(x-d) + (1-prev)*pnorm(x) - pq}
  for(i in 1:length(p_quant)){
    quant_vals_PRS[i] <- unlist(uniroot(quant_f_solve, prev=prev, d=d, pq= p_quant[i], interval=c(-2.5, 2.5), extendInt = "yes", tol=6e-12)$root)
  }
  
  # Create a table for output
  ul_qv_PRS <- matrix(0, ncol=2, nrow=n_quantile)
  ul_qv_PRS[1,1] <- -Inf
  ul_qv_PRS[2:n_quantile,1] <- quant_vals_PRS
  ul_qv_PRS[1:(n_quantile-1),2] <- quant_vals_PRS
  ul_qv_PRS[n_quantile,2] <- Inf
  
  ul_qv_PRS<-cbind(ul_qv_PRS, (ul_qv_PRS[,1:2]-E_PRS)/sqrt(varPRS))
  
  # Estimate case control proportion for each quantile
  prob_quantile_case <- pnorm(ul_qv_PRS[,2], mean = mu_case) - pnorm(ul_qv_PRS[,1], mean = mu_case)
  prob_quantile_control <- pnorm(ul_qv_PRS[,2], mean = mu_control) - pnorm(ul_qv_PRS[,1], mean = mu_control)
  p_case_quantile <- (prob_quantile_case*prev)/by_quant
  p_cont_quantile <- (prob_quantile_control*(1-prev))/by_quant
  
  # Return output
  out <- cbind(ul_qv_PRS[,3:4],p_cont_quantile, p_case_quantile)
  row.names(out) <- 1:n_quantile
  colnames(out) <- c("q_min", "q_max","p_control", "p_case")
  
  data.frame(out)
}


# Assign individuals to estimated PRS quantiles
est_cc<-ccprobs.f(PRS_auc=0.62, prev=0.1, n_quantile=20)
n_quant<-20
est_cc<-data.frame(Phenotype="Endometriosis",Quantile=1:n_quant, est_cc)

# Representation
ggplot(est_cc, aes(x=Quantile, y=p_case)) +
  geom_point(alpha=0.8, color = "coral3") +
  geom_line(alpha=0.8, color = "coral3") +
  labs(y="p(case)") +
  theme_cowplot(12)
```
