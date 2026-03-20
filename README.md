# SHAPEIT4
Using the SHAPEIT4 in the LMH analyses

File `USP_191101_RAW_SNPs.df_final.withID.nodupID.vcf.gz`

```bash
for c in $(seq -w 1 12); do   shapeit4     --input USP_191101_RAW_SNPs.df_final.withID.nodupID.vcf.gz     --region chr${c}     --thread 4     --output USP_df_final.chr${c}.phased.vcf.gz     --log USP_df_final.chr${c}.shapeit4.log; done
```
```r
library(dplyr)
library(readr)

write_lines(
  cod_samples %>%
    filter(origin == "Brazilian") %>%
    pull(`RAPiD Genomics Sample Code`),
  "Brazilian.samples.txt"
)

write_lines(
  cod_samples %>%
    filter(origin == "Foreign") %>%
    pull(`RAPiD Genomics Sample Code`),
  "Foreign.samples.txt"
)
```
```bash
for c in $(seq -w 1 12)
do
  bcftools view -S Brazilian.samples.txt \
    -Oz -o USP_df_final.chr${c}.Brazilian.phased.vcf.gz \
    USP_df_final.chr${c}.phased.vcf.gz
  bcftools index -f USP_df_final.chr${c}.Brazilian.phased.vcf.gz

  bcftools view -S Foreign.samples.txt \
    -Oz -o USP_df_final.chr${c}.Foreign.phased.vcf.gz \
    USP_df_final.chr${c}.phased.vcf.gz
  bcftools index -f USP_df_final.chr${c}.Foreign.phased.vcf.gz
done
```
```r
install.packages(c("rehh", "data.table", "R.utils", "dplyr", "ggplot2"))

library(rehh)
library(dplyr)
library(ggplot2)

# diretório de trabalho
setwd("C:/Users/givan/sweep_analysis")

# se estiver no R dentro do WSL, ajuste para:
# setwd("/mnt/c/Users/givan/sweep_analysis")

chroms <- sprintf("%02d", 1:12)

# ajuste se quiser relaxar o filtro de missing
min_perc_geno_mrk <- 100

read_scan_one_chr <- function(chr, pop, n_threads = 1) {
  vcf_file <- paste0("USP_df_final.chr", chr, ".", pop, ".phased.vcf.gz")

  hh <- data2haplohh(
    hap_file = vcf_file,
    polarize_vcf = FALSE,
    remove_multiple_markers = TRUE,
    min_perc_geno.mrk = min_perc_geno_mrk,
    vcf_reader = "data.table",
    verbose = TRUE
  )

  scan_hh(
    hh,
    polarized = FALSE,
    phased = TRUE,
    threads = n_threads,
    verbose = TRUE
  )
}

# rodar scans
scan_br_list <- lapply(chroms, function(cc) read_scan_one_chr(cc, "Brazilian", n_threads = 1))
scan_fo_list <- lapply(chroms, function(cc) read_scan_one_chr(cc, "Foreign",   n_threads = 1))

# juntar resultados
scan_br <- bind_rows(scan_br_list)
scan_fo <- bind_rows(scan_fo_list)

# XP-EHH: Brazilian vs Foreign
xpehh_br_vs_fo <- ies2xpehh(
  scan_pop1 = scan_br,
  scan_pop2 = scan_fo,
  popname1 = "Brazilian",
  popname2 = "Foreign",
  include_freq = TRUE,
  standardize = TRUE,
  p.side = "right",
  verbose = TRUE
)

write.csv(
  xpehh_br_vs_fo,
  "XP_EHH_Brazilian_vs_Foreign.csv",
  row.names = FALSE
)

# conferir nomes das colunas
print(colnames(xpehh_br_vs_fo))
print(head(xpehh_br_vs_fo))
```

```r
#a rapid plot
score_col <- if ("XPEHH" %in% names(xpehh_br_vs_fo)) {
  "XPEHH"
} else if ("XP_EHH" %in% names(xpehh_br_vs_fo)) {
  "XP_EHH"
} else {
  stop("Não encontrei a coluna do score XP-EHH.")
}

pos_col <- if ("POSITION" %in% names(xpehh_br_vs_fo)) {
  "POSITION"
} else if ("POSITION_BP" %in% names(xpehh_br_vs_fo)) {
  "POSITION_BP"
} else {
  stop("Não encontrei a coluna de posição.")
}

chr_col <- if ("CHR" %in% names(xpehh_br_vs_fo)) {
  "CHR"
} else if ("CHROMOSOME" %in% names(xpehh_br_vs_fo)) {
  "CHROMOSOME"
} else {
  stop("Não encontrei a coluna de cromossomo.")
}
```
### Manhattan plot  
First, the distribution of XP-EHH values:  
```r
distribplot(xpehh_br_vs_fo$XPEHH_Brazilian_Foreign, xlab = "XPEHH")
```
Q-Q plot:  
```r
distribplot(xpehh_br_vs_fo$XPEHH_Brazilian_Foreign, 
            xlab = "XPEHH", 
            qqplot = TRUE)
```
Plotting the Manhattan considering the XP-EHH values
```r
#Filtering to plot the manhattan
xpehh_br_vs_fo2 <- xpehh_br_vs_fo[,c(1,2,7,8)]
manhattanplot(xpehh_br_vs_fo2, 
              pval =F, #or TRUE if you want to consider the p-values
              threshold = c(3, -3), 
              ignore_sign = T)
```

### Let's get the pvalues using the qvalue package
```r
library("devtools")
install_github("jdstorey/qvalue")

library(qvalue)
library(dplyr)

xpehh_res <- xpehh_br_vs_fo %>%
  mutate(
    z = .data[["XPEHH_Brazilian_Foreign"]],
    p_raw = 2 * pnorm(-abs(z)),
    log10p = -log10(p_raw)
  )

qobj <- qvalue(p = xpehh_res$p_raw)

xpehh_res <- xpehh_res %>%
  mutate(
    qvalue = qobj$qvalues,
    significant_p01 = p_raw < 0.01,
    significant_fdr01 = qvalue < 0.01
  )


ggplot(xpehh_res, aes_string(x = 'POSITION', y = 'log10p')) +
  geom_point(size = 0.7) +
  facet_wrap(as.formula(paste("~", "CHR")), scales = "free_x") +
  theme_bw()

test <- xpehh_res[,c(1,2,11,12)]
manhattanplot(test, pval =F, threshold = 3, ignore_sign = T)
```

