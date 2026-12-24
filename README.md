# From Population Structure to Disease Loci

A statistical genomics analysis of HapMap genotypes (279 people, 8,576 SNPs after QC) and type 2 diabetes GWAS data.

> Disease status and gene expression in the HapMap analyses are **simulated**. The type 2 diabetes GWAS and eQTL results use real, published data.

## Main findings

- Adjusting for ancestry reduced genomic inflation from 3.99 to 1.15 (simulated disease).
- Four loci reached genome-wide significance for type 2 diabetes, led by *TCF7L2* (rs7903146, OR 1.32, p = 1.5e-38).
- Evidence for a variant shared with *TCF7L2* expression was only suggestive, in pancreatic islets (PISA, H4 = 0.53).

## Population structure and LD (HapMap)

![Pooled heterozygosity z-scores against the normal curve.](figures/zscores.png)

*Pooled heterozygosity z-scores against the normal curve.*

![Heterozygosity against PC1, with the fitted regression line.](figures/heterozygosity_vs_pc1.png)

*Heterozygosity against PC1, with the fitted regression line.*

![Average-linkage hierarchical clustering of all individuals.](figures/clustering.png)

*Average-linkage hierarchical clustering of all individuals.*

![PCA, PCoA and scree plot.](figures/pca_pcoa_scree.png)

*PCA, PCoA and scree plot.*

![LD decay in CEU: r² against distance between SNPs.](figures/ld_decay.png)

*LD decay in CEU: r² against distance between SNPs.*

## Simulated association, eQTL and power

![Manhattan plot for the simulated disease.](figures/sim_manhattan.png)

*Manhattan plot for the simulated disease.*

![QQ plot for the simulated disease, with and without principal components.](figures/sim_qq.png)

*QQ plot for the simulated disease, with and without principal components.*

![Simulated expression by genotype (left); GWAS against eQTL signals (right).](figures/sim_eqtl.png)

*Simulated expression by genotype (left); GWAS against eQTL signals (right).*

![Disease A: one strong SNP.](figures/disease_a.png)

*Disease A: one strong SNP.*

![Disease B: two SNPs.](figures/disease_b.png)

*Disease B: two SNPs.*

![Disease C: weak effect.](figures/disease_c.png)

*Disease C: weak effect.*

## Type 2 diabetes GWAS (real data)

![Manhattan plot (SNPs with p < 0.01); the dashed line is p = 5 × 10⁻⁸.](figures/t2d_manhattan.png)

*Manhattan plot (SNPs with p < 0.01); the dashed line is p = 5 × 10⁻⁸.*

![QQ plot of observed against expected −log₁₀(p).](figures/t2d_qq.png)

*QQ plot of observed against expected −log₁₀(p).*

![Regional plot around rs7903146, coloured by posterior inclusion probability.](figures/tcf7l2_finemapping.png)

*Regional plot around rs7903146, coloured by posterior inclusion probability.*

## eQTL at TCF7L2 (real data)

![Diabetes GWAS and TCF7L2 eQTL signals, islet (PISA); rs7903146 in red.](figures/eqtl_islet_pisa.png)

*Diabetes GWAS and TCF7L2 eQTL signals, islet (PISA); rs7903146 in red.*

![Diabetes GWAS and TCF7L2 eQTL signals, islet (van de Bunt); rs7903146 in red.](figures/eqtl_islet_vandebunt.png)

*Diabetes GWAS and TCF7L2 eQTL signals, islet (van de Bunt); rs7903146 in red.*

![Diabetes GWAS and TCF7L2 eQTL signals, liver (GTEx); rs7903146 in red.](figures/eqtl_liver.png)

*Diabetes GWAS and TCF7L2 eQTL signals, liver (GTEx); rs7903146 in red.*

![Diabetes GWAS and TCF7L2 eQTL signals, pancreas (GTEx); rs7903146 in red.](figures/eqtl_pancreas.png)

*Diabetes GWAS and TCF7L2 eQTL signals, pancreas (GTEx); rs7903146 in red.*

![Diabetes GWAS and TCF7L2 eQTL signals, muscle (GTEx); rs7903146 in red.](figures/eqtl_muscle.png)

*Diabetes GWAS and TCF7L2 eQTL signals, muscle (GTEx); rs7903146 in red.*

![Diabetes GWAS and TCF7L2 eQTL signals, fat (GTEx); rs7903146 in red.](figures/eqtl_fat.png)

*Diabetes GWAS and TCF7L2 eQTL signals, fat (GTEx); rs7903146 in red.*

## Data sources

- HapMap genotypes: example data of the R package SNPRelate (Zheng et al., 2012).
- Type 2 diabetes GWAS: Cai et al. (2020), *Scientific Data* 7:393 (GCST90006934).
- eQTL data: eQTL Catalogue (Kerimov et al., 2021).
