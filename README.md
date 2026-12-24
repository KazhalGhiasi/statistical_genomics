# statical_genomics
From Population Structure to Disease Loci: A Statistical Genomics Analysis of HapMap Genotypes and Type 2 Diabetes GWAS Data
Statical genomics 
Kazhal Ghiasi

Genotypes: 279 real HapMap individuals (93 YRI Nigeria, 92 CEU Utah of European ancestry, 47 HCB Chinese, 47 JPT Japanese), 8,576 SNPs after quality control. Source: example data of the R package SNPRelate (Zheng et al.), which should be cited. In sections 8–15, disease status and gene expression are simulated, so those results demonstrate the methods and are not biological findings. Sections 16 and 17 use real, published type 2 diabetes GWAS and eQTL results.
Notation: p = allele frequency, G = number of copies of an allele (0, 1 or 2), y = disease status (0 or 1), n = number of people, M = number of SNPs.
1. Quality control and Hardy-Weinberg equilibrium
What it is. Before analysis, SNPs with poor data are removed. Here: more than 5% missing genotypes, minor allele frequency (MAF) of 0.01 or less, or strong Hardy-Weinberg deviation within a population (p ≤ 1e-6). This left 8,576 of 9,088 SNPs.
Under Hardy-Weinberg equilibrium the genotype proportions are predictable from the allele frequency:
P(0 copies) = (1 − p)²
P(1 copy) = 2p(1 − p)
P(2 copies) = p²
Test: χ² = Σ (Observed − Expected)² / Expected, with 1 degree of freedom. A very small p-value suggests genotyping error. Our notebook uses this chi-square test; PLINK uses an exact test.
Our result. Pooled observed heterozygosity (0.267) was lower than expected (0.300). This is the Wahlund effect: pooling populations with different allele frequencies reduces heterozygosity below the expectation.
Interpretation. Quality control removed 512 of 9,088 SNPs, so the analysis rests on reliable, variable markers. The gap between observed and expected heterozygosity in the pooled sample reflects mixing populations with different allele frequencies, not necessarily genotyping error. This is why Hardy-Weinberg filtering was done within each population.
2. Normal distribution, z-score and confidence interval
What it is. The z-score expresses how many standard deviations a value lies from the mean. A confidence interval gives a range of plausible values for the true mean.
z = (x − x̄) / s
95% CI = x̄ ± 1.96 · s / √n
Our result. Mean heterozygosity per population: YRI 0.285, CEU 0.269, HCB 0.248, JPT 0.247, each with a narrow CI. The pooled z-score histogram has three peaks, not a bell shape, because the populations differ.
Interpretation. Yoruba individuals had the highest average heterozygosity, followed by Europeans, then Chinese and Japanese. The three peaks show that the sample is a mixture of groups, so summaries that assume one normal distribution are not appropriate for the pooled data.

Figure 1. Pooled heterozygosity z-scores against the normal curve.
3. Relationship between two variables
What it is. Correlation measures how strongly two variables move together, and regression describes the relationship as a line.
Pearson r = cov(x, y) / (sₓ · s_y), ranging from −1 to 1
Regression: y = a + b·x + e, where the slope is b = cov(x, y) / sₓ²
R² = r² is the share of variance explained
Spearman ρ is Pearson’s r computed on the ranks, so it is robust to outliers and curvature
Our result. PC1 against heterozygosity: Pearson r = 0.84, Spearman ρ = 0.89, R² = 0.71. Within each population the correlation is much weaker (r between −0.06 and 0.29), so the relationship comes mostly from differences between populations. Correlation does not imply causation.
Interpretation. PC1 predicts heterozygosity well across the whole sample (71% of variance), but hardly at all within CEU or YRI. The strong overall correlation is therefore produced mainly by differences between populations.

Figure 2. Heterozygosity against PC1, with the fitted regression line.
4. Genetic distance and population differentiation
FST measures how much allele frequencies differ between populations (0 = identical, higher = more differentiated). Using the expected heterozygosity of the pooled population (H_T) and the average within the populations (H_S):
H_T = 2·p̄·(1 − p̄), where p̄ = (p₁ + p₂) / 2
H_S = p₁(1 − p₁) + p₂(1 − p₂)
F_ST = Σ (H_T − H_S) / Σ H_T, summed over SNPs
Nei’s genetic distance:
J₁₂ = mean over SNPs of [p₁p₂ + (1 − p₁)(1 − p₂)], and J₁, J₂ are the same quantity within each population
D = −ln( J₁₂ / √(J₁ · J₂) )

Our result.

Chinese and Japanese are almost indistinguishable. Nigerians are the most differentiated from the others.
Interpretation. All F_ST values are modest, meaning most variation lies within populations. The ordering of the pairs agrees between F_ST and Nei’s distance: Chinese and Japanese are closest, and the comparisons involving Yoruba are the largest.
5. Clustering, PCA and PCoA
Standardisation. Each SNP is standardised first: Z = (G − mean) / SD.
PCA finds orthogonal directions of greatest variance (the eigenvectors of the covariance matrix of Z). PC1 and PC2 usually capture ancestry. The scree plot shows the percentage of variance per PC, and the “elbow” suggests how many to keep.
PCoA starts from a distance matrix D between people instead of the data:
B = −½ · C · D² · C, where C = I − (1/n)·11ᵀ is the centring matrix
The top eigenvectors of B, scaled by √eigenvalue, give the coordinates
With Euclidean distance on standardised data, PCA and PCoA give the same picture.
Hierarchical clustering (average linkage) repeatedly merges the two clusters with the smallest mean pairwise distance, and the result is drawn as a dendrogram.
Our result. PCA and PCoA show three tight groups (Nigerians, Europeans, East Asians) with Chinese and Japanese overlapping. PC1 explains about 11.5% of variance and PC2 about 5.6%, then the scree plot flattens. Clustering into four groups did not recover the four populations: Europeans, Chinese and Japanese ended up in one cluster and the Nigerians were split. This shows that clustering depends on the method and the number of clusters chosen, and that PCA was the clearer tool here.
Interpretation. PC1 mainly separates Yoruba from the others and PC2 separates Europeans from East Asians. Overlap of Chinese and Japanese agrees with their very small F_ST. The clustering result warns that an algorithm’s groups should be checked against other evidence.

Figure 3. Average-linkage hierarchical clustering of all individuals.

Figure 4. PCA, PCoA and scree plot.
6. Linkage disequilibrium (LD)
What it is. Nearby alleles tend to be inherited together. LD is the non-random association between alleles at two loci.
D = p_AB − p_A · p_B
r² = D² / [ p_A(1 − p_A) · p_B(1 − p_B) ], from 0 (independent) to 1 (perfectly linked)
The notebook approximates r² as the squared correlation between the genotype counts of two SNPs. LD matters because a SNP next to a causal variant can look associated too, which is why fine-mapping is needed.
Our result. LD decays with distance. Some nearby pairs have r² close to 1, but most pairs are weakly linked because these SNPs are widely spaced.
Interpretation. Some closely spaced pairs are in strong LD, but r² falls with distance and most pairs are weakly linked. With widely spaced markers, a SNP is often a poor proxy for its neighbours, which limits haplotype and fine-mapping analyses in these data.

Figure 5. LD decay in CEU: r² against distance between SNPs.
7. Haplotype inference and uncertainty
What it is. Genotype data do not show which alleles lie on the same chromosome (the phase). A person heterozygous at two SNPs could carry haplotypes 00 and 11, or 01 and 10. The EM algorithm estimates haplotype frequencies f_h, and then the probability of each possible phase.
E-step: for each person, P(haplotype pair i, j) ∝ f_i · f_j (multiplied by 2 if i ≠ j)
M-step: f_h = (expected number of copies of haplotype h) / (2n)
Repeat until stable.
Certainty for a person = the probability of their most likely haplotype pair.
Our result. For one neighbouring SNP pair in CEU (r² about 0.1), mean certainty was 0.983 and 9 of 92 people had certainty below 0.9. Estimated haplotype frequencies: 00 = 0.117, 01 = 0.073, 10 = 0.714, 11 = 0.096.
Interpretation. Phase could be assigned with high confidence for most people, but 9 of 92 remained uncertain. Treating their most likely haplotypes as known would ignore this uncertainty. The haplotype labelled 10 was by far the most common (0.714).
8. Allele frequencies in cases and controls
What it is. A first association test compares allele counts between people with and without the disease. With allele counts a, b in cases (risk allele, other allele) and c, d in controls:
χ² test on the 2 × 2 table of allele counts
Odds ratio OR = (a · d) / (b · c)
95% CI = exp( ln(OR) ± 1.96 · √(1/a + 1/b + 1/c + 1/d) )
Our result (simulated disease). OR = 4.95, 95% CI 3.46–7.09, p = 3.1e-19. This is before correcting for ancestry, and the effect is deliberately large.
Interpretation. Carriers of the planted risk allele were over-represented among cases. Because this test ignores ancestry, the odds ratio mixes the planted effect with any population confounding.
9. GWAS (genome-wide association study)
What it is. A GWAS tests every SNP separately for association with the disease. For each SNP, a logistic regression is fitted:
ln[ P(y = 1) / (1 − P(y = 1)) ] = β₀ + β · G + γ₁ · PC1 + γ₂ · PC2
e^β is the odds ratio per copy of the allele
Wald test: z = β / SE(β), and the p-value is 2 · P(Z > |z|)
Logistic regression is fitted by iteratively reweighted least squares (Newton-Raphson): β ← β + (XᵀWX)⁻¹ Xᵀ(y − p), with W = diag(p(1 − p))
Why principal components? If disease risk differs between populations (here it does), any SNP whose frequency differs between populations will look associated. This is confounding by population stratification. Including PCs as covariates adjusts for ancestry.
Genomic inflation factor: λ = median(χ²) / 0.455, where 0.455 is the median of a χ² distribution with 1 degree of freedom. λ near 1 means test statistics are well calibrated; λ well above 1 signals confounding.
Our result. λ = 3.99 without PCs and 1.15 with two PCs, so adjusting for ancestry removes most of the inflation.
Interpretation. The very large inflation without PCs shows that many SNPs appeared associated only because they differ between populations. Two PCs reduced λ to 1.15, a large improvement, although a little inflation remains.
10. Multiple testing, Manhattan plot and QQ plot
The problem. With M = 8,576 tests, about 5% (roughly 430) would pass p < 0.05 by chance alone.
Bonferroni: reject if p < 0.05 / M. Here 0.05 / 8576 ≈ 5.8 × 10⁻⁶. It controls the chance of any false positive but is conservative.
FDR (Benjamini-Hochberg): sort the p-values p₍₁₎ ≤ … ≤ p₍M₎, find the largest i with p₍ᵢ₎ ≤ 0.05 · i / M, and reject all hypotheses up to i. It controls the expected share of false discoveries among the findings.
Standard genome-wide significance in real GWAS is 5 × 10⁻⁸, which accounts for about a million independent common variants.
Plots.
Manhattan plot: −log₁₀(p) for each SNP along the genome. Tall peaks above the threshold are hits.
QQ plot: observed against expected −log₁₀(p) under the null. Points on the diagonal mean no inflation; a lifted curve means inflation; a tail departing at the end means true signal.
Our result. 481 SNPs had p < 0.05, but only 2 passed Bonferroni and 2 passed FDR: the planted SNP and its neighbour on chromosome 2.
Interpretation. Many nominally significant SNPs are expected by chance. Only the planted SNP and its neighbour survived correction, so the method recovered the simulated signal. The neighbour is likely significant because it is correlated with the planted SNP.

Figure 6. Manhattan plot for the simulated disease.

Figure 7. QQ plot for the simulated disease, with and without principal components.
11. Significant locus, fine-mapping and PIP
What it is. The top SNP in a locus is not necessarily the causal one, because neighbours in LD show similar signals. Fine-mapping assigns each SNP a posterior probability of being causal, assuming one causal SNP per locus.
Approximate Bayes factor (Wakefield): ABF = √(V / (V + W)) · exp( z² · W / [2(V + W)] ), where V = SE², z = β / SE, and W = 0.04 is the assumed prior variance of the effect
Posterior inclusion probability: PIP_i = ABF_i / Σ_j ABF_j
95% credible set: add SNPs in order of decreasing PIP until the total reaches 0.95
Our result. The planted SNP (index 813) had a PIP of 0.57, and the credible set contained two SNPs (813 and 814), so the data cannot fully separate them. With sparse SNPs this is only a demonstration.
Interpretation. The planted SNP ranked first, but its PIP of 0.57 is far from certainty. Both SNPs in the credible set remain plausible from the data alone.
12. Expression QTL (eQTL)
What it is. An eQTL is a variant associated with the expression level of a gene. GWAS asks “is this SNP linked to the disease?”, while eQTL asks “is it linked to a gene’s activity?”.
Model: expression = a + b · G + e
The test is whether the slope b differs from 0 (t-test)
Our result (simulated expression). Expression rises with each copy of the allele (boxplot by genotype), and the eQTL and GWAS signals peak at the same SNP.
Limits of this version. Real eQTL studies test thousands of genes, each against SNPs in a window around it (often ±1 Mb), normalise expression (for example rank-based), add covariates (genetic PCs, sex, batch, hidden factors such as PEER), and correct for multiple testing per gene and across genes. Ours is one simulated gene at one locus.
Interpretation. Each extra copy of the allele raised simulated expression, as designed. This illustrates how a disease-associated variant could act through gene expression; it is not evidence that any real gene does so.

Figure 8. Simulated expression by genotype (left); GWAS against eQTL signals (right).
13. Colocalization
What it is. It asks whether the disease signal and the expression signal at a locus are caused by the same variant. Five hypotheses are compared:

The posterior probabilities use sums of Bayes factors over the locus, with prior probabilities of 10⁻⁴ for a SNP being associated with each trait and 10⁻⁵ for being associated with both.
Our result. H4 = 0.999, which supports one shared variant. This is expected because the data were simulated that way.
Interpretation. The posterior strongly favours one shared variant over two separate ones. Because both traits were simulated from the same SNP, this confirms that the method works, nothing more.
14. Functional annotation
What it is. Annotation describes a variant’s location and likely effect: whether it lies in a gene, an exon or a regulatory region, which gene is nearby, and its predicted consequence (for example missense, intronic or intergenic). It has no formula. It is a database lookup with tools such as Ensembl VEP or ANNOVAR.
In our notebook. Section 15 looks up the two chromosome 2 hits (rs481126 and rs564310) in Ensembl VEP. The SNPs and their annotation are real, but their connection to the simulated disease is not, so no gene should be described as causing anything.
Interpretation. Both SNPs are intronic, so neither directly changes a protein sequence. Intronic variants can affect gene regulation, but this analysis does not test that, and their disease link here is simulated.
15. Effect size and power (extra diseases)
Three further diseases were simulated with different effect sizes:

Power depends on effect size, allele frequency and sample size. With 279 people, only strong effects are reliably detected. Each result is a single random run, so it is not an exact power estimate.
Interpretation. The strong effect was detected, one of the two moderate effects was narrowly missed, and the weak effect was not detected. A non-significant result in a small study therefore does not show that there is no effect.

Figure 9. Disease A: one strong SNP.

Figure 10. Disease B: two SNPs.

Figure 11. Disease C: weak effect.
16. Real disease: type 2 diabetes
Data. Published genome-wide summary statistics from EPIC-InterAct (9,978 cases, 12,348 non-cases, European ancestry, GRCh37; Cai et al. 2020, Scientific Data 7:393; GWAS Catalog GCST90006934). The original authors used logistic regression adjusted for age, sex, study centre and four genetic principal components. We did the downstream analysis: inflation, plots, lead SNPs and fine-mapping. This is separate from the HapMap sample.
Genome-wide results. 8,918,452 SNPs were analysed; λ = 1.053 and 202 SNPs passed p < 5 × 10⁻⁸. Interpretation: inflation is low, and the QQ plot follows the null line for most SNPs before rising in the tail, as expected when there are true associations.

Figure 12. Manhattan plot (SNPs with p < 0.01); the dashed line is p = 5 × 10⁻⁸.

Figure 13. QQ plot of observed against expected −log₁₀(p).
Lead loci. Lead SNPs were taken as the strongest hits at least 1 Mb apart. Gene names are based on known genomic positions and were not derived by the notebook.

Interpretation. The strongest signal is TCF7L2, a well-established diabetes locus, which is a good positive control. An odds ratio above 1 means the effect allele raises risk; below 1 means the effect allele is associated with lower risk. Each effect is modest, consistent with diabetes being influenced by many variants and by non-genetic factors.
Fine-mapping at TCF7L2. rs7903146 (PIP 0.68), rs35198068 (0.26) and rs34872471 (0.05) form the 95% credible set. Their similar signals are consistent with strong LD. The T allele of rs7903146 raises the odds of diabetes by about 32% per copy. At the other loci the maximum PIP is low, especially near HHEX/IDE (43 SNPs in the set), so the causal variant cannot be pinpointed. The method assumes one causal SNP per region.

Figure 14. Regional plot around rs7903146, coloured by posterior inclusion probability.
17. Real eQTL and colocalization at TCF7L2
Method. We compared the type 2 diabetes signal with TCF7L2 (ENSG00000148737) expression in six datasets from the eQTL Catalogue, using SNPs within 500 kb of rs7903146 that were present in both. Colocalization used approximate Bayes factors with priors 10⁻⁴, 10⁻⁴ and 10⁻⁵, assuming at most one causal variant per trait.

Results. H0 and H2 were approximately zero everywhere, as expected given the very strong GWAS signal. Pancreatic islets (PISA) gave the highest support for a shared variant (H4 = 0.53), with a modest eQTL signal at rs7903146. This is suggestive but below the usual 0.8 threshold, and the second islet dataset did not support it. In the other tissues H1 dominated: a diabetes association without a clear TCF7L2 expression effect.
Interpretation. These results do not show that rs7903146 has no effect on TCF7L2. The islet studies are small, bulk tissue can hide effects in particular cell types, and the variant may act through mechanisms not measured here, such as splicing.

Figure 15. Diabetes GWAS and TCF7L2 eQTL signals, islet (PISA); rs7903146 in red.

Figure 16. Diabetes GWAS and TCF7L2 eQTL signals, islet (van de Bunt); rs7903146 in red.

Figure 17. Diabetes GWAS and TCF7L2 eQTL signals, liver (GTEx); rs7903146 in red.

Figure 18. Diabetes GWAS and TCF7L2 eQTL signals, pancreas (GTEx); rs7903146 in red.

Figure 19. Diabetes GWAS and TCF7L2 eQTL signals, muscle (GTEx); rs7903146 in red.

Figure 20. Diabetes GWAS and TCF7L2 eQTL signals, fat (GTEx); rs7903146 in red.
18. Limitations and conclusion
Disease and expression in sections 8–15 are simulated, so those associations are not biology. The real-data colocalization covers one locus and one gene and assumes a single causal variant.
The sample is small (279 people) and the SNPs are widely spaced, which limits power, LD analysis and fine-mapping.
Missing genotypes were replaced by the mean, and the PCA was not LD-pruned.
Methods corresponding to PLINK: allelic test (--assoc), logistic regression with covariates (--logistic --covar), --adjust, --r2, --pca. Fine-mapping and colocalization need other tools (for example SuSiE and coloc).
Conclusion: the methods recovered strong planted effects, and adjusting for population structure reduced inflation from λ = 3.99 to 1.15. In real type 2 diabetes data, four loci reached genome-wide significance, led by TCF7L2. Real expression data gave only suggestive evidence, in 
islets, that the TCF7L2 diabetes signal and its expression share a variant.
References
Cai L, et al. (2020). Genome-wide association analysis of type 2 diabetes in the EPIC-InterAct study. Scientific Data 7:393.
Kerimov N, et al. (2021). A compendium of uniformly processed human gene expression and splicing quantitative trait loci. Nature Genetics 53:1290–1299.
Zheng X, et al. (2012). A high-performance computing toolset for relatedness and principal component analysis of SNP data. Bioinformatics 28:3326–3328.
