# CHESS
CHESS: Inheritance-event prioritizing for disease genetic diagnosis based on WES or WGS

Info: CHESS was published in Human Mutation, 2019 (DOI: 10.1002/humu.23781). Submissions using the CHESS method won the first place for the Intellectual Disability challenge at CAGI5 (the fifth Critical Assessment of Genome Interpretation). 

Here we use an example dataset to show how to generate results using the scripts. The following steps are for generating the CHESS scoring results for our CAGI submission 3 (“Less Stringent”), which was the one with the best performance.
[ Simple adjustments can be made to step1_classify_and_stats.pl, by excluding more variants (variants exisiting in more than 30% instead of 50%of all samples), to generate the results for submission 1 and 2 (“Stringent” and “Medium Stringent”). The results used for generating submission 1 and 2 were the same CHESS scoring results, except that submission 1 used only those events scored >0.5 while submission 2 used all events.]

0. enviroment
— Download Supplementary Data 1, and use Supplementary Data 1/ as the working directory.
— perl, VEP (if run locally) and bedtools should be available

**1. reference data preparation**
— supporting_info/74_IDASgenes.txt contains the 74 genes used in the gene panel — download Ensembl annotation and process it into protein-coding gene bed file: supporting_info/Homo_sapiens.GRCh37.87.PC.genes.bed (already prepared; use it directly)
— map the gene names to Ensembl gene annotation gtf so as to get the gene locations as in supporting_info/SeedGenes.bed (already prepared; use it directly) — generate gene-phenotype scores by Phenolyzer for all seven diseases, and unify the gene names based on Ensembl and Entrez annotations: supporting_info/ *_gene_symbol_scores.txt (already prepared; use them directly)
— generate a subset of GNOMAD that covers all the variants in the 74 genes identified in this CAGI challenge: supporting_info/subset_GNOMAD_variant_maf.txt (already prepared; use it directly)
— generate a subset of REVEL pre-calculated scores that cover all the variants in the 74 genes identified in this CAGI challenge: supporting_info/subset_REVEL.txt (already prepared; use it directly)
# REVEL modifications done for this analysis: for variants overlapping with multiple revel locations, use the largest score
— generate a subset of ClinVar VCF that covers all the variants in the 74 genes identified in this CAGI challenge:
supporting_info/subset_clinvar_20171002.vcf

**2. example data preprocess**
(a) extract variants that are not homozygous reference alleles:
> perl src/step1_classify_and_stats.pl # output: example/eg_to_use.vcf

(b) run VEP to annotate the variants, by default parameters, using assembly GRCh37 and transcript annotation by both Ensembl and RefSeq
# how to run VEP locally: src/step2.1_vep.pl
# output: example/eg_vep_anno.vcf (precalculated; use it directly)

(c) extract protein-altering variants based on the VEP annotated VCF file
> perl
src/step2.2_categorize_by_VEP.pl # output: example/
eg_in_genelist_cPA_MAF0.05.vcf

(d) examine variants for all the possible inheritance models; annotate REVEL scores > perl src/step3_coding_models.pl M
# M for male; all CAGI idp challenge cases were taken as males since no gender info was available at the time of the challenge; as a result, more false positives would be expected
# output: example/eg_candidate_variants_inSEED_cPA_MAF0.05.txt

(e) further annotate with GNOMAD
> perl src/step4_further_anno_filter.pl NA
# “NA” is the parameter for ethnicity; ethnicity info not available for any of the CAGI idp challenge cases at the time of the challenge
# output: example/ eg_candidate_variants_inSEED_cPA_MAF0.05.txt_furtherAnno.txt

**3. CHESS scoring
# input data: example/ eg_candidate_variants_inSEED_cPA_MAF0.05.txt_furtherAnno.txt
> perl src/step5_CHESS_prio.pl
# output: ranked variant scores for all seven diseases
# example/ eg_candidate_variants_inSEED_cPA_MAF0.05.txt_furtherAnno.txt_scored_for_*.txt


