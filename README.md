# all code
Multiple sclerosis (MS) arises from complex interactions between genetic and environmental factors involving T cell responses. To investigate how genetic background and disease status shape the T cell receptor (TCR) repertoire, we analyzed 17 monozygotic twin pairs discordant for MS and independent validation cohorts. HLA genotype strongly influenced TCR variable beta chain gene usage, whereas HLA similarity alone did not explain the extensive repertoire similarity between twins. We identified and validated HLA-DRB1*15:01-associated TCRβ sequences enriched in patients with MS. Using three complementary analytical approaches, we identified a TRBV19*01/TRBJ02-01*01-restricted CDR3β motif (DRSS) enriched in HLA-DRB1*15:01-positive healthy donors. DRSS-containing TCRs were more abundant in Epstein-Barr virus (EBV)-seropositive individuals in an independent cohort, although their antigen specificity remains to be established experimentally. These findings identify distinct disease- and health-associated TCRβ signatures and highlight the interplay between genetic susceptibility, environmental exposure, and adaptive immunity in MS.
The TCRβ repertoire sequencing data generated in this study have been deposited at Zenodo and are publicly available at https://doi.org/10.5281/zenodo.19660717.

## Basic Information
### MS twins & Validation cohorts -- propensity score matching
<p align="center">
  <img src="plots/basic_info.PNG" width=500 title="MS twins & validation cohorts">
</p>

## Clonality, generation probability, v gene usage frequency, and identical TCR sequences vs. identical HLA genes
1. TCRβ repertoire diversity and clonality were quantified using the Simpson diversity index.
2. TCRβ sequence generation probabilities (Pgene) were estimated using the OLGA (Optimized Likelihood estimate of immunoGlobulin Amino-acid sequences) algorithm implemented via the tcrdist3 framework.
3. Vβ gene usage frequencies were greately influenced by HLA genes. Distinct HLA loci exhibit characteristic V-gene usage biases.
4. Identical sequences were assessed by counting the number of exactly matching productive TCRβ rearrangements between each sample pair. 

## HLA-DRB1*15-MS associated TCR sequences
1. Productive TCRβ sequences observed in at least two MS-affected individuals were tested for association using Fisher’s exact test on a 2 × 2 contingency table summarizing presence/absence across MS and healthy twins. Sequences with P < 0.05 were retained as candidates.
2. Candidate sequences were then evaluated in an independent cohort of 623 HLA-typed individuals (Emerson et al., 2016). Analyses were restricted to HLA-DRB1*15–positive subjects, and the same 2 × 2 Fisher test was applied, using a stricter threshold of P < 0.001.

## Amino acid distribution
We normalized sequencing depth by selecting 50,000 productive TCRβ rearrangements per sample, sampled at random with productive frequency as the selection weight. The codes of amino acid enrichment pattern were adapted from the publicly available scripts provided by Textor et al. (2023), which implements positional amino acid enrichment profiling for large TCR repertoires comparing the amino acid distributions between HD and MS at that position using chi-square test.

## Atchley facorts matrix, clustering and quantification
1. For each CDR3β amino acid sequence, the first four and last four residues—corresponding to germline-encoded TRBV and TRBJ segments—were removed. The remaining amino acids were encoded using the five Atchley factors, generating a biochemical feature matrix for each sequence.
2. The atchley factors matrix was reduced by principal component analysis (PCA), and the reduced results were clustered using DBSCAN.

## AlphaFold modeling prediction
1. To obtain paired TCRαβ sequences for structural modeling, we queried an available single-cell TCR sequencing database and retrieved all TCRα chains that corresponded to the TRBV19\*01/TRBJ02-01\*01 CDR3β sequences. These α-chains were matched to our HD-associated β-chains based on identical TRBV and TRBJ gene usage.
2. Python software to set up and run the TCR-specialized AlphaFold pipeline from Bradley (2023) and to parse TCR:pMHC ternary structures is available in the TCRdock github repository (https://github.com/phbradley/TCRdock).

## EBV specificity quantification and CMV comparison
1. match HD-EBV potential pattern to an independent EBV status-known cohort.
2. explore the distribution between meatched TCRs and total productive rearrangment.
