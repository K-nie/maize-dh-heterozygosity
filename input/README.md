# Input genotypes

All files hold the same 2,065 SNPs in the order of `snp_map.csv`. The column `genotype` is a string with one digit for each SNP: 0 and 2 are the two homozygotes, 1 is heterozygous and 9 is missing. Positions refer to B73 RefGen_v4.

| File | Content |
| --- | --- |
| snp_map.csv | SNP name, chromosome, position (bp) and map position (cM) |
| cimmyt_genotypes.csv | 2,555 CIMMYT DH lines with programme, line number, heterozygosity, marker-based family, and own family and source family of heterozygous lines |
| wacci_genotypes.csv | 150 WACCI DH lines with recorded variety, marker group and heterozygosity |
| four_set_sample.csv | Lines and plants used in the AMOVA and FST analyses |
| simulated_crosses.csv | 480 simulated crosses with known source |
| iita_genotypes.csv | 1,457 IITA inbred lines |
| marker_read_counts.csv | Average read count of each allele over the samples of the WACCI genotyping run |
