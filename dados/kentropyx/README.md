# Deforestation limits evolutionary rescue under climate change in Amazonian lizards

[https://doi.org/10.5061/dryad.wm37pvmtx](https://doi.org/10.5061/dryad.wm37pvmtx)

SNPs recovered from iPyrad library prepation.This repository hosts the filtered SNP dataset (using VCPtools) and specimen metadata used to explore evolutionary rescue in *Kentropyx calcarata* populations across Amazonia. These files are ready for the first steps of the genomic analyses in R (e.g. population genetics, genome environment association analyses).

#### Data files

| Filename                               | Size   | Description                                                                                |
| -------------------------------------- | ------ | ------------------------------------------------------------------------------------------ |
| `ken_calcarata090_1SNP-locus.012`      | 4.4 MB | Genotype matrix (one SNP per locus) in IPYRED “.012” format                                |
| `ken_calcarata090_1SNP-locus.012.pos`  | 420 KB | Marker positions: chromosome/scaffold and base‐pair coordinates                            |
| `ken_calcarata090_1SNP-locus.012.indv` | 503 B  | Sample list: one row per individual, in the same order as the `.012` matrix                |
| `coordinates.csv`                      | 9 KB   | Specimen metadata: individual IDs and their collection‐site latitude/longitude coordinates |


#### File details

1. **Genotypes** (`.012`)
   * Filtered with VCFtools
   * Retained only one biallelic SNP per RAD locus
   * Rows = samples; columns = SNPs
2. **Positions** (`.012.pos`)
   * Two columns: `chromosome` and `base_position`
   * Matches SNP columns in `.012`
3. **Individuals** (`.012.indv`)
   * Single‐column list of sample IDs
   * Matches rows in `.012`
4. **Coordinates** (`coordinates.csv`)
   * Columns:
     * `sample_id`
     * `latitude`
     * `longitude`
   * Use for geographic analyses or spatial plotting

