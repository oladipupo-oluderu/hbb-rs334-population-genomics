# Tracking the Sickle Allele: A Reproducible Population Genomics Pipeline for the HBB Locus (rs334) Using 1000 Genomes Data <img width="193" height="20" alt="image" src="https://github.com/user-attachments/assets/7f565970-2156-4d1f-b616-6551c60df709" />


A small, end-to-end pipeline that pulls the *HBB* region from the 1000 Genomes Project, stores genotypes in PostgreSQL, measures the frequency of the sickle cell allele (rs334) in 26 populations, and uses chromosome 22 genotypes to study population structure and train an ancestry classifier.

## Biological question

Sickle cell disease is caused by a single change in the beta-globin gene (*HBB*): the variant rs334 swaps one amino acid in the protein (Glu6Val, a GAG to GTG change on the coding strand, reported as T>A on the forward strand of GRCh37). People with one copy (sickle cell trait) are protected against severe malaria, which is why the allele reached high frequency in malaria-endemic regions. Nigeria carries the largest national burden of sickle cell disease.

This project asks:

1. How common is the rs334 sickle allele in each of the 26 populations of the 1000 Genomes Project, including the Nigerian Yoruba (YRI) and Esan (ESN) groups?
2. Does genotype data from a different, unrelated stretch of the genome (chromosome 22) recover the same continental population structure?
3. How well can a simple model predict continental ancestry from genotypes, and where does it fail?

## Key results

**rs334 (chr11:5,248,232 T>A, GRCh37) allele frequency**

| Population | Group | Alt alleles / total | Frequency |
|---|---|---|---|
| YRI (Yoruba, Nigeria) | AFR | 30 / 216 | 13.9% |
| MSL (Mende, Sierra Leone) | AFR | 21 / 170 | 12.4% |
| ESN (Esan, Nigeria) | AFR | 24 / 198 | 12.1% |
| GWD (Gambian) | AFR | 26 / 226 | 11.5% |
| LWK (Luhya, Kenya) | AFR | 20 / 198 | 10.1% |
| ACB (African Caribbean, Barbados) | AFR | 9 / 192 | 4.7% |
| ASW (African ancestry, SW USA) | AFR | 2 / 122 | 1.6% |
| PUR (Puerto Rican) | AMR | 3 / 208 | 1.4% |
| CLM (Colombian) | AMR | 2 / 188 | 1.1% |
| All European, East Asian and South Asian populations | EUR, EAS, SAS | 0 | 0% |

- The allele is common in West and East African populations, lower in African-ancestry populations in the Americas (which carry substantial non-African ancestry), and not observed in European, East Asian or South Asian samples.
- Under Hardy-Weinberg equilibrium, a frequency of about 12% implies roughly 21% of people are carriers.

![rs334 allele frequency by population](results/rs334_allele_freq_by_population.png)

**Population structure (chr22, LD-pruned common SNPs)**

PC1 (7.8% of variance) separates African-ancestry individuals from everyone else, and PC2 (3.8%) separates Europeans from East Asians, with South Asians in between. Individuals in the AMR group are spread across the plot, as expected for admixed populations.

![PCA of chr22 genotypes](results/pca_chr22_by_superpop.png)

**Ancestry classifier (logistic regression on 10 principal components)**

Held-out test set of 501 people, overall accuracy 0.93.

| Group | Precision | Recall | F1 | n |
|---|---|---|---|---|
| AFR | 0.96 | 0.99 | 0.98 | 132 |
| AMR | 0.91 | 0.59 | 0.72 | 69 |
| EAS | 0.99 | 1.00 | 1.00 | 101 |
| EUR | 0.81 | 0.94 | 0.87 | 101 |
| SAS | 0.97 | 1.00 | 0.98 | 98 |

The model separates AFR, EAS and SAS almost perfectly. The weak spot is AMR (recall 0.59), the admixed group: 22 of the 28 misclassified AMR individuals were predicted as EUR, consistent with many AMR individuals carrying substantial European ancestry.

![Confusion matrix](results/confusion_matrix.png)

## Pipeline

```
1000 Genomes (EBI FTP)
   |-- tabix: HBB region, chr11 -----> PostgreSQL (samples, variants, genotypes) --> SQL allele frequencies
   '-- tabix + bcftools: chr22 slice -> scikit-allel --> LD pruning --> PCA --> classifier
```

## Data

- **Source:** 1000 Genomes Project Phase 3 (2,504 individuals, 26 populations), `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/`
- **Genome build:** GRCh37 (hg19). Coordinates in this repository are GRCh37.
- **HBB region:** chr11:5,240,000-5,260,000 (835 variants in the VCF).
- **chr22 slice:** chr22:20,000,000-25,000,000, biallelic SNPs with minor allele frequency of at least 5%.
- **Population labels:** `integrated_call_samples_v3.20130502.ALL.panel`.
- **Note on rs334:** 1000 Genomes leaves the ID column as `.` for this site, so the variant is located by position and alleles (chr11:5248232, T>A), not by name.

Raw data are not stored in this repository. The scripts below download them.

## Repository structure

```
.
├── environment.yml
├── data/                 (gitignored, created by the download scripts)
├── notebooks/
│   ├── 01_explore_hbb.ipynb
│   └── 02_pca_population_structure.ipynb
├── results/              (figures and the allele frequency table)
├── sql/
│   ├── schema.sql
│   └── queries.sql
└── src/
    ├── download_data.sh
    ├── download_chr22.sh
    └── load_db.py
```

## How to reproduce

Requirements: conda (or Miniforge) and a local PostgreSQL server.

```bash
# 1. Environment
conda env create -f environment.yml
conda activate hbb-genomics

# 2. Download data (data/ is gitignored, so create the folder first)
mkdir -p data/raw
bash src/download_data.sh
bash src/download_chr22.sh

# 3. Create an empty PostgreSQL database named hbb_genomics, then load it
python src/load_db.py

# 4. Run sql/queries.sql in psql or pgAdmin, then open the notebooks in notebooks/
```

The loader connects as user `postgres` to `127.0.0.1` and asks for the password in the terminal (or reads `PGPASSWORD`). Edit `get_connection()` in `src/load_db.py` if your setup differs. Running the loader again rebuilds the tables from scratch.

## Methods

- **Database:** three tables (`samples`, `variants`, `genotypes`). Only biallelic SNPs are loaded. `genotypes.alt_count` holds the number of copies (0, 1 or 2) of the alternate allele, with `NULL` for missing calls. Allele frequency is `SUM(alt_count) / (2 * COUNT(alt_count))` per population, and it matches the frequencies computed independently in the notebook.
- **LD pruning:** `allel.locate_unlinked` with window size 500, step 200 and r-squared threshold 0.2.
- **PCA:** `allel.pca` with Patterson scaling, 10 components.
- **Classifier:** scikit-learn pipeline (standardize, PCA with 10 components, logistic regression) fitted on an 80% stratified training split. The PCA sits inside the pipeline so that test individuals do not influence the components. Results are reported on the 20% held-out split.

## Limitations

- These are **allele frequencies in reference samples, not disease prevalence or risk.** Sickle cell disease needs two copies of the allele, and 1000 Genomes is not a disease cohort.
- Each population has only about 100 individuals. A frequency of zero means "not observed in about 200 chromosomes", not "absent from the population".
- 1000 Genomes contains some related individuals, so a random train/test split can place relatives on both sides and slightly overstate classifier accuracy.
- Predicting continental ancestry is an easy task for genotype data. The classifier demonstrates correct evaluation, not a clinical tool.
- The PCA and classifier use a 5 Mb slice of chr22, and the allele frequency analysis uses a 20 kb window around *HBB*. Structural variants and multiallelic sites are excluded.
- All coordinates are GRCh37. Lifting over to GRCh38 changes the position of rs334 (chr11:5,227,002 in GRCh38).

## Possible extensions

- Annotate *HBB* variants with ClinVar and compare pathogenic variant frequencies across populations.
- Extend the analysis to other *HBB* variants and to other hemoglobinopathy genes.

## Citation and data

1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature* 526, 68-74.

Author: Oluderu Oladipupo Ademola, 0009-0005-6223-7

Archive: DOI: 10.5281/zenodo.25368587

License: [TODO: choose a license, e.g. MIT]
