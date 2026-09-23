# Ancient pathogen DNA practical

In this practical, you will explore possible ancient pathogen hits from a pre-computed summary table generated using the screening workflow of Sikora et al. *Nature* 2025 , [“The spatiotemporal distribution of human pathogens in ancient Eurasia”](https://doi.org/10.1038/s41586-025-09192-8).

The focus will be on two questions that arise after a candidate has passed an initial basic damage and read-count screen:

1. **Evenness:** are reads distributed across the reference genome, or concentrated in a small number of regions or contigs?
2. **Reference similarity:** does the best-matching species stand apart from closely related reference genomes, or could the same reads match more than one reference?

You will use R to examine a *Plasmodium* evenness case and a *Yersinia* similarity case. Ancient DNA damage is included as a generic prerequisite filter; you will not carry out a separate damage analysis.

By the end, you should be able to describe what the summary statistics support, identify what they cannot resolve, and propose read-level analyses that could address the remaining uncertainty.

## Study background and source

The study screened shotgun sequencing data from 1,313 ancient individuals and developed a computational workflow for finding and evaluating possible pathogen DNA hits (https://github.com/martinsikora/pathopipe). The paper describes the rationale, methods, and published results; the accompanying supplementary tables list the final reported hits.

This exercise uses selected rows from the study's **overall summary table**, which contains results across candidate reference species before the final published hit table was produced. That distinction lets you compare competing species assignments and inspect cases that were not retained by the final filter. The table provided here is a teaching subset, not the complete study dataset.

## How the study workflow produced this table

The summary table sits downstream of read classification and reference mapping. In simplified form, the study workflow was:

```text
ancient shotgun reads
  → classify reads against microbial references with KrakenUniq
  → collect reads for candidate genera with sufficient unique k-mer support
  → map reads against representative species references within each genus
  → mark duplicates and retain alignments passing mapping-quality filters
  → calculate per-sample, per-reference metrics for similarity, damage, and coverage evenness
  → apply authentication filters and report the selected species hits
```

In the study, reads were classified with KrakenUniq (minimum read length 30 bp). For a genus with at least 50 unique k-mers, the workflow collected the classified reads and mapped them against a representative assembly for each species in that genus. Alignments were made with Bowtie2, duplicates were marked with `samtools`, and alignments below MAPQ 20 were removed before downstream metrics were calculated. The study then summarized reference similarity (including ANI, edit distance, and unique k-mer support), ancient DNA damage, and coverage evenness (including observed versus expected breadth and positional entropy). See the paper's Methods for the full workflow and parameter details.

For bacterial and protozoan candidate hits, the paper's initial authentication screen required at least 20 mapped reads, terminal damage rates of at least 0.01 at both ends, an observed/expected breadth ratio of at least 0.8, positional relative entropy of at least 0.9, ANI above 0.965, and unique-k-mer rank no worse than 2. The candidates passing that screen were assessed with metaDMG; the final list also required damage Dmax of at least 0.05, Z of at least 1.5, and unique-k-mer rank 1. The study retained the best-ranked species for each sample and genus as a conservative way to avoid interpreting cross-mapping between closely related references as multiple infections.

The table in this practical exposes the metrics used along that path, including the cases students will inspect. Genome-level rows hold reference-wide summaries. Per-contig rows show how these are distributed across individual reference contigs. The R setup filter below is intentionally a teaching screen; it is not a rerun of the complete study workflow or a declaration that a candidate is authenticated.

## Practical plan

| Time | Activity |
|---:|---|
| 15 min | Guided orientation to the table and prerequisite filter |
| 30–40 min | Case 1: *Plasmodium* coverage evenness, including per-contig inspection |
| 30–40 min | Case 2: *Yersinia pestis* and *Y. pseudotuberculosis* reference similarity |
| 15–25 min | Discussion on interpretations and follow-up analysis proposals |

## Step 0: Set up your working directory

The data to be used for this practical can be found on the servers under 

```
/projects/course_3/data/day5/ancient-pathogen-practical
```

Download this practical folder to your own laptop, and open the folder in RStudio or another R environment. The analysis scripts expect you to run them from the folder containing `README.md`.

The folder contains:

```text
ancient-pathogen-practical/
├── data/
│   └── pathogen_subset.tsv.gz
├── R/
│   ├── 00_setup_and_subset.R
│   ├── 01_plasmodium_evenness.R
│   └── 02_yersinia_similarity.R
└── README.md
```

The compressed table is a teaching subset of the raw study summary table. It includes selected genera and the case-study samples. It retains two row types: one genome-level summary row per sample/reference and per-contig rows with metrics stratified by individual contigs across the reference assembly.

The scripts use the `tidyverse` package. If it is not installed, install it once:

```r
install.packages("tidyverse")
```

Run the setup script first. It imports the table, separates the genome and contig rows, applies the prerequisite filter, and creates a `results/` folder for output files.

```r
source("R/00_setup_and_subset.R")
```

## Step 1: Explore the table and apply the prerequisite filter

Start by checking the dimensions, columns, and taxonomic content of the genome-level table:

```r
dim(raw)
glimpse(raw)
count(genome, genusId, sort = TRUE)
count(genome, taxNameSpecies, sort = TRUE)
```

The same sample and reference can occur once as a genome-level summary and many times as contig rows. Use `genome` for the published aggregate metrics. Use `contigs` to investigate the per-contig summaries. Do not combine the two when calculating summary statistics.

The main columns for this practical are:

| Column | Meaning in this exercise |
|---|---|
| `nReads` | Number of Reads assigned to the reference |
| `ani` | Average nucleotide identity of recruited reads to the reference |
| `coveragePRatioCorr` | Ratio of observed over expected breadth of genomic coverage, corrected for masked bases |
| `covPosRelEntropy1000` | Positional coverage entropy measured at a 1,000 bp scale |
| `coverageP` | Fraction of an individual contig covered |
| `contigL` | Length of the contig |
| `dam5p`, `dam3p` | Terminal damage measures used here only for the prerequisite screen |
| `krakenKmerRank`, `krakenNKmer` | Taxonomic k-mer rank and support |

The teaching screen below checks that a candidate has at least 20 reads, a minimal damage signal at both ends, ANI above 0.965, and a species taxonomic k-mer rank no worse than 3. It is permissive so that candidates near the later evenness thresholds remain available for inspection.

```r
genome_prefilter <- genome |>
  filter(nReads >= 20,
         dam5p >= 0.01, dam3p >= 0.01,
         !is.na(ani), ani > 0.965,
         !is.na(krakenKmerRank), krakenKmerRank <= 3)

nrow(genome_prefilter)
```

An optional stricter screen applies the main breadth and entropy cutoffs. Compare it with the permissive table, but do not treat passing a screen as a complete authentication verdict.

```r
strict_screen <- genome_prefilter |>
  filter(coveragePRatioCorr >= 0.80,
         covPosRelEntropy1000 >= 0.90,
         krakenKmerRank <= 2)

nrow(strict_screen)
```

The setup script saves these two tables as `results/genome_prefilter.tsv` and `results/strict_screen.tsv`.

**Discuss:** What useful evidence disappears if you keep only the strict-screen rows? Why might the per-contig table change how you interpret an aggregate score?

## Step 2: Case 1 — Plasmodium coverage evenness

Now we will investigate metrics for species in the genus *Plasmodium* for four samples: NEO907, DA204, Yana, and NEO111. These samples provide contrasting coverage patterns, including cases close to the entropy threshold.

The sample information below comes from Supplementary Table 1. Ages are approximate calibrated years before present (cal BP). The archaeological group column follows the study's sample metadata labels.

| Sample | Site and location | Age (cal BP) | Archaeological group in study metadata |
|---|---|---:|---|
| NEO907 | Vengerovo-2, Russia (North Asia) | 5,582–5,715 | Siberia Neolithic |
| DA204 | Butakty 1, grave 34, Kazakhstan (Central Asia) | 1,025–1,053 | Kazakhstan Medieval Karakhanid |
| Yana | Yana RHS, Russia (North Asia) | 30,950–32,950 | Siberia Upper Palaeolithic Yana |
| NEO111 | Aknashen, Armenia (Western Asia) | 0–463 | Armenia Historical |

Run the analysis script:

```r
source("R/01_plasmodium_evenness.R")
```

The script writes a comparison table to `results/plasmodium_genome_metrics.tsv` and saves plots of the aggregate metrics and NEO907's per-contig read distribution. 

First, compare `nReads`, `ani`, `coveragePRatioCorr`, and `covPosRelEntropy1000`. The two evenness metrics capture different aspects of how broadly and evenly reads cover the reference. 

Then inspect the per-contig table and plot for NEO907. Each row is a contig with mapped reads; the contig length and read count help show whether recruitment is spread across long portions of the reference or concentrated on a few short sequences.

```r
neo907 |> slice_head(n = 15) |>
  select(contigId, contigL, nReads, coverageP, coveragePRatio, size_class)
```

The script also compares a calculation over all observed contigs with the same calculation after excluding contigs shorter than 1 kb. This is a teaching diagnostic only: because the per-contig table contains observed contigs, it does not include the full reference denominator used in the genome-level metrics. Interpret it alongside `nContigs` and `pContigsCovered`.

The results are saved as:

- `results/plasmodium_metrics.png`
- `results/neo907_contig_reads.png`
- `results/neo907_cumulative_reads.png`
- `results/neo907_contig_ratio_summary.tsv`

**Discuss:**

- Which of the samples look like authentic malaria infections in terms of genome-wide coverage patterns?
- How much of NEO907's read count comes from its highest-read contigs?
- Are those contigs long enough to support genome-wide authentication on their own?
- How can high local coverage coexist with poor aggregate breadth or entropy?
- What additional evidence would help distinguish a genuine signal affected by assembly fragmentation from contamination or mapping artefact?

## Step 3: Case 2 — *Yersinia* reference similarity

In this case, we will compare read recruitment to *Y. pestis* and *Y. pseudotuberculosis* in two ancient samples, RISE00 and NEO259. These closely related references can produce similar summary statistics. Your task is to decide what those statistics suggest and whether they distinguish co-infection from cross-mapping.

The sample information below comes from Supplementary Table 1. Ages are approximate calibrated years before present (cal BP). The archaeological group column follows the study's sample metadata labels.

| Sample | Site and location | Age (cal BP) | Archaeological group in study metadata |
|---|---|---:|---|
| RISE00 | Sope, Estonia (Northern Europe) | 4,300–4,525 | Estonia Neolithic CWC |
| NEO259 | Frälsegården, Sweden (Northern Europe) | 4,874–5,045 | Sweden Neolithic Megalithic |

Run the second analysis script:

```r
source("R/02_yersinia_similarity.R")
```

Start with the comparison table. Compare the two species **within each sample** across read count, ANI, k-mer rank and count, corrected breadth ratio, and entropy. Then use the read-count and ANI-versus-breadth plots to assess whether either reference clearly separates from the other.

The script saves:

- `results/yersinia_reference_comparison.tsv`
- `results/yersinia_within_sample_contrasts.tsv`
- `results/yersinia_read_counts.png`
- `results/yersinia_ani_breadth.png`

The summary table alone cannot tell whether the same reads recruited to both references or whether two organisms contributed distinct reads. Design a follow-up analysis that tests both explanations. Consider for example

1. competitive mapping of the same trimmed reads to a combined *pestis* and *pseudotuberculosis* reference, retaining mapping quality and alignment-score differences;
2. counts at species-diagnostic SNPs or k-mers, rather than total recruited reads alone;
3. separate coverage of different contigs 

or other approaches

**Discuss:** 
- What result would support cross-mapping from one organism? 
- What result would support co-infection? 
- Which summary metrics are useful for prioritising the follow-up, and which do not resolve species identity?


## Source material

The data are a teaching subset of the study's raw overall summary table. Consult the study paper and supplementary tables provided with the course for the full workflow, methods, and published results.
