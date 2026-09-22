# Day 2 — Unicorn Statistics & Ancient DNA Damage (metaDMG)

Yesterday you ran preprocessing and competitive mapping by hand on
**`PRI-TJPGK-CATN-26-28`** and ended up with ambiguous, multi-mapping
reads. Today we keep using that same sample and BAM — look inside it by
hand, then run it through **Unicorn** (which resolves mapping ambiguity
into a per-reference/per-taxon table), and finally through
**metaDMG**, which tells us whether the reads actually *look ancient*.

## Setup: Create the Day 2 directory

You already created the BAM in Day 1. Today we will work in a separate
`day2` directory and copy the Day 1 BAM into it. 

Login to the server.

Run the following setup commands:

```bash
sample=PRI-TJPGK-CATN-26-28

mkdir -p /projects/course_3/scratch/$USER/day2
cd /projects/course_3/scratch/$USER/day2
cp -n ../day1/${sample}.bam ${sample}.bam
ln -sfn /projects/course_3/data/day1/fastq/${sample}.fq.gz ${sample}.fq.gz
ln -sfn /projects/course_3/data/day1/metadata/metadata.tsv metadata.tsv
```

Check the `metadata.tsv` columns to understand what the file contains.
```bash
column -t -s$'\t' metadata.tsv | less -S
```

If `${sample}.bam` is missing, return to [Day 1](day_1.md) and complete the
preprocessing and mapping workflow first.

---

## Part A — Mapping output (BAM)

Before letting a tool compute statistics for you, it's worth computing one
by hand so you know exactly what it means. `samtools view` alone gets you a
long way:

All server-side commands in this exercise must be run through a worker node in the HPC rather than directly on the login node. After logging in to the server, connect to a worker node through an interactive session.

```bash
srun \
  --reservation=3610-26-00-00 \
  --account=teaching \
  --mem=4G \
  --cpus-per-task=2 \
  --time=04:00:00 \
  --pty bash -l
```

```bash
module load samtools

samtools view -H ${sample}.bam | head        # header only
samtools view ${sample}.bam | head -5        # a few alignment records
samtools view -c ${sample}.bam               # count all alignment records
```

`-H` prints just the header (plus some samtools log info at the bottom);
plain `view` prints one line per alignment. Look at a specific column:

```bash
samtools view ${sample}.bam | head -5 | awk '{print $10}'   # column 10: the read sequence
```

Every alignment record also carries optional tag fields at the end of the
line, including `NM:i:<n>` — the **edit distance**, the number of
mismatches between the read and the reference it aligned to. Pull it out
and compute %identity by hand:

```bash
samtools view ${sample}.bam | head -40 | awk '
{
  seq = $10
  nm = -1
  for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3] }
  if (nm >= 0 && length(seq) > 0)
    printf "%s\t%.1f%% identity\n", $1, (1 - nm/length(seq)) * 100
}'
```

### Exercise

1. Compare `samtools view -h`, `-H`, and plain `view` — what does each
   actually show you?
2. Count total alignment records with `-c`, and compare against the count
   of unique read IDs (`samtools view ${sample}.bam | cut -f1 | sort -u | wc -l`).
3. Run the %identity one-liner above on a handful of reads.


---

## Part B — The Unicorn workflow

```
alnfilt   →   refstats   →   taxstats
(clean up     (per-reference   (per-taxon
alignments)    summary)         summary)
```

### Step 1 — `alnfilt`

Unicorn requires a BAM sorted by read name. Create the following batch script
as `day2_unicorn_alnfilt.slurm` in your Day 2 directory:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=day2-alnfilt
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=day2-alnfilt-%j.out

set -euo pipefail

cd /projects/course_3/scratch/$USER/day2
module load samtools
export LD_LIBRARY_PATH=/opt/shared_software/shared_envmodules/conda/gcc-14.2.0/lib:${LD_LIBRARY_PATH:-}

sample=$1

samtools sort -n -@ 4 -m 4G \
  -o ${sample}.qsorted.bam \
  ${sample}.bam

/projects/course_3/apps/unicorn/unicorn alnfilt \
  -b ${sample}.qsorted.bam \
  --mode ALLTOP \
  --outbam ${sample}.alnfilt.bam \
  --minani 93.00 --maxani 100.00

echo "Exit code: $?"
ls -la ${sample}.alnfilt.bam
```

Submit it from the interactive shell:

```bash
sbatch day2_unicorn_alnfilt.slurm PRI-TJPGK-CATN-26-28
```

Wait until the job has finished before continuing. You can check it with
`squeue -u $USER -o "%.18i %.12P %.40j %.8u %.2t %.10M %.6D %R"` and inspect `day2-alnfilt-<jobid>.out`.

| Flag | Meaning |
|---|---|
| `-b` | input BAM |
| `--mode ALLTOP` | keep all of a read's alignments that are tied for the top alignment score, rather than arbitrarily picking one |
| `--outbam` | filtered BAM — only alignments that pass go here |
| `--minani` / `--maxani` | keep alignments whose identity to the reference falls in this range, as a **percentage** (0–100, not a 0–1 fraction) |

#### Check it worked: compare ANI before vs. after

`--minani 93.00` should visibly shift the alignment-identity distribution
upward — low-identity alignments get dropped.

```bash
ani_values() {
  samtools view "$1" | awk '
    {
      seq = $10; nm = -1
      for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3] }
      if (nm >= 0 && length(seq) > 0) print (1 - nm/length(seq)) * 100
    }'
}

ani_values ${sample}.bam         > ${sample}.ani_before.txt
ani_values ${sample}.alnfilt.bam > ${sample}.ani_after.txt
```

Let's calculate mean and median. 
```bash
summarize() {
  sort -n "$1" | awk '
    { a[NR] = $1; sum += $1 }
    END {
      median = (NR % 2) ? a[(NR+1)/2] : (a[NR/2] + a[NR/2+1]) / 2
      printf "n=%d  mean=%.2f%%  median=%.2f%%\n", NR, sum/NR, median
    }'
}

echo -n "Before alnfilt: "; summarize ${sample}.ani_before.txt
echo -n "After  alnfilt: "; summarize ${sample}.ani_after.txt
```

And the same comparison as a plot. Make sure to download the `PRI-TJPGK-CATN-26-28.ani_before.txt` and `PRI-TJPGK-CATN-26-28.ani_after.txt` to your local computer using `scp` or `rsync` same as before. Make sure it is saved to `~/Desktop/aeGenomics2026/results/`. 
To make this plot in RStudio on your own computer, open a **new terminal on
your laptop** (not on the server and not inside Slurm) and copy both ANI files.
Replace `userID` with your own KUID:

```bash
USER=<userID>
mkdir -p ~/Desktop/aeGenomics2026/results/
scp $USER@mjolnirgate.unicph.domain:/projects/course_3/scratch/$USER/day2/PRI-TJPGK-CATN-26-28.ani_before.txt ~/Desktop/aeGenomics2026/results/
scp $USER@mjolnirgate.unicph.domain:/projects/course_3/scratch/$USER/day2/PRI-TJPGK-CATN-26-28.ani_after.txt ~/Desktop/aeGenomics2026/results/
```

Then in RStudio, run the following commands:

```r
# if you are missing packages run
# install.packages(c("ggplot2", "dplyr", "plotly"))
library(ggplot2)
library(dplyr)
library(plotly)

setwd("~/Desktop/aeGenomics2026/results/")

before <- read.table("PRI-TJPGK-CATN-26-28.ani_before.txt", col.names = "identity") |>
  mutate(stage = "Before alnfilt")
after <- read.table("PRI-TJPGK-CATN-26-28.ani_after.txt", col.names = "identity") |>
  mutate(stage = "After alnfilt")

ani_df <- bind_rows(before, after) |>
  mutate(stage = factor(stage, levels = c("Before alnfilt", "After alnfilt")))

ggplotly(ggplot(ani_df, aes(x = identity, fill = stage)) +
  geom_histogram(position = "identity", alpha = 0.6, binwidth = 0.5) +
  geom_vline(xintercept = 93, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("#C44E52", "#55A868"), name = NULL) +
  labs(
    title = "Alignment identity before vs. after alnfilt",
    subtitle = "Dashed line = --minani 93.00",
    x = "% identity (ANI)", y = "Alignment count"
  ) +
  theme_bw(base_size = 12))
```



#### Try it yourself

Run `alnfilt`, then the mean/median summary and the plot. Then try nudging
`--minani` up and down (e.g. 90 vs. 95) and rerun everything — watch how
the mean/median ANI and the histogram's cliff position change.

### Step 2 — `refstats`

Create `day2_unicorn_refstats.slurm`:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=day2-refstats
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=day2-refstats-%j.out

set -euo pipefail

cd /projects/course_3/scratch/$USER/day2
export LD_LIBRARY_PATH=/opt/shared_software/shared_envmodules/conda/gcc-14.2.0/lib:${LD_LIBRARY_PATH:-}

sample=$1

/projects/course_3/apps/unicorn/unicorn refstats \
  -b ${sample}.alnfilt.bam \
  -t 4 --minreads 3 \
  --outbam ${sample}.alnfilt.unicorn.bam \
  --outstat ${sample}.refstats \
  --names /projects/course_3/data/day1/taxonomy/names.dmp \
  --nodes /projects/course_3/data/day1/taxonomy/nodes.dmp \
  --acc2tax /projects/course_3/data/day1/taxonomy/acc2taxid.map2.gz

ls -la ${sample}.alnfilt.unicorn.bam ${sample}.refstats
```

Submit it after the `alnfilt` job has completed:

```bash
sbatch day2_unicorn_refstats.slurm PRI-TJPGK-CATN-26-28
```

| Flag | Meaning |
|---|---|
| `-b` | filtered BAM from `alnfilt` |
| `--minreads` | drop references with fewer than this many supporting reads |
| `--outbam` | BAM re-written after the `--minreads` cutoff |
| `--outstat` | one row per surviving reference — breadth, coverage, ANI, etc. |
| `--names` / `--nodes` / `--acc2tax` | NCBI taxonomy files and the accession-to-taxid map, required for taxonomy reporting |

Once the job is done. Have a look at the resulting `refstats` file. 
```bash
column -t PRI-TJPGK-CATN-26-28.refstats  | less -S
```

### `refstats` column glossary

The `refstats` header has 30 columns:

(Yes, the tool really does spell it `breath_cov`, not `breadth_cov` —
that's the real column name, keep it when you write scripts against this
output. Typos happen to everyone don't let it take your breadth away.)

**Reference & read counts**

| Column | Meaning |
|---|---|
| `Id` | the reference/accession ID |
| `Length` | reference sequence length (bp) |
| `n_alns` | number of alignments assigned to this reference |
| `n_reads` | number of reads mapped to reference (multi-mapping allowed) |

**Read length**

| Column | Meaning |
|---|---|
| `m_readl` / `std_readl` | mean / standard deviation of read length |
| `md_readl` / `mo_readl` | median / mode read length |
| `readl_min` / `readl_max` | shortest / longest read |

**Alignment identity**

| Column | Meaning |
|---|---|
| `m_alnnm` | mean edit distance (mismatches) per alignment |
| `m_alnani` / `std_alnani` / `md_alnani` | mean / standard deviation / median ANI (%) |

**Coverage & breadth**

| Column | Meaning |
|---|---|
| `n_covbases` | number of reference bases covered by ≥ 1 read |
| `m_cov` | mean depth across the *whole* reference (zero-coverage gaps included) |
| `breath_cov` | breadth of coverage — fraction of the reference covered |
| `exp_breath` | the breadth you'd *statistically expect*, given the read count |
| `breath_ratio` | observed breadth ÷ expected breadth |
| `m_covcovered` / `std_covcovered` | mean / standard deviation of depth, counted only over the *covered* positions (gaps excluded) |

**Evenness & spread**

| Column | Meaning |
|---|---|
| `evenness_cov` | how evenly depth is spread across covered positions |
| `site_density` | distinct covered positions per kb of reference |
| `entropy` / `n_entropy` | spread of read start positions (raw / normalized 0–1 — normalized is what you compare across references of different sizes) |
| `gini` / `n_gini` | Gini coefficient of coverage across positions (raw / normalized) — 0 is perfectly even, higher is more concentrated |
| `tad80` | filtering the top and bottom 10% of the coverage ditribution |

**Read complexity**

| Column | Meaning |
|---|---|
| `mdust` / `std_dust` | mean / standard deviation of the low-complexity ("Dust") score across this reference's reads |

### Step 3 — `taxstats`

Create `day2_unicorn_taxstats.slurm`. This runs the same command at species,
genus, and family level:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=day2-taxstats
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=day2-taxstats-%j.out

set -euo pipefail

cd /projects/course_3/scratch/$USER/day2
export LD_LIBRARY_PATH=/opt/shared_software/shared_envmodules/conda/gcc-14.2.0/lib:${LD_LIBRARY_PATH:-}

sample=$1

for rank in species genus family; do
  /projects/course_3/apps/unicorn/unicorn taxstats \
    -b ${sample}.alnfilt.bam \
    -t 4 \
    -o ${sample}.${rank}.taxstats.bam \
    --names /projects/course_3/data/day1/taxonomy/names.dmp \
    --nodes /projects/course_3/data/day1/taxonomy/nodes.dmp \
    --acc2tax /projects/course_3/data/day1/taxonomy/acc2taxid.map2.gz \
    -k 17 \
    --outstat ${sample}.${rank}.taxstats \
    --minreads 3 --rank ${rank}
done

ls -la ${sample}.{species,genus,family}.taxstats.bam \
  ${sample}.{species,genus,family}.taxstats
head ${sample}.species.taxstats
```

Submit it after the `alnfilt` job has completed:

```bash
sbatch day2_unicorn_taxstats.slurm PRI-TJPGK-CATN-26-28
```

| Flag | Meaning |
|---|---|
| `-b` | filtered BAM from `alnfilt` |
| `-o` | output BAM, re-tagged with the taxon each read was collapsed into |
| `--names` / `--nodes` | NCBI taxonomy files |
| `--acc2tax` | maps each reference accession to its taxon ID |
| `-k` / `--ksize` | k-mer size used internally to compute the duplicity statistic (default 17) — **not** the same as Bowtie2's `-k` in Day 1 (that one controls how many alignments get reported per read) |
| `--outstat` | one row per taxon at the chosen rank — `refstats`, but merged up from reference-level to taxon-level |
| `--minreads` | drop taxa with fewer than this many reads |
| `--rank` | which taxonomic level to collapse to (`species`, `genus`, or `family`) |

Once the job is done. Have a look at the resulting `taxstats` file for species and genus
```bash
column -t PRI-TJPGK-CATN-26-28.species.taxstats  | less -S
column -t PRI-TJPGK-CATN-26-28.genus.taxstats  | less -S
```

What does the `num_accessions` column means and how does it change between the two files?

---

## Part C — Reading Unicorn's statistics 

### `refstats` vs. `taxstats`: per reference vs. per taxon

The two files answer different questions:

- **`refstats`** — one row per **reference sequence** (accession) that
  survived `alnfilt`. Two different accessions
  belonging to the same species get two separate rows.
- **`taxstats`** — one row per **taxon** at the rank you asked for
  (species/genus/family). Every reference belonging to that taxon gets
  merged into a single row, with reads, coverage, etc. summed or averaged
  across all of them.

Think of `refstats` as "per reference sequence" and `taxstats` as "per organism (or
genus, or family)"

Unicorn statistics describe the whole picture once reads are pooled together. Below we describe some columns that are typically used to filter the data.

| Statistic | What it shows | Watch for | Source |
|---|---|---|---|
| **Duplicity** | the average number of times a k-mer has been seen | duplicity close to 1 is equivalent to no duplicated k-mers, you can sometimes have low duplicity when coverage is high | `taxstats` (`duplicity`) |
| **Dust complexity** | flags low-complexity reads (near-homopolymer or repetitive sequence, e.g. `AAAAAAAAAAAAAAAA`) | they can align ambiguously and carry no real signal | `refstats` (`mdust`, `std_dust`) |
| **Read length distribution** | mean/median/mode/min/max aligned read length | ancient DNA typically peaks short (often ~30–60 bp) and decays with a long tail | both |
| **ANI (Average Nucleotide Identity)** | how closely each aligned read matches the reference, as a percentage | a high, tight peak near 100% = confident matches to that exact reference; a wide or lower-centered spread means the reads are closer to a *relative* of the reference than the reference itself | both |
| **Breadth of coverage** | the fraction of the reference genome with at least one read covering it | low breadth = reads pile onto one small region — weak evidence, even with a decent read count | both |
| **Mean coverage** | average read depth across the genome | how much evidence you have overall, independent of *where* it sits | both |
| **Coverage evenness / Gini coefficient** | how evenly depth is spread across covered positions | low Gini = depth is spread out evenly (good); high Gini = a handful of positions dominate the depth (suspicious — often a repeat region or artifact) | `refstats` only (`gini`, `n_gini`, `evenness_cov`) |
| **Observed vs. expected breadth** | the ratio of the breadth you actually see to what you'd statistically expect given the read count | close to 1.0 = coverage matches expectation; well below 1.0 = patchy, reads are clumping instead of spreading out | both |
| **End bias (TAD80)** | whether coverage concentrates near the two ends of the reference rather than spreading through the middle | end-biased coverage is a red flag, often an artifact of the reference assembly or repetitive terminal sequence, not real biological signal | `refstats` only (`tad80`) |
| **Site density** | how many distinct covered positions there are per kb of reference | very sparse site density despite reasonable mean coverage means depth is concentrated in very few spots | both |


### Exercise

1. Open `${sample}.refstats` and pick any reference with a high read count

   ```bash
   column -t ${sample}.refstats | less -S
   ```

2. For that row, look through each per-reference statistic above and discuss the values. Would you think this reference is true biological signal. Explain why?

### Visualizing `refstats` to pick thresholds

Rather than guessing threshold values for `alnfilt`/`refstats` and hoping
for the best, plot the statistics first and see where your data actually
falls:

NOTE: This is an example of what you can plot from the data. Please feel free to edit and explore further. 

Download the `PRI-TJPGK-CATN-26-28.refstats` file to your local computer. Using `scp` or `rsync` following previous examples. 
```r
library(ggplot2)
library(dplyr)
library(plotly)

setwd("~/Desktop/aeGenomics2026/results/")

refstats <- read.table("PRI-TJPGK-CATN-26-28.refstats", header = TRUE, sep = "\t")

# illustrative thresholds — tune to your own data
min_reads   <- 5
min_ani     <- 95
min_breadth <- 0.5

refstats <- refstats |>
  mutate(passes = n_reads >= min_reads & m_alnani >= min_ani & breath_cov >= min_breadth)

ggplot(refstats, aes(x = breath_cov, y = m_alnani, colour = passes)) +
  geom_point(size = 2.5, alpha = 0.85) +
  scale_colour_manual(
    values = c(`TRUE` = "#55A868", `FALSE` = "#C44E52"),
    labels = c(`TRUE` = "Would pass", `FALSE` = "Would be filtered"),
    name = NULL
  ) +
  geom_hline(yintercept = min_ani, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = min_breadth, linetype = "dashed", colour = "grey40") +
  labs(title = "Which references would your thresholds keep?",
       x = "Breadth of coverage", y = "Mean ANI (%)") +
  theme_bw(base_size = 12)
```


**Exercise:** nudge `min_ani` and `min_breadth` up and down and re-render.
How many references flip from green to red? What threshold would you go with and why?

**Bonus Exercise:** try plotting and filtering by other metrics such as well. See example code below:
```r 
## First look at the distribution for a statistic
refstats %>%
  ggplot(aes(x = breath_cov, y = after_stat(count))) +
  geom_histogram(bins=50) +
  theme_bw(base_size = 12)

min_breadth <- 0.5
## Then filter based on it to see what is removed.
refstats %>%
  mutate(
    passes = breath_cov >= min_breadth
  ) %>%
ggplot(aes(x = breath_cov, y = after_stat(count), fill=passes)) +
  geom_histogram(bins=50) +
  geom_vline(xintercept = min_breadth, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(
    values = c(`TRUE` = "#55A868", `FALSE` = "#C44E52"),
    labels = c(`TRUE` = "Would pass", `FALSE` = "Would be filtered"),
    name = NULL
  ) +
  theme_bw(base_size = 12)
``` 

### Plotting `refstats` and `taxstats`

We have already created species-, genus-, and family-level
`taxstats`. Check these files exist:

```bash
ls -lh ${sample}.{species,genus,family}.taxstats
head ${sample}.family.taxstats
```
You can download these files to your local computer. 

#### Exercise 
Explore the `taxstats` at species, genus and family level the same way you did for `refstats`. What additional columns do you seen now compared to refstats? How do the values compare across the taxonomic ranks? 

Download the files. Try and come up with some plots that might help with setting thresholds for filtering. You can get inspiration from this R script [`unicorn_stats_exploration.R`](unicorn_stats_exploration.R)

#### Exercise
Using the `for` loop from Day 1. Run `alnfilt`, `refstats` and `taxstats` for all the other samples. 

Reminder that you will have to finish running `alnfilt` before running `refstats` and `taxstats`.

Ensure the `BAM`s are copied to the `day2` folder.
```bash
for SAMPLE in $(tail -n+2 /projects/course_3/data/day1/metadata.tsv | awk '{print $1;}' | grep -v PRI-TJPGK-CATN-26-28); do
  ln -s ../day1/${SAMPLE}.bam .
done
```

---

## Part D — Is it actually ancient? (metaDMG)

Unicorn tells you *what* mapped and *how confidently*. It doesn't tell you
whether those reads are genuinely ancient DNA rather than modern
contamination that happened to map. That's what **metaDMG** is for.


### The biology

After an organism dies, cytosine bases in single-stranded overhangs at the
ends of DNA fragments slowly deaminate into uracil, which sequencers read as
thymine. The result: authentic ancient DNA shows an excess of **C→T
substitutions concentrated at the 5′ end** of reads (mirrored by G→A at the
3′ end), with the frequency **decaying** the further you move in from the
fragment end. This decay curve is the classic authentication signature —
often nicknamed the "smiley plot" because of its shape once you plot both
ends of the fragment together.

### Running metaDMG 

NOTE: metaDMG only accepts BAM files sorted by read ID.

Create `day2_metadmg.slurm`:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=day2-metadmg
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=day2-metadmg-%j.out

set -euo pipefail

cd /projects/course_3/scratch/$USER/day2
module load samtools
export LD_LIBRARY_PATH=/opt/shared_software/shared_envmodules/conda/gcc-14.2.0/lib:${LD_LIBRARY_PATH:-}

sample=$1

samtools sort -n -@ 4 -m 4G -o ${sample}.sort.alnfilt.bam ${sample}.alnfilt.bam

/projects/course_3/apps/metaDMG-cpp/metaDMG-cpp lca \
  --names /projects/course_3/data/day1/taxonomy/names.dmp \
  --nodes /projects/course_3/data/day1/taxonomy/nodes.dmp \
  --acc2tax /projects/course_3/data/day1/taxonomy/acc2taxid.map2.gz \
  --sim_score_low 0.93 --sim_score_high 1.0 \
  --how_many 15 --weight_type 1 --lca_rank family \
  --fix_ncbi 0 --threads 4 \
  --bam ${sample}.sort.alnfilt.bam \
  --out_prefix ${sample}.sort.alnfilt

/projects/course_3/apps/metaDMG-cpp/metaDMG-cpp dfit \
  ${sample}.sort.alnfilt.bdamage.gz --threads 4 \
  --names /projects/course_3/data/day1/taxonomy/names.dmp --nodes /projects/course_3/data/day1/taxonomy/nodes.dmp \
  --showfits 2 --nopt 10 \
  --nbootstrap 20 --seed 1234 --lib ss \
  --out_prefix ${sample}.sort.alnfilt

/projects/course_3/apps/metaDMG-cpp/metaDMG-cpp aggregate \
  ${sample}.sort.alnfilt.bdamage.gz \
  --names /projects/course_3/data/day1/taxonomy/names.dmp --nodes /projects/course_3/data/day1/taxonomy/nodes.dmp \
  --lcastat ${sample}.sort.alnfilt.stat.gz \
  --dfit ${sample}.sort.alnfilt.dfit.gz \
  --out_prefix ${sample}.sort.alnfilt.agg
```

Submit it after the `alnfilt` job has completed:

```bash
sbatch day2_metadmg.slurm PRI-TJPGK-CATN-26-28
```

| Flag | Meaning |
|---|---|
| `--sim_score_low` / `--sim_score_high` | keep alignments whose similarity to the reference falls in this range (0–1) — same idea as Unicorn's ANI window, but this one is metaDMG's own |
| `--how_many 15` | how many positions from each fragment end go into the damage estimate |
| `--weight_type 1` | how a multi-mapping read's LCA assignment is weighted: `0` gives every alignment full weight (a read mapping to 3 places gets counted 3 times); `1` splits the read's weight fractionally across its alignments so it always sums to 1 read total. `1` is the recommended default |
| `--lca_rank family` | rank to which the statistics are summarised |
| `--fix_ncbi 0` | whether to auto-correct known NCBI taxonomy naming quirks |
| `--showfits 2` | Output detail. Changes what columns are reported : 0=summary, 1=dx, 2=full (default: 0) |
| `--lib ss` | library type: single-stranded (`ss`) — this course's libraries are ssDNA |



### Exploring the LCA output by hand

See documentation for output files to see what they contain:
https://github.com/metaDMG-dev/metaDMG-cpp/blob/master/doc/formats.pdf

The `lca` step above also writes `${sample}.sort.alnfilt.lca.gz` — one line
per read, giving its full taxonomic classification path. 

```bash
zcat ${sample}.sort.alnfilt.lca.gz | column -t -s$'\t'| less -S
```

Lets get all reads classified under Carnivora (foxes, bears, etc.)

```bash
zcat ${sample}.sort.alnfilt.lca.gz | grep -e 'Carnivora' -e queryid | column -t -s$'\t' | less -S
```

#### Exercise

1. Pick a family you can see in the output (e.g. `Canidae` if it's
   present in your sample) and count how many reads were classified there
   versus only resolved to a higher rank like order (`Carnivora`).

### Reading the damage table

`aggregate` produces one row per taxon, with a block of columns per
position from each end of the fragment — `fwdx0`, `fwdx1`, … `fwdx14` =
observed C→T frequency at the 5′ end (position 0 is the very first base);
`fwf0`, `fwf1`, … = the fitted/modelled frequency there; `fwdxConf0`, … =
the confidence interval around each observed value. The **same five
columns exist again, prefixed `bw` instead of `fw`, for the 3′ end**.

```bash
zcat ${sample}.sort.alnfilt.agg.stat.gz | column -t -s$'\t' | less -S 
```

| Column (real name) | What it means |
|---|---|
| `A` | amplitude of the damage signal — roughly, how strong the C→T frequency is right at position 0 |
| `Zfit_new` | how well the exponential decay curve fits the observed data — higher means more confident (`Zfit_old` also exists, from an earlier fitting method — prefer `Zfit_new`) |
| `nreads` | number of reads that went into this taxon's damage estimate |


### Plotting damage decay + fragment length — download the script

`aggregate` gives you one row
*per taxon*. Pick a few differet genera

Because this scans the complete BAM, run it as a batch job. Create
`day2_fragment_lengths.slurm` and replace the example genus names with the
genera you want to inspect:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=day2-fraglen
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=day2-fraglen-%j.out

set -euo pipefail

cd /projects/course_3/scratch/$USER/day2
module load samtools

sample=$1

for GENUS in  g__Homo g__Ursus; do   # Update this with other genera that you would like to plot
  zcat ${sample}.sort.alnfilt.lca.gz | grep "$GENUS" | cut -f1 > ${sample}_${GENUS}.read_ids.txt

  samtools view ${sample}.alnfilt.bam \
    | awk 'NR==FNR{ids[$1]; next} $1 in ids {print length($10)}' ${sample}_${GENUS}.read_ids.txt - \
    > ${sample}_${GENUS}.fraglen.txt

  awk '
    { c[$2]=$1; if ($1>max) max=$1 }
    END {
      for (l=30; l<=151; l++) if (l in c) {
        n = int((c[l]/max)*60)
        printf "%4d | ", l
        for (i=0;i<n;i++) printf "#"
        printf " %d\n", c[l]
      }
    }' <( sort -n ${sample}_${GENUS}.fraglen.txt | uniq -c) > ${sample}_${GENUS}.fraglen_dist.image
done
```

Submit it with:

```bash
sbatch day2_fragment_lengths.slurm ${sample}
```

Once done you can look at the fragment length distribution of the genera:
```bash
cat PRI-TJPGK-CATN-26-28_g__Ursus.fraglen_dist.image
cat PRI-TJPGK-CATN-26-28_g__Homo.fraglen_dist.image
```

### Exercise

Download [`metadmg_damage_plots.R`](metadmg_damage_plots.R) and open
it in RStudio. 

- plot **the taxa's C→T damage decay curves, at both ends** reading from `${sample}.sort.alnfilt.agg.stat.gz`;
- Add Genera that you would like to visualise by updating the `genera_to_plot` variable.
- Which taxa looks ancient?
- plot **the taxa's fragment length distributions** from the
  `<name>.fraglen.txt` files.
- What thresholds would you set to classify a taxon as ancient? Why? See example threshold below:
```r
looks_ancient <- nreads   >= 500 &
                  A        >= 0.10 &
                  Zfit_new >= 2
```

### Exercise
Use the `for` loop and `sbatch` script to run `metaDMG` for all other samples. 

---

## Part E — Merging output tables

Right now the evidence for "is this taxon real, and is it ancient" is
spread across separate files: Unicorn's `taxstats` tells you *how much and
how confidently* something mapped; metaDMG's `aggregate` output tells you
*whether it looks ancient*. 


The version above works for one sample, but doesn't tag which sample each
row came from — join two samples together without a `sample_id` column and
you can no longer tell them apart, or filter/group by sample later. This
version discovers every sample that has output, adds a `sample_id` column
(the sample's file name with its extension stripped off) before anything
gets combined, and joins in sample-level metadata afterwards:

Run these short setup commands inside the interactive Slurm shell:

First time conda setup.
```bash
module purge
module load conda
conda init
source ~/.bashrc
```

If you have already run the above, from next time you only have to run

```bash
module purge
module load conda
```

Load conda env with R and the required packages
```bash
conda activate /projects/course_3/apps/conda/Renv
R
```
Then in R
```R
library(dplyr)
library(readr)
library(purrr)   

# Get sample_ids 
sample_ids <- sub("\\.species\\.taxstats$", "", list.files(pattern = "\\.species\\.taxstats$"))
message("Found ", length(sample_ids), " sample(s): ", paste(sample_ids, collapse = ", "))

# Reads one sample's taxstats file at one rank (species/genus/family), and
# tags every row with which rank and which sample_id it came from
read_taxstats <- function(sample_id, rank_name) {
  path <- paste0(sample_id, ".", rank_name, ".taxstats")
  if (!file.exists(path)) {
    message("  [skip] ", path, " not found")
    return(NULL)   # map_dfr() below silently drops NULLs, so a missing
                    # file for one sample doesn't stop the others
  }
  read_tsv(path, show_col_types = FALSE) |>
    rename(taxid = `#taxid`) |>   # readr keeps the literal "#taxid" header; rename it to something typeable
    mutate(taxid = as.character(taxid), rank = rank_name, sample_id = sample_id)
}

# map_dfr(sample_ids, function()) calls the function once per sample and row-binds every
# result into one data frame. Here the function() is binding rows of read_taxstats for each sample at species, genus and family, level. 
taxstats_all <- map_dfr(sample_ids, function(s) {
  bind_rows(read_taxstats(s, "species"), read_taxstats(s, "genus"), read_taxstats(s, "family"))
})

# Same idea as read_taxstats(), but for the metaDMG aggregate output --
# one row per (sample, taxon) with all the damage statistics.
read_damage <- function(sample_id) {
  path <- paste0(sample_id, ".sort.alnfilt.agg.stat.gz")
  if (!file.exists(path)) {
    message("  [skip] ", path, " not found")
    return(NULL)
  }
  read_tsv(path, show_col_types = FALSE) |>
    mutate(taxid = as.character(taxid), sample_id = sample_id)
}

damage_all <- map_dfr(sample_ids, read_damage)

# Merge taxstats and damage tables
merged <- taxstats_all |>
  left_join(damage_all, by = c("sample_id", "taxid"), suffix = c("_unicorn", "_metadmg"))

# Read metadata and attach it if found
metadata_path <- "metadata.tsv"

if (file.exists(metadata_path)) {
  metadata <- data.table::fread(metadata_path)
  merged <- merged |> left_join(metadata, by = "sample_id")
  message("Joined metadata from ", metadata_path)
} else {
  message("No '", metadata_path, "' found -- skipping the metadata join. ",
          "The merged table still has a `sample_id` column, so you can join ",
          "metadata in later without rerunning any of the above.")
}

# Write the merged table as a TSV, ready to download and open in RStudio.
write_tsv(merged, "merged_unicorn_metadmg_all_samples.tsv")
```

To exit R type 
`Ctrl + D`
Then `y` or `n` depending on if you'd like to save a copy of the `R` commands you ran. 

Inspect the file
```bash
column -t -s$'\t' merged_unicorn_metadmg_all_samples.tsv | less -S 
```

### Exercise
Download the `merged_unicorn_metadmg_all_samples.tsv` to your local computer. 

Read this file into RStudio. Explore the dataset.
1. Explore the distribution of various metrics across all samples.
2. Filter the dataset to genus, family or species level
3. Filter by number of reads, Zfit, mean_ani, duplicity, and other filters. 
4. Plot the depth of the samples against the amplitude of damage at species, genus or family levels with and without the filters applied. How does this plot change. What do you notice about the damage level with increasing depth?

---

## Part F — Exploring filter thresholds interactively

Every filtering decision so far — `alnfilt`'s `--minani`, `refstats`'s
`--minreads`, the ANI/breadth thresholds you tried in Part C — has been
"pick a value, rerun a command, wait." Now that Unicorn and metaDMG's
output are merged into one table, you can explore thresholds directly in R
instead: change a number, rerun, and immediately see which taxa flip from
kept to removed — and why.

Download [`dashboard.R`](https://github.com/miwipe/aeGenomicsCourse2026/blob/main/scripts/dashboard/dashboard.R) and open it in RStudio. Make sure the `dashboard.R` script and `merged_unicorn_metadmg_all_samples.tsv` are in the same folder. 

It:
- Loads a TSV file (we have previously generated this `merged_unicorn_metadmg_all_samples.tsv`)
- defines every threshold in one `FILTERS` list near the top — reads,
  breadth, ANI, damage amplitude (`A`), damage fit confidence (`Zfit_new`), and
  duplicity — so there's exactly one place to change a number;
- prints how many taxa pass overall, and a breakdown of *why* each removed
  taxon was dropped (which filter it failed first);
- prints a table of the removed taxa themselves, with their actual values
  next to each threshold, so you can see how close a borderline case was;
- plots breadth-vs-ANI and damage-amplitude-vs-Zfit, both colored by
  kept/removed, with dashed lines marking your current thresholds.

---

# Phylogenetic placement tutorial

The goal of this part of the tutorial is to place a consensus mitogenome of the elephantid reads into a phylogeny. To do this, you will extract the elephantid reads, re-map them to a reference mitogenome, call a consensus mitogenome, and place the mitogenome into a phylogenetic context.

## Activate the conda environment and make a new working directory for the tutorial
```
module load seqtk mafft bowtie2 samtools bwa raxml-ng angsd mapdamage2
mkdir /projects/course_3/scratch/$USER/day3
cd /projects/course_3/scratch/$USER/day3
mkdir phylogenetic_placement
cd phylogenetic_placement
```

## Extraction of the elephantid-assigned reads for the lca bam file
Extract a list of elephantid read IDs from the lca file in the 'mapping' working directory. Update the name of the '.filtered.metaDMG.bam.lca.gz' file as appropriate.
```
zgrep 'Elephantidae' ../PRI-TJPGK-CATN-26-28.sort.alnfilt.lca.gz | cut -f1 > PRI-TJPGK-CATN-26-28.elephantidae.readID.txt
```

Check how many read IDs were extracted
```
wc -l PRI-TJPGK-CATN-26-28.elephantidae.readID.txt
```

Extract the elephantid-assigned reads in fastq format
```
seqtk subseq /projects/course_3/data/day1/fastq/PRI-TJPGK-CATN-26-28.fq.gz PRI-TJPGK-CATN-26-28.elephantidae.readID.txt | gzip > PRI-TJPGK-CATN-26-28.elephantidae.fq.gz
```

Check how many reads were extracted. The count should be same as read ID count calculated above.
```
zcat PRI-TJPGK-CATN-26-28.elephantidae.fq.gz | awk '{s++}END{print s/4}'
```

## Map and filter the elephantid-assigned reads to the woolly mammoth reference mitogenome

Retrieve the woolly mammoth reference mitochondrial genome from NCBI
```
mkdir reference_mitogenomes
wget "http://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=NC_007596.2&rettype=fasta" -O reference_mitogenomes/Mammuthus_primigenius_mtDNA.fasta
```

Check that the woolly mammoth reference mitochondrial genome downloaded ok 
```
head reference_mitogenomes/Mammuthus_primigenius_mtDNA.fasta
```

Build a bowtie2 reference of the woolly mammoth mitochondrial genome. Note that bowtie2 will output the index files to the current working directory, so we need to change directory, build the reference, and then change back
```
cd reference_mitogenomes
bowtie2-build Mammuthus_primigenius_mtDNA.fasta Mammuthus_primigenius_mtDNA.fasta
cd ../
```

Check that the build worked. There should be six .bt2 files.
```
ls -lh reference_mitogenomes
```

Map the elephantid-assigned reads to the woolly mammoth mitochondrial genome. Here, we are using a map-quality cut-off of 20.
```
bowtie2 --threads 5 -x reference_mitogenomes/Mammuthus_primigenius_mtDNA.fasta -U PRI-TJPGK-CATN-26-28.elephantidae.fq.gz --no-unal | samtools view -q 20 -bS - > PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.bam
```

The standard output gives the bowtie2 alignment statistics. How many reads were not aligned with bowtie2?

Check the count of reads in the final bam file using samtools
```
samtools flagstat PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.bam | head -1
```

Why is there a discrepancy between the aligned read count from samtools and bowtie2?

## Calling a consensus sequence for the elephantid mitogenome

First, we need to sort the bam file using samtools
```
samtools sort PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.bam > PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.bam
```

For fun, we can calculate the mean depth of coverage for the bam file using samtools
```
samtools depth -a PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.bam | awk '{sum+=$3; n++} END {if (n > 0) print sum/n; else print "NA"}'
```

Calling the consensus using angsd.
```
angsd -dofasta 2 -docounts 1 -minmapq 20 -minq 25 -i PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.bam -out PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort
gzip -d PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.fa.gz
```

Now edit the fasta header and rename it sample26_mamPri_mq20. We will use the nano text editor. Install and hit 'y' when prompted.
```
conda install nano
nano PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.fa
```

Make the edit by replacing '>NC_007596.2' with '>sample26_mamPri_mq20' on the first line. Exit with 'Ctrl+X' followed by 'y' followed by 'enter'.

## Merge the elephantid-consensus fasta file with a reference panel of 45 elephantid mitogenomes

Download the 45 elephantid mitogenomes
```
wget "https://www.dropbox.com/scl/fi/5kit6qpxuvschmu3r4zy0/45_elephantidae.fa?rlkey=chidwctyt82yajn4cuh99qx20&dl=0" -O Elephantidae_45_mtDNA.fa
```

Merge the sample26 and 45 elephantid mitogenome fastas into a single file
```
cat Elephantidae_45_mtDNA.fa PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.fa > 45_elephantidae_sample26.fa
```

## Align the mitogenomes using mafft
```
mafft --thread 5  45_elephantidae_sample26.fa > 45_elephantidae_sample26.mafft
```

## Build a Maximum Likelihood phylogenetic tree with bootstrap support
First, we need to install raxml-ng. Hit 'y' when prompted during installation. The following command uses five threads for analytical speed, 200 bootstrap replicates for branch support, and sets the two American mastodon (Mammut americanum) sequences as outgroup. The --redo flag allows for file overwriting if the analysis needs to be re-run.
```
raxml-ng --all --msa 45_elephantidae_sample26.mafft --model GTR+G --prefix EleMT --threads 5 --seed 2 --bs-trees 200 --outgroup "ENA|EF632344|EF632344.1.Mammut.americanum.mitochondrion.complete.genome.","ENA|KY364233|KY364233.1.Mammut.americanum.mitochondrion.complete.genome." --redo
```

The key output file is 'EleMT.raxml.support'. If we add the '.tre' extension, then this file can be opened by a variety of tree editors
```
cp EleMT.raxml.support EleMT.raxml.support.tre
```

The EleMT.raxml.support.tre tree file can be downloaded and visualized on http://etetoolkit.org/treeview/ or with FigTree (https://github.com/rambaut/figtree/releases)


# Optional additional phylogenetic placement exercise: what are the impacts of reference bias?
Here we use a higher map quality cut-off (mq30) and align to a second reference mitogenome (African elephant) to test the consistency of our results.

## First, run these commands (can be done in one)
```
cd /projects/course_3/scratch/$USER/day3
wget "http://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=NC_000934.1&rettype=fasta" -O ./reference_mitogenomes/Loxodonta_africana_mtDNA.fasta
head ./reference_mitogenomes/Loxodonta_africana_mtDNA.fasta
cd reference_mitogenomes
bowtie2-build Loxodonta_africana_mtDNA.fasta Loxodonta_africana_mtDNA.fasta
cd ../phylogenetic_placement
ls ../reference_mitogenomes
bowtie2 --threads 5 -x ../reference_mitogenomes/Mammuthus_primigenius_mtDNA.fasta -U PRI-TJPGK-CATN-26-28.elephantidae.fq.gz --no-unal | samtools view -q 30 -bS - > PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.bam
bowtie2 --threads 5 -x ../reference_mitogenomes/Loxodonta_africana_mtDNA.fasta -U PRI-TJPGK-CATN-26-28.elephantidae.fq.gz --no-unal | samtools view -q 20 -bS - > PRI-TJPGK-CATN-26-28.Loxodonta_africana.bam
bowtie2 --threads 5 -x ../reference_mitogenomes/Loxodonta_africana_mtDNA.fasta -U PRI-TJPGK-CATN-26-28.elephantidae.fq.gz --no-unal | samtools view -q 30 -bS - > PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.bam
samtools flagstat PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.bam | head -1
samtools flagstat PRI-TJPGK-CATN-26-28.Loxodonta_africana.bam | head -1
samtools flagstat PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.bam | head -1
samtools sort PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.bam > PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.bam
samtools sort PRI-TJPGK-CATN-26-28.Loxodonta_africana.bam > PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.bam
samtools sort PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.bam > PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.bam
samtools depth -a PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.bam | awk '{sum+=$3; n++} END {if (n > 0) print sum/n; else print "NA"}'
samtools depth -a PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.bam | awk '{sum+=$3; n++} END {if (n > 0) print sum/n; else print "NA"}'
samtools depth -a PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.bam | awk '{sum+=$3; n++} END {if (n > 0) print sum/n; else print "NA"}'
angsd -dofasta 2 -docounts 1 -minmapq 30 -minq 25 -i PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.bam -out PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort
gzip -d PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.fa.gz
angsd -dofasta 2 -docounts 1 -minmapq 20 -minq 25 -i PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.bam -out PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort
gzip -d PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.fa.gz
angsd -dofasta 2 -docounts 1 -minmapq 30 -minq 25 -i PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.bam -out PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort
gzip -d PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.fa.gz
```

## Next, we need to individually correct the headers in the three new consensus sequences
```
nano PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.fa
```
Make the edit by replacing '>NC_007596.2' with '>sample26_mamPri_mq30' on the first line. Exit with 'Ctrl+X' followed by 'y' followed by 'enter'.
```
nano PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.fa
```
Make the edit by replacing '>NC_007596.2' with '>sample26_loxAfr_mq20' on the first line. Exit with 'Ctrl+X' followed by 'y' followed by 'enter'.
```
nano PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.fa
```
Make the edit by replacing '>NC_007596.2' with '>sample26_loxAfr_mq30' on the first line. Exit with 'Ctrl+X' followed by 'y' followed by 'enter'.

## Lastly, run these commands (can be done in one)
```
cat Elephantidae_45_mtDNA.fa PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.fa PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.fa PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.fa PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.fa > 45_elephantidae_sample26_v2.fa
mafft --thread 5  45_elephantidae_sample26_v2.fa > 45_elephantidae_sample26_v2.mafft
raxml-ng --all --msa 45_elephantidae_sample26_v2.mafft --model GTR+G --prefix EleMT_v2 --threads 5 --seed 2 --bs-trees 200 --outgroup "ENA|EF632344|EF632344.1.Mammut.americanum.mitochondrion.complete.genome.","ENA|KY364233|KY364233.1.Mammut.americanum.mitochondrion.complete.genome." --redo
cp EleMT_v2.raxml.support EleMT_v2.raxml.support.tre
```

The EleMT_v2.raxml.support.tre tree file can be downloaded and visualized on http://etetoolkit.org/treeview/ or with FigTree (https://github.com/rambaut/figtree/releases)

Are there any differences in the mitogenome branch lengths and their phylogenetic positions? Why might there be these differences?

# Optional additional phylogenetic placement exercise 2: mapDamage plots of the Elephantidae reads
We can run mapDamage as an alternative way of visualizing DNA damage.
```
conda activate env3
mapDamage -i PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.sort.bam -r ~/course/wdir/reference_mitogenomes/Mammuthus_primigenius_mtDNA.fasta -l 150 --merge-reference-sequences --no-stats -d ./mapDamage_PRI-TJPGK-CATN-26-28_mamPri_mq20 -y 0.5 -m 25 -t Elephantidae_PRI-TJPGK-CATN-26-28_mamPri_mq20
mapDamage -i PRI-TJPGK-CATN-26-28.Mammuthus_primigenius.mq30.sort.bam -r ~/course/wdir/reference_mitogenomes/Mammuthus_primigenius_mtDNA.fasta -l 150 --merge-reference-sequences --no-stats -d ./mapDamage_PRI-TJPGK-CATN-26-28_mamPri_mq30 -y 0.5 -m 25 -t Elephantidae_PRI-TJPGK-CATN-26-28_mamPri_mq30
mapDamage -i PRI-TJPGK-CATN-26-28.Loxodonta_africana.sort.bam -r ~/course/wdir/reference_mitogenomes/Loxodonta_africana_mtDNA.fasta -l 150 --merge-reference-sequences --no-stats -d ./mapDamage_PRI-TJPGK-CATN-26-28_loxAfr_mq20 -y 0.5 -m 25 -t Elephantidae_PRI-TJPGK-CATN-26-28_loxAfr_mq20
mapDamage -i PRI-TJPGK-CATN-26-28.Loxodonta_africana.mq30.sort.bam -r ~/course/wdir/reference_mitogenomes/Loxodonta_africana_mtDNA.fasta -l 150 --merge-reference-sequences --no-stats -d ./mapDamage_PRI-TJPGK-CATN-26-28_loxAfr_mq30 -y 0.5 -m 25 -t Elephantidae_PRI-TJPGK-CATN-26-28_loxAfr_mq30
```

Do you see any differences between the four plots? Why might there be these differences?

