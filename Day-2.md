# Day 2 — Unicorn Statistics & Ancient DNA Damage (metaDMG)

Yesterday you ran preprocessing and competitive mapping by hand on
**`PRI-TJPGK-CATN-26-28`** and ended up with ambiguous, multi-mapping
reads. Today we keep using that same sample and BAM — look inside it by
hand, then run it through **Unicorn** (which resolves mapping ambiguity
into a per-reference/per-taxon table), and finally through
**metaDMG**, which tells us whether the reads actually *look ancient*.

## Setup: start an interactive Slurm shell and create the Day 2 directory

You already created the BAM in Day 1. Today we will work in a separate
`day2` directory and copy the Day 1 BAM into it. After logging in to the
server, start an interactive shell on the reserved teaching node:

```bash
srun \
  --reservation=3610-26-00-00 \
  --account=teaching \
  --cpus-per-task=4 \
  --mem=8G \
  --time=04:00:00 \
  --pty bash -l
```

Run the following setup commands inside that interactive Slurm shell:

```bash
sample=PRI-TJPGK-CATN-26-28

mkdir -p /projects/course_3/scratch/$USER/day2
cd /projects/course_3/scratch/$USER/day2
cp -n ../day1/${sample}.bam ${sample}.bam
ln -sfn /projects/course_3/data/day1/fastq/${sample}.fq.gz ${sample}.fq.gz
ln -sfn /projects/course_3/data/day1/metadata/metadata.tsv metadata.tsv

module load samtools

# Unicorn requires a newer libstdc++ than the system default.
export LD_LIBRARY_PATH=/opt/shared_software/shared_envmodules/conda/gcc-14.2.0/lib:${LD_LIBRARY_PATH:-}
```

Use the interactive shell for the short inspection and checking commands in
this material. The larger `samtools sort`, Unicorn, and metaDMG commands are
provided as `sbatch` scripts. Every batch script includes:

```bash
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
```

If `${sample}.bam` is missing, return to [Day 1](day_1.md) and complete the
preprocessing and mapping workflow first.

---

## Part A — Mapping output (BAM)

Before letting a tool compute statistics for you, it's worth computing one
by hand so you know exactly what it means. `samtools view` alone gets you a
long way:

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
and compute %identity by hand — the exact calculation Unicorn's ANI
statistic automates for you:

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

sample=PRI-TJPGK-CATN-26-28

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
sbatch day2_unicorn_alnfilt.slurm
```

Wait until the job has finished before continuing. You can check it with
`squeue -u $USER` and inspect `day2-alnfilt-<jobid>.out`.

| Flag | Meaning |
|---|---|
| `-b` | input BAM |
| `--mode ALLTOP` | keep all of a read's alignments that are tied for the top alignment score, rather than arbitrarily picking one |
| `--outbam` | filtered BAM — only alignments that pass go here |
| `--minani` / `--maxani` | keep alignments whose identity to the reference falls in this range, as a **percentage** (0–100, not a 0–1 fraction) |

This Unicorn build (`v2.5.0`) does not accept `-t` or `--outstat` for
`alnfilt`; including either option makes it print the usage message and exit.

#### Check it worked: compare ANI before vs. after

`--minani 93.00` should visibly shift the alignment-identity distribution
upward — low-identity alignments get dropped. Reuse the %identity one-liner
from Part A to pull every alignment's ANI out of both BAMs:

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

Then a quick mean/median, no extra tools needed:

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

And the same comparison as a plot:

```r
library(ggplot2)
library(dplyr)

before <- read.table("PRI-TJPGK-CATN-26-28.ani_before.txt", col.names = "identity") |>
  mutate(stage = "Before alnfilt")
after <- read.table("PRI-TJPGK-CATN-26-28.ani_after.txt", col.names = "identity") |>
  mutate(stage = "After alnfilt")

ani_df <- bind_rows(before, after) |>
  mutate(stage = factor(stage, levels = c("Before alnfilt", "After alnfilt")))

ggplot(ani_df, aes(x = identity, fill = stage)) +
  geom_histogram(position = "identity", alpha = 0.6, binwidth = 0.5) +
  geom_vline(xintercept = 93, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("#C44E52", "#55A868"), name = NULL) +
  labs(
    title = "Alignment identity before vs. after alnfilt",
    subtitle = "Dashed line = --minani 93.00",
    x = "% identity (ANI)", y = "Alignment count"
  ) +
  theme_bw(base_size = 12)
```

To make this plot in RStudio on your own computer, open a **new terminal on
your laptop** (not on the server and not inside Slurm) and copy both ANI files.
Replace `cgk766` with your own KUID if necessary:

```bash
USER=<userID>
DESTINATION=~/Downloads
scp $USER@mjolnirgate01fl:/projects/course_3/scratch/$USER/day2/PRI-TJPGK-CATN-26-28.ani_before.txt $DESTINATION
scp $USER@mjolnirgate01fl:/projects/course_3/scratch/$USER/day2/PRI-TJPGK-CATN-26-28.ani_after.txt $DESTINATION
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

sample=PRI-TJPGK-CATN-26-28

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
sbatch day2_unicorn_refstats.slurm
```

| Flag | Meaning |
|---|---|
| `-b` | filtered BAM from `alnfilt` |
| `--minreads` | drop references with fewer than this many supporting reads |
| `--outbam` | BAM re-written after the `--minreads` cutoff |
| `--outstat` | one row per surviving reference — breadth, coverage, ANI, etc. |
| `--names` / `--nodes` / `--acc2tax` | NCBI taxonomy files and the accession-to-taxid map, required for taxonomy reporting |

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

sample=PRI-TJPGK-CATN-26-28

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
sbatch day2_unicorn_taxstats.slurm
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
genus, or family), zoomed out."

Unicorn reports two types of statistics. **Per-read** statistics
describe individual reads and drive the filtering decisions. **Per-reference / per-taxon** statistics describe the whole
picture once reads are pooled together, and are what you'll actually read
in `refstats` / `taxstats` — the last column below says which file(s) each
one actually comes from.

### 1. Per-read statistics

| Statistic | What it shows | Watch for | Source |
|---|---|---|---|
| **Duplicity** | the average number of times a k-mer has been seen | duplicity close to 1 is equivalent to no duplicated k-mers, you can sometimes have low duplicity when coverage is high | `taxstats` (`duplicity`) |
| **Dust complexity** | flags low-complexity reads (near-homopolymer or repetitive sequence, e.g. `AAAAAAAAAAAAAAAA`) | these get filtered before mapping (this is the `sga preprocess` step from Day 1) — they align everywhere and carry no real signal | `refstats` (`mdust`, `std_dust`) |
| **Read length distribution** | mean/median/mode/min/max aligned read length | ancient DNA typically peaks short (often ~30–60 bp) and decays with a long tail — a flat distribution or a peak at your read-length cap can be a sign of modern contamination | both |
| **ANI (Average Nucleotide Identity)** | how closely each aligned read matches the reference, as a percentage | a high, tight peak near 100% = confident matches to that exact reference; a wide or lower-centered spread means the reads are closer to a *relative* of the reference than the reference itself | both |

### 2. Per-reference / per-taxon statistics

| Statistic | What it shows | Watch for | Source |
|---|---|---|---|
| **Breadth of coverage** | the fraction of the reference genome with at least one read covering it | low breadth = reads pile onto one small region — weak evidence, even with a decent read count | both |
| **Mean coverage** | average read depth across the genome | how much evidence you have overall, independent of *where* it sits | both |
| **Coverage evenness / Gini coefficient** | how evenly depth is spread across covered positions | low Gini = depth is spread out evenly (good); high Gini = a handful of positions dominate the depth (suspicious — often a repeat region or artifact) | `refstats` only (`gini`, `n_gini`, `evenness_cov`) |
| **Observed vs. expected breadth** | the ratio of the breadth you actually see to what you'd statistically expect given the read count | close to 1.0 = coverage matches expectation; well below 1.0 = patchy, reads are clumping instead of spreading out | both |
| **End bias (TAD80)** | whether coverage concentrates near the two ends of the reference rather than spreading through the middle | end-biased coverage is a red flag — often an artifact of the reference assembly or repetitive terminal sequence, not real biological signal | `refstats` only (`tad80`) |
| **Site density** | how many distinct covered positions there are per kb of reference | very sparse site density despite reasonable mean coverage means depth is concentrated in very few spots | both |


### Exercise

1. Run all three Unicorn steps on `${sample}.bam`.
2. Open `${sample}.refstats` and pick any reference with a high read count

   ```bash
   column -t ${sample}.refstats | less -S
   ```

3. For that row, look through each per-reference statistic above and discuss the values. Would you think this taxon/reference is true biological signal. Explain why?

### Visualizing `refstats` to pick thresholds

Rather than guessing threshold values for `alnfilt`/`refstats` and hoping
for the best, plot the statistics first and see where your data actually
falls:

NOTE: This is an example of what you can plot from the data. Please feel free to edit and explore further. 
```r
library(ggplot2)
library(dplyr)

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

### `refstats` column glossary

The `refstats` header has 29 columns:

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

### Plotting `refstats` and `taxstats`

The Step 3 batch job already created species-, genus-, and family-level
`taxstats`, so no additional Unicorn run is needed here. Check the files from
the interactive shell:

```bash
ls -lh ${sample}.{species,genus,family}.taxstats
head ${sample}.genus.taxstats
```

Exercise 
Explore the taxstats at species, genus and family level the same way you did for refstats. What additional columns do you seen now compared to refstats? How do the values compare across the taxonomic ranks? 

Download the files. Try and come up with some plots that might help with setting thresholds for filtering. You can get inspiration from this R script [`unicorn_stats_exploration.R`](unicorn_stats_exploration.R)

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

sample=PRI-TJPGK-CATN-26-28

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
sbatch day2_metadmg.slurm
```

| Flag | Meaning |
|---|---|
| `--sim_score_low` / `--sim_score_high` | keep alignments whose similarity to the reference falls in this range (0–1) — same idea as Unicorn's ANI window, but this one is metaDMG's own |
| `--how_many 15` | how many positions from each fragment end go into the damage estimate |
| `--weight_type 1` | how a multi-mapping read's LCA assignment is weighted: `0` gives every alignment full weight (a read mapping to 3 places gets counted 3 times); `1` splits the read's weight fractionally across its alignments so it always sums to 1 read total. `1` is the recommended default |
| `--lca_rank family` | rank to which the statistics are summarised |
| `--fix_ncbi 0` | whether to auto-correct known NCBI taxonomy naming quirks |
| `--showfits 2` | fit the damage-decay model at both ends of the read |
| `--lib ss` | library type: single-stranded (`ss`) — this course's libraries are ssDNA, so damage is expected to concentrate at the 5′ end only (no complementary 3′ G→A signal the way double-stranded `ds` libraries show) |


### Exploring the LCA output by hand

The `lca` step above also writes `${sample}.sort.alnfilt.lca.gz` — one line
per read, giving its full taxonomic classification path. 

```bash
zcat ${sample}.sort.alnfilt.lca.gz | head -20
```

Lets get all reads classified under Carnivora (foxes, bears, etc.)

```bash
zcat ${sample}.sort.alnfilt.lca.gz | grep 'Carnivora' | head
```

#### Exercise

1. Pick a family you can see in the output (e.g. `grep 'Canidae'` if it's
   present in your sample) and count how many reads were classified there
   versus only resolved to a higher rank like order.

### Reading the damage table, simply

`aggregate` produces one row per taxon, with a block of columns per
position from each end of the fragment — `fwdx0`, `fwdx1`, … `fwdx14` =
observed C→T frequency at the 5′ end (position 0 is the very first base);
`fwf0`, `fwf1`, … = the fitted/modelled frequency there; `fwdxConf0`, … =
the confidence interval around each observed value. The **same five
columns exist again, prefixed `bw` instead of `fw`, for the 3′ end**.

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

sample=PRI-TJPGK-CATN-26-28

for GENUS in Vulpes SomeOtherGenus; do   # your good and bad examples
  zcat ${sample}.sort.alnfilt.lca.gz | grep "$GENUS" | cut -f1 -d: > ${GENUS}.read_ids.txt

  samtools view ${sample}.alnfilt.bam \
    | awk 'NR==FNR{ids[$1]; next} $1 in ids {print length($10)}' ${GENUS}.read_ids.txt - \
    > ${GENUS}.fraglen.txt
done
```

Submit it with:

```bash
sbatch day2_fragment_lengths.slurm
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

```bash
module load gcc/13.2.0
module load openjdk/20.0.0
module load R
cd /projects/course_3/scratch/$USER/day2
R
```
Then in R
```R
# if libraries are not installed. try
# install.libraries(c("dplyr", "readr", "purrr"))
library(dplyr)
library(readr)
library(purrr)   # map_dfr() -- runs a function once per sample and stacks the results

# Discover samples from post_mapping_sample.list if it exists (written by
# day2_batch_post_mapping.sh), otherwise fall back to scanning for
# *.species.taxstats files in the working directory. Either way we end up
# with a plain character vector of sample_ids, e.g.
# c("PRI-TJPGK-CATN-26-28", "PRI-TJPGK-CATN-96-98", ...) -- always the
# sample's file name with its extension stripped off.
sample_ids <- if (file.exists("post_mapping_sample.list")) {
  readLines("post_mapping_sample.list")
} else {
  sub("\\.species\\.taxstats$", "", list.files(pattern = "\\.species\\.taxstats$"))
}
message("Found ", length(sample_ids), " sample(s): ", paste(sample_ids, collapse = ", "))

# Reads one sample's taxstats file at one rank (species/genus/family), and
# tags every row with which rank and which sample_id it came from -- both
# needed later so rows from different samples/ranks don't get confused
# with each other once everything is stacked together.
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

# map_dfr(sample_ids, f) calls f() once per sample and row-binds every
# result into one data frame -- here that's read_taxstats() called for
# all three ranks, for every sample, all stacked into one table.
taxstats_all <- map_dfr(sample_ids, function(s) {
  bind_rows(read_taxstats(s, "species"), read_taxstats(s, "genus"), read_taxstats(s, "family"))
})

# Same idea as read_taxstats(), but for the metaDMG aggregate output --
# one row per (sample, taxon) with all the damage statistics. Note:
# metaDMG's own header does NOT include mean_alnani or duplicity -- those
# are Unicorn-only columns, in taxstats_all above.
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

# The actual merge: for every (sample_id, taxon) combination, attach the
# matching metaDMG damage row onto the Unicorn taxstats row. Joining on
# BOTH `sample_id` and `taxid` matters -- taxid alone would wrongly merge
# the same taxon across DIFFERENT samples into one row, since taxids
# repeat across samples but (sample_id, taxid) pairs don't. `suffix`
# controls what gets appended to any column name that exists in BOTH
# tables -- e.g. `name` and `rank` exist in both taxstats and metaDMG's
# own output, so they become `name_unicorn`/`name_metadmg` and
# `rank_unicorn`/`rank_metadmg`. Columns unique to one table (like
# Unicorn's `mean_alnani`/`duplicity`, or metaDMG's `A`/`Zfit_new`) keep
# their plain, un-suffixed name.
merged <- taxstats_all |>
  left_join(damage_all, by = c("sample_id", "taxid"), suffix = c("_unicorn", "_metadmg"))

# ---------------------------------------------------------------------------
# Bring in sample-level metadata (site, date, etc.), if you have it. This
# course's metadata file ships at
# /projects/course_3/data/day1/metadata/metadata.tsv and identifies each
# sample by its `sample_id` column -- the same name used throughout this
# script, so no renaming is needed for the join.
# ---------------------------------------------------------------------------
metadata_path <- "metadata.tsv"

if (file.exists(metadata_path)) {
  metadata <- read_tsv(metadata_path, show_col_types = FALSE)
  # left_join keeps every row of `merged` and adds matching metadata
  # columns; a sample with no metadata match just gets NA there, rather
  # than being dropped from the table entirely.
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

### Exercise

Submit the Unicorn and metaDMG batch jobs for each sample, and run the merging
script once all jobs have finished.

---

## Part F — Exploring filter thresholds interactively

Every filtering decision so far — `alnfilt`'s `--minani`, `refstats`'s
`--minreads`, the ANI/breadth thresholds you tried in Part C — has been
"pick a value, rerun a command, wait." Now that Unicorn and metaDMG's
output are merged into one table, you can explore thresholds directly in R
instead: change a number, rerun, and immediately see which taxa flip from
kept to removed — and why.

Download [`dashboard.R`](dashboard.R) and open it in RStudio.

It: # Comment this is to be updated. 
- Loads a TSV file (we have previously generated this)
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

## Part G — Putting it all together: one script

```bash
#!/usr/bin/env bash
#SBATCH --job-name=day2-pipeline
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=day2-pipeline-%j.out

# day2-pipeline.slurm
# Preprocessing (Day 1) -> Competitive mapping (Day 1)
# -> Unicorn (Day 2) -> metaDMG damage (Day 2)
# Usage: sbatch day2-pipeline.slurm PRI-TJPGK-CATN-26-28.fq.gz

set -euo pipefail

cd /projects/course_3/scratch/$USER/day2
module load fastp vsearch sga bowtie2 samtools
export LD_LIBRARY_PATH=/opt/shared_software/shared_envmodules/conda/gcc-14.2.0/lib:${LD_LIBRARY_PATH:-}

SAMPLE="${1:?Usage: $0 <reads.fq.gz>}"
BASE="${SAMPLE%.fq.gz}"
DB="/projects/course_3/data/day1/db/aegenomics.db3"
THREADS=4
TAXDUMP="/projects/course_3/data/day1/taxonomy"
ACC2TAX="${TAXDUMP}/acc2taxid.map2.gz"

log() { printf "[%s] %s\n" "$(date +%H:%M:%S)" "$1"; }

# --- Preprocessing (Day 1) ---
log "fastp"
fastp -i "$SAMPLE" -o "${BASE}.ppm.fq" \
  -V -D --dup_calc_accuracy 5 -g -x -q 30 -e 25 -l 30 -y -c -p \
  -h "${BASE}.fastp.report.html" -w "$THREADS"

log "vsearch"
vsearch --fastx_uniques "${BASE}.ppm.fq" --fastqout "${BASE}.ppm.vs.fq" \
  --minseqlength 30 --strand both

log "sga preprocess"
sga preprocess --dust-threshold=1 -m 30 "${BASE}.ppm.vs.fq" -o "${BASE}.ppm.vs.d4.fq"
gzip -f "${BASE}.ppm.vs.d4.fq"

# --- Competitive mapping (Day 1) ---
log "bowtie2"
bowtie2 --threads "$THREADS" -k 100 -x "$DB" \
  -U "${BASE}.ppm.vs.d4.fq.gz" --no-unal \
  2> "${BASE}.bowtie2.log" | samtools view -bS - > "${BASE}.bam"

# --- Unicorn workflow (Day 2) ---
log "name-sorting BAM for Unicorn"
samtools sort -n -@ "$THREADS" -m 4G \
  -o "${BASE}.qsorted.bam" "${BASE}.bam"

log "/projects/course_3/apps/unicorn/unicorn alnfilt"
/projects/course_3/apps/unicorn/unicorn alnfilt -b "${BASE}.qsorted.bam" --mode ALLTOP \
  --outbam "${BASE}.alnfilt.bam" \
  --minani 93.00 --maxani 100.00

log "/projects/course_3/apps/unicorn/unicorn refstats"
/projects/course_3/apps/unicorn/unicorn refstats -b "${BASE}.alnfilt.bam" -t "$THREADS" --minreads 3 \
  --outbam "${BASE}.alnfilt.unicorn.bam" --outstat "${BASE}.refstats" \
  --names "${TAXDUMP}/names.dmp" --nodes "${TAXDUMP}/nodes.dmp" \
  --acc2tax "$ACC2TAX"

log "/projects/course_3/apps/unicorn/unicorn taxstats (species/genus/family)"
for rank in species genus family; do
  /projects/course_3/apps/unicorn/unicorn taxstats -b "${BASE}.alnfilt.bam" -t "$THREADS" \
    -o "${BASE}.${rank}.taxstats.bam" \
    --names "${TAXDUMP}/names.dmp" --nodes "${TAXDUMP}/nodes.dmp" \
    --acc2tax "$ACC2TAX" -k 17 \
    --outstat "${BASE}.${rank}.taxstats" --minreads 3 --rank "$rank"
done

# --- metaDMG damage estimation (Day 2) ---
log "sorting for metaDMG"
samtools sort -n -@ "$THREADS" -m 4G \
  -o "${BASE}.sort.alnfilt.bam" "${BASE}.alnfilt.bam"

log "metaDMG lca"
/projects/course_3/apps/metaDMG-cpp/metaDMG-cpp lca \
  --names "${TAXDUMP}/names.dmp" --nodes "${TAXDUMP}/nodes.dmp" \
  --acc2tax "$ACC2TAX" \
  --sim_score_low 0.93 --sim_score_high 1.0 \
  --how_many 15 --weight_type 1 --lca_rank family --fix_ncbi 0 --threads "$THREADS" \
  --bam "${BASE}.sort.alnfilt.bam" \
  --out_prefix "${BASE}.sort.alnfilt"

log "metaDMG dfit"
/projects/course_3/apps/metaDMG-cpp/metaDMG-cpp dfit \
  "${BASE}.sort.alnfilt.bdamage.gz" --threads "$THREADS" \
  --names "${TAXDUMP}/names.dmp" --nodes "${TAXDUMP}/nodes.dmp" \
  --showfits 2 --nopt 10 \
  --nbootstrap 20 --seed 1234 --lib ss \
  --out_prefix "${BASE}.sort.alnfilt"

log "metaDMG aggregate"
/projects/course_3/apps/metaDMG-cpp/metaDMG-cpp aggregate \
  "${BASE}.sort.alnfilt.bdamage.gz" \
  --names "${TAXDUMP}/names.dmp" --nodes "${TAXDUMP}/nodes.dmp" \
  --lcastat "${BASE}.sort.alnfilt.stat.gz" \
  --dfit "${BASE}.sort.alnfilt.dfit.gz" \
  --out_prefix "${BASE}.sort.alnfilt.agg"

log "Done. Key outputs: ${BASE}.{species,genus,family}.taxstats, ${BASE}.sort.alnfilt.agg.stat.gz, ${BASE}.sort.alnfilt.lca.gz"
log "Next: pick a genus and build its fraglen.txt (Part D), then run"
log "  metadmg_damage_plots.R, unicorn_stats_exploration.R, the Part E merge script, and explore_filters.R."
```

That's Day 2 and 3. You've now run, read, and interpreted — not just executed —
the full chain: preprocessing, competitive mapping, Unicorn's coverage
statistics, metaDMG's damage authentication, and merging both tools'
output into one table ready for a dashboard or plotting script.



# quicksand and kallisto analysis

Unfortunately we couldn't get quicksand to run on the virtual machines, so I ran quicksand on the test samples and then copied the output to `/projects/course_3/data/day3/results/quicksand/`.

## activate environments, etc

```
module load kallisto
kallisto --version

qsdir=/projects/course_3/data/day3/results/quicksand
refdir=/projects/course_3/data/day3/db/refseq_mtdna_genomes_byfam

ls $qsdir
ls $refdir | head

find $qsdir | head

```

## Refseq mtDNA genomes

Refseq mtDNA genomes are in $refdir, organized by Family.

Quicksand output is also organized by Family:

```
ls $qsdir/out
```


## look at the quicksand final_report.tsv
```
less -S $qsdir/final_report.tsv

awk 'NR == 1 || ($22 == "++" && $24 > 500)' $qsdir/final_report.tsv | less
```


## get the ancient families with at least 500 reads

```
ancient_fams=$(awk '$22 == "++" && $24 > 500' $qsdir/final_report.tsv | cut -f11)
echo $ancient_fams
```



## Do kallisto analysis on only the ancient families

```
mkdir -p /projects/course_3/scratch/groupX/day2/kal
cd /projects/course_3/scratch/groupX/day2/kal
```


## get the quicksand extracted reads for each ancient family

```
for fam in $ancient_fams ; do
   b=$qsdir/out/$fam/1-extracted/PRI-TJPGK-CATN-26-28.fq_extractedReads-$fam.bam
   samtools fastq $b | gzip -c > $fam.reads.fq.gz
done
```


## make sure we have the concatenated refs
```
for fam in $ancient_fams ; do
   ls $refdir/$fam.fasta.gz
   zcat $refdir/$fam.fasta.gz | grep -c '>'
done
```

## make a kallisto index for the ancient families
```
for fam in $ancient_fams ; do
   ls $refdir/$fam.fasta.gz
   kallisto index -i $fam.k21.idx -k21 $refdir/$fam.fasta.gz
done
```


## quantify the read counts per family
```
for fam in $ancient_fams ; do
   kallisto quant -o $fam.kal --single -l50 -s10 -i $fam.k21.idx $fam.reads.fq.gz
done
```

## look at the top hits


```
sort -k5,5nr Hominidae.kal/abundance.tsv
```

## Top 10 hits from each family

```
for fam in $ancient_fams ; do
   echo
   echo $fam
   sort -k5,5nr $fam.kal/abundance.tsv | awk '{print $4, $1}' | head
done
```


## Let's try to get further down in the human mtDNA tree!


```
kallisto index -i hominin_mtdna.noest.fa.k21.idx -k21 $refdir/../hominin_mtdna.noest.fa

kallisto quant -o hominin_mtdna.noest.kal --single -l50 -s10 -i hominin_mtdna.noest.fa.k21.idx Hominidae.reads.fq.gz
```





# Further authentication steps

Now that we have produced/found out likely ancient dataset for taxa showing damage with mean read length > 35 and also verified a few animal taxa in the profiles we could go back and use the Rscripts for the read length plotting we used yesterday and replace the overall super kingdoms with taxa that would be interesting and or necessary to have further verifications for. 

## OBS needs reporting of the finding above and extraction of the reads for depth of coverage and phylo placement.


```
conda activate env1
```

Nuclear and mito genomes can be downloaded from any source here we use [NCBI](https://www.ncbi.nlm.nih.gov/nuccore/MF770243.1?report=fasta). 

Now lets check the accession number/ID in the header of the fasta
```
head -1 MF770243.1.fa
```

And then check that the accession to taxid matches in the ncbi taxonomy 
```
zgrep MF770243 ../../../data/shared/taxonomy/acc2taxid.map.gz
```
Now the third column is the taxid, let's double check on ncbi what species this taxid belongs to [NCBI taxonomy id](https://www.ncbi.nlm.nih.gov/Taxonomy/TaxIdentifier/tax_identifier.cgi). Is this correct? If so, then let's map the reads up against it, but first we build a new small database to map against it. 

index the genome
```
bowtie2-build MF770243.1.fa MF770243.1.fa

```
map reads againt it
```
for file in *vs.fq.gz
do
bowtie2 -U ../PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz -x NC_001941.1.fa --no-unal --threads 5 | samtools view -bS - > PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.bam 
done &> ovis_map.log

```
Lets check depth of each position
```
samtools depth PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam
```
we can now cut out the coverage per position
```
samtools depth PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam | cut -f3
```

```
samtools depth PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam | cut -f3 | datamash mean 1
```
if you forget to set the -a option the depth it will be depth per covered base, which is the correct way to report this.

```
samtools depth -a PRI-TJPGK-CATN-224-226.fq.gz.vs.fq.gz.ovis.sort.bam | cut -f3 | datamash mean 1
```



