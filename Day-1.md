# Day 1 — Preprocessing & Competitive Mapping

Today you will work with a real sample from the cluster: **`PRI-TJPGK-CATN-26-28.fq.gz`**.
Every command below is written to match the actual flags and file-naming
convention used in the metagenomic pipeline, `holi.sh`. Today, you will learn step-by-step how the pipeline processes ancient environmental sequence data, and why each step is needed.

## Setup

All server-side commands in this exercise must be run through Slurm rather
than directly on the login node. After logging in to the server, start an
interactive Slurm shell on the reserved teaching node. Please only start one interactive slurm session per group.

```bash
srun \
  --reservation=3610-26-00-00 \
  --account=teaching \
  --mem=32G \
  --cpus-per-task=5 \
  --time=04:00:00 \
  --pty bash -l
```

Run all of the server-side commands below inside this Slurm shell. If you
instead put commands into a Slurm job script, the script must include these
two lines:

```bash
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
```

```bash
mkdir -p /projects/course_3/scratch/$USER/day1
cd /projects/course_3/scratch/$USER/day1
ln -s /projects/course_3/data/day1/fastq/PRI-TJPGK-CATN-26-28.fq.gz .
```

Load the tools we need:

```bash
module load fastp vsearch sga bowtie2 samtools
```

**Look at the raw data before doing anything to it:**

```bash
zcat PRI-TJPGK-CATN-26-28.fq.gz | head -40
```

Then check if reads are all the same length:

```bash
zcat PRI-TJPGK-CATN-26-28.fq.gz | awk 'NR%4==2{print length($0)}' | sort -n | uniq -c
```

If every read is one length, that's a strong sign it has **not** been
adapter-trimmed yet — real fragments have a spread of lengths. That's exactly
what preprocessing fixes.

---

## Part A — Preprocessing (three steps)

`holi.sh` runs preprocessing in **three** chained steps, each producing a
file whose name records what's been done to it so far:

```
sample.fq.gz  →  sample.ppm.fq  →  sample.ppm.vs.fq  →  sample.ppm.vs.d4.fq.gz
                  (fastp)           (vsearch)             (sga + gzip)
```

`ppm` = trimmed, `vs` = vsearch-deduplicated, `d4` = low-complexity filtered.

### Step 1 — `fastp`


```bash
sample=PRI-TJPGK-CATN-26-28

fastp \
  -i ${sample}.fq.gz \
  -o ${sample}.ppm.fq \
  -V \
  -D --dup_calc_accuracy 5 \
  -g -x -q 30 -e 25 -l 30 -y -c -p \
  -h ${sample}.fastp.report.html \
  -w 2
```

This is `holi.sh`'s single-end `fastp` call verbatim. Every flag, in plain
terms:

| Flag | Meaning |
|---|---|
| `-i` | input FASTQ |
| `-o` | output FASTQ |
| `-V` | verbose logging |
| `-D` | enable deduplication |
| `--dup_calc_accuracy` | how carefully to check for duplicates, 1 (fast/loose) to 6 (slow/strict) |
| `-g` | detect and trim polyG tails (default 10 bp) — a common Illumina NovaSeq artifact |
| `-x` | detect and trim polyX tails (default 10 bp) |
| `-q 30` | a base needs Q30+ (PHRED) to count as high quality |
| `-e 25` | discard the read if its **average** quality is below Q25 |
| `-l 30` | discard reads shorter than 30 bp after trimming |
| `-y` | enable low-complexity filtering — the percentage of bases that differ from the *next* base has to clear a threshold (default 30, tunable with `-Y`) |
| `-c` | base correction using overlap information — only really acts on paired-end reads, but `holi.sh` always includes it |
| `-p` | overrepresented-sequence analysis (counts sequences of length 10/20/40/100 bp), feeds the HTML report |
| `-h` | write an HTML QC report — open this in a browser |
| `-w` | number of worker threads |

> **If your data were paired-end** (separate `R1`/`R2` files), the
> command adds three more flags and merges the pair into one
> read: `-I <R2 file>` (reverse input), `-m --merged_out <sample>.ppm.fq`
> (merge forward+reverse into one output), and
> `--detect_adapter_for_pe` (auto-detect adapters using both reads instead
> of guessing from one). Everything else stays the same. Today's file is
> already single-end, so we skip those three.

### Step 2 — `vsearch` removal of PCR duplicates

```bash
vsearch \
  --fastx_uniques ${sample}.ppm.fq \
  --fastqout ${sample}.ppm.vs.fq \
  --minseqlength 30 \
  --strand both
```

| Flag | Meaning |
|---|---|
| `--fastx_uniques` | find duplicate sequences in the FASTQ/FASTA input |
| `--fastqout` | write the deduplicated reads here |
| `--minseqlength` | minimum read length to keep |
| `--strand both` | check for duplicates on either strand — a molecule sequenced from the opposite strand is still the same duplicate |

`fastp -D` already deduplicated using a fast hash; `vsearch` is a second,
stricter, sequence-level pass that catches anything left over.

### Step 3 — `sga preprocess` (low-complexity filter)

This is the step the simplified version of this material skipped, but
`holi.sh` always runs it — low-complexity (near-homopolymer, repetitive)
reads map everywhere non-specifically and need to go before mapping:

```bash
sga preprocess \
  --dust-threshold=1 \
  -m 30 \
  ${sample}.ppm.vs.fq \
  -o ${sample}.ppm.vs.d4.fq

gzip ${sample}.ppm.vs.d4.fq
```
| Flag | Meaning |
|---|---|
| `--dust-threshold=1` | measure of read complexity based on  trinucleotide counts. filter reads with dust score above 1 |
| `-m` | minimum read length |

### Exercise A

1. Run all three steps above.
2. Count reads at every stage. Why do we divide by 4?:

   ```bash
   for f in ${sample}.fq.gz ${sample}.ppm.fq ${sample}.ppm.vs.fq ${sample}.ppm.vs.d4.fq.gz; do
     echo "$f: $(zcat -f "$f" | wc -l | awk '{print $1/4}') reads"
   done
   ```

3. **Get the full picture with `seqkit stats`**. Here we will generate a TSV with one row per step. We will reuse these for plotting later (in Part C, and again in Day 2):

   ```bash
   module load seqkit

   echo -e "stage\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tQ1\tQ2\tQ3\tsum_gap\tN50\tN50_num\tQ20(%)\tQ30(%)\tAvgQual\tGC(%)\tsum_n" \
     > ${sample}.seqkit_stats.tsv

   for pair in "${sample}.fq.gz:raw" "${sample}.ppm.fq:trimmed" \
               "${sample}.ppm.vs.fq:deduplicated" "${sample}.ppm.vs.d4.fq.gz:final"; do
     f="${pair%%:*}"; label="${pair##*:}"
     stats=$(seqkit stats -a -T "$f" \
       | awk 'NR==2 {OFS="\t"; for (i=4; i<=NF; i++) printf "%s%s", $i, (i==NF?ORS:OFS)}')
     echo -e "${label}\t${stats}"
   done >> ${sample}.seqkit_stats.tsv

   column -t ${sample}.seqkit_stats.tsv
   ```

   `seqkit stats -a -T` prints one tab-separated line per file (`-T`) with
   every available statistic (`-a`); the `awk` just drops the first three
   columns (file name, format, type) so each row lines up under the header
   above. 

   | Column | Meaning |
   |---|---|
   | `num_seqs` | number of reads at this stage |
   | `sum_len` | total bases across all reads |
   | `min_len` / `avg_len` / `max_len` | shortest, average, longest read |
   | `Q1` / `Q2` / `Q3` | length quartiles — spread, not just the average |
   | `N50` | higher means longer sequences on average, lower means shorter sequences on average |
   | `Q20(%)` / `Q30(%)` | % of bases with quality ≥ Q20 / ≥ Q30 |
   | `GC(%)` | GC content — a sudden shift between stages can flag contamination |

4. **Clean up intermediates.** Once `${sample}.ppm.vs.d4.fq.gz` exists and
   looks right:

   ```bash
   rm ${sample}.ppm.fq ${sample}.ppm.vs.fq
   ```
5. Generate and eyeball the read-length distribution of the final file:

   ```bash
   zcat ${sample}.ppm.vs.d4.fq.gz | awk 'NR%4==2{print length($0)}' \
     | sort -n | uniq -c > ${sample}.readlen.txt

   awk '
   { c[$2]=$1; if ($1>max) max=$1 }
   END {
     for (l=30; l<=80; l++) if (l in c) {
       n = int((c[l]/max)*60)
       printf "%4d | ", l
       for (i=0;i<n;i++) printf "#"
       printf " %d\n", c[l]
     }
   }' ${sample}.readlen.txt
   ```

Try it yourself: adjust `-q`, `-e`, `-l` in the `fastp` command (or
`--dust-threshold`/`-m` in `sga preprocess`) and rerun the whole chain —
watch how the read counts, `seqkit_stats.tsv`, and the length histogram
shift with each change.

---

## Part B — Competitive mapping

Now map the cleaned reads with Bowtie2, allowing each read to report up to
100 alignments (`-k 100`) instead of just the single best one — this is what
"competitive mapping" means, and it's the reason Bowtie2 (not BWA) is used
here.

```bash
k=100
bowtie2 \
  --threads 5 -k $k \
  -x /projects/course_3/data/day1/db/aegenomics.db3 \
  -U ${sample}.ppm.vs.d4.fq.gz \
  --no-unal \
  2> ${sample}.bowtie2.log \
  | samtools view -bS - > ${sample}_k${k}.bam
```

> **On `-k`:** `-k 100` is enough for a small demonstration database like
> `aegenomics.db3`. The full holi.sh pipeline maps against a eukaryotic
> reference split into 129 separate chunks, and there `-k` goes up to
> `1000` — a larger, more genome-rich database means a read can plausibly
> have far more equally-good origins.

### Exercise B

1. Run the mapping command and read the summary printed to
   `${sample}.bowtie2.log`. You should see something like:

   ```
   3667390 reads; of these:
     3667390 (100.00%) were unpaired; of these:
       3471919 (94.67%) aligned 0 times
       87358 (2.38%) aligned exactly 1 time
       108113 (2.95%) aligned >1 times
   5.33% overall alignment rate
   ```

2. Find a read that aligned more than once and look at its alignment rows:

   ```bash
   ln -s ${sample}_k${k}.bam ${sample}.bam
   samtools sort -o ${sample}.sorted.bam ${sample}.bam
   samtools index ${sample}.sorted.bam
   samtools view ${sample}.sorted.bam | awk '{print $1}' | sort | uniq -c | sort -rn | head
   samtools view ${sample}.sorted.bam | grep "<read_id_here>"
   ```

   Compare position (column 4) and mapping quality (column 5) across its
   rows. What do you observe?

Try it yourself: rerun with a smaller `-k` (e.g. `-k 5`) and compare the
alignment summary and how many multi-mapping reads you can still find.

---

## Part C — QC statistics: from ad hoc checks to a formal, plottable table

### Mapped vs. uniquely mapped reads

```bash
samtools view -c ${sample}.bam                                # total alignment records
samtools view ${sample}.bam | cut -f1 | sort -u | wc -l       # unique reads that mapped anywhere
```

Total alignments does not have to equal the number of unique reads that mapped to the database. Why is this the case?

### Build one QC row for this sample

Pull the read counts straight out of the table you already built instead of
recomputing them:

```bash
input=$(awk -F'\t' '$1=="raw"{print $2}' ${sample}.seqkit_stats.tsv)
prepro=$(awk -F'\t' '$1=="final"{print $2}' ${sample}.seqkit_stats.tsv)
total_aln=$(samtools view -c ${sample}.bam)
uniq_mapped=$(samtools view ${sample}.bam | cut -f1 | sort -u | wc -l)

echo -e "sample\tinput_reads\tpreprocessed_reads\ttotal_alignments\tunique_mapped_reads" > qc_summary.tsv
echo -e "${sample}\t${input}\t${prepro}\t${total_aln}\t${uniq_mapped}" >> qc_summary.tsv
column -t qc_summary.tsv
```

### Plotting `qc_summary.tsv` — in RStudio, on your own computer

This part runs locally, not on the cluster. Download `qc_summary.tsv` (and
`metadata.tsv`, if you have it) to your own machine first.

> **Important:** Open a **new terminal on your own laptop** for the commands
> below. Do not run them on the server or inside the Slurm shell. Replace
> `cgk766` with your own KUID if necessary.

```bash
USER=<userID>
DESTINATION=~/Downloads
rsync -av $USER@mjolnirgate01fl:/projects/course_3/scratch/$USER/day1/qc_summary.tsv $DESTINATION
rsync -av $USER@mjolnirgate01fl:/projects/course_3/data/day1/metadata/metadata.tsv $DESTINATION
rsync -av $USER@mjolnirgate01fl:/projects/course_3/data/day1/plot_qc_summary.R $DESTINATION
```

The first time you connect, you may be asked:

```text
Are you sure you want to continue connecting (yes/no/[fingerprint])? yes
```

Then enter your server password when prompted. The three files will be copied
to your `Downloads` folder. Open `plot_qc_summary.R` in RStudio and run it top
to bottom (source the whole file, or step through it line by line — either
works). It reads
`qc_summary.tsv` — and, if `metadata.tsv` is present in the same folder,
joins it in by `sample_id` — then, produces three plots (shown in RStudio's
Plots pane, and also saved as PNGs):

| Plot | What it shows |
|---|---|
| `qc_reads_per_stage.png` | reads remaining at each stage (input → preprocessed → uniquely mapped), one grouped bar per sample |
| `qc_mapping_rate.png` | uniquely mapped reads as a % of preprocessed reads, per sample, with the batch average as a reference line |
| `qc_multimapping_ratio.png` | total alignments per uniquely mapped read — how ambiguous the mapping was, per sample |


### Exercise 

1. Build the `qc_summary.tsv` row above for all other samples.
2. Explore the results and QC in RStudio.



Continue to [Day 2](day_2.md).
