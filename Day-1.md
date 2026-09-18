# Day 1 — Preprocessing & Competitive Mapping

Today you will work with a real sample from the cluster: **`PRI-TJPGK-CATN-26-28.fq.gz`**.
Every command below is written to match the actual flags and file-naming
convention used in the metagenomic pipeline, `holi.sh`. Today, you will learn step-by-step how the pipeline processes ancient environmental sequence data, and why each step is needed.

## Setup

All server-side commands in this exercise must be run through a worker node in the HPC rather than directly on the login node. After logging in to the server, connect to a worker node through an interactive session. Please only start one interactive session per group.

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
ln -s /projects/course_3/data/course_raw_data/PRI-TJPGK-CATN-26-28.fastq.gz .
```

Load the tools we need:

```bash
module load fastp vsearch sga bowtie2 samtools
```

**Look at the raw data before doing anything to it:**

```bash
zcat PRI-TJPGK-CATN-26-28.fastq.gz | head -40
```

If every read is the same length, that's a strong sign it has **not** been
adapter-trimmed yet — ancient DNA fragments have a range of lengths typically lower than the sequencing read length. 

Why is this the case? 

---

## Part A — Preprocessing

We will run preprocessing in **three** steps. We will keep track of what we have done by appending a suffix to the file name. This is a good practice to follow. 

We will add the following suffixes:\
`ppm` = Adapter trimmed using `fastp`\
`vs` = Deduplicated using `vsearch`\
`d4` = low-complexity reads removed using `sga`.

Our FASTQ name changes as follows:
```
sample.fq.gz  →  sample.ppm.fq  →  sample.ppm.vs.fq  →  sample.ppm.vs.d4.fq.gz
```

### Step 1 — Adapter Trimming using `fastp`

```bash
sample=PRI-TJPGK-CATN-26-28

fastp \
  -i ${sample}.fastq.gz \
  -o ${sample}.ppm.fq \
  -V \
  -D --dup_calc_accuracy 5 \
  -g -x -q 30 -e 25 -l 30 -y -c -p \
  -h ${sample}.fastp.report.html \
  -w 2
```

#### What do the flags mean?
You can print the `fastp` options using the following command.
```bash
fastp --help
```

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

Download the `PRI-TJPGK-CATN-26-28.fastp.report.html` report to see what `fastp` does.

To download the report onto your local computer, open a new terminal.\
Here we show you how to download the files to your Desktop into a folder called `aeGenomics2026` on a Mac. If you are using Windows, depending on how you connect to the server your method might vary. Let one of us know if this is the case.   
```bash
user=<KU ID>

mkdir -p ~/Desktop/aeGenomics2026/results/fastp

scp -r $user@mjolnirgate.unicph.domain:/projects/course_3/scratch/$user/day1/PRI-TJPGK-CATN-26-28.fastp.report.html ~/Desktop/aeGenomics2026/results/fastp/
```

You can navigate to the html on the File Browser to open it. Or you can run the following command from your local terminal.

```bash
open ~/Desktop/aeGenomics2026/results/fastp/PRI-TJPGK-CATN-26-28.fastp.report.html
```

#### Questions.
1. How many reads were filtered?
2. Were adapters detected in the data?
3. What is the duplication percentage? 
4. What is the mean length before and after filtering?
5. What are the min and max lengths after filtering? 

### Step 2 — `vsearch` removal of PCR duplicates

```bash
vsearch \
  --fastx_uniques ${sample}.ppm.fq \
  --fastqout ${sample}.ppm.vs.fq \
  --minseqlength 30 \
  --strand both
```

#### What do the flags mean?

| Flag | Meaning |
|---|---|
| `--fastx_uniques` | find duplicate sequences in the FASTQ/FASTA input |
| `--fastqout` | write the deduplicated reads here |
| `--minseqlength` | minimum read length to keep |
| `--strand both` | check for duplicates on either strand — a molecule sequenced from the opposite strand is still the same duplicate |

#### Questions.
1. How many reads were filtered?
2. Why were these reads filtered?

### Step 3 — `sga preprocess` (low-complexity filter)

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

#### Questions.
1. How many bases were filtered?

### Exercise

Let us try and summarise how many reads were filtered at each stage.\
To count reads at every stage, we can count the number of lines in the file and then divide it by 4.\
Why do we divide by 4?

   ```bash
   for f in ${sample}.fastq.gz ${sample}.ppm.fq ${sample}.ppm.vs.fq ${sample}.ppm.vs.d4.fq.gz; do
     echo "$f: $(zcat -f "$f" | wc -l | awk '{print $1/4}') reads"
   done
   ```

**We can get the full picture with `seqkit stats`**. Here we will generate a TSV with one row per step. We will use these for plotting later:

   ```bash
   module load seqkit

   echo -e "stage\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tQ1\tQ2\tQ3\tsum_gap\tN50\tN50_num\tQ20(%)\tQ30(%)\tAvgQual\tGC(%)\tsum_n" \
     > ${sample}.seqkit_stats.tsv

   for pair in "${sample}.fastq.gz:raw" "${sample}.ppm.fq:trimmed" \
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

**Clean up intermediates.** Once `${sample}.ppm.vs.d4.fq.gz` exists and
   looks right:

   ```bash
   rm ${sample}.ppm.fq ${sample}.ppm.vs.fq
   ```
Generate and eyeball the read-length distribution of the final file:

   ```bash
   zcat ${sample}.ppm.vs.d4.fq.gz | awk 'NR%4==2{print length($0)}' \
     | sort -n | uniq -c > ${sample}.readlen.txt

   awk '
   { c[$2]=$1; if ($1>max) max=$1 }
   END {
     for (l=30; l<=151; l++) if (l in c) {
       n = int((c[l]/max)*60)
       printf "%4d | ", l
       for (i=0;i<n;i++) printf "#"
       printf " %d\n", c[l]
     }
   }' ${sample}.readlen.txt
   ```

#### Question.
Why is there a peak at 81 bases in the read length distribution?

### Bonus Exercise 

Try it yourself: adjust `-q`, `-e`, `-l` in the `fastp` command (or
`--dust-threshold`/`-m` in `sga preprocess`) and rerun the whole chain —
watch how the read counts, `seqkit_stats.tsv`, and the length histogram
shift with each change.


---

## Part B — Competitive mapping

We can now map the cleaned reads with Bowtie2, allowing each read to report up to
100 alignments (`-k 100`) instead of just the single best one. This is the reason Bowtie2 (not BWA) is used here.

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
> `aegenomics.db3`. The full `holi.sh` pipeline maps against a eukaryotic
> reference split into 129 separate chunks, and there `-k` goes up to
> `1000` — a larger, more genome-rich database means a read can plausibly
> have far more equally-good origins.

### Exercise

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

## Part C — Submitting parallel jobs in slurm
We have now completed preprocessing and mapping for one sample. Running these steps manually for every sample in a project would be time-consuming. Instead, we can use the HPC to process multiple samples in parallel by submitting a script to the Slurm scheduler. A script has already been prepared for you.

Run the following command to see the script:
```bash
cat /projects/course_3/data/day1/scripts/preprocessing_mapping.sh
```

Notice the following lines:
```bash
#SBATCH --reservation=3610-26-00-00
#SBATCH --account=teaching
#SBATCH --mem=32G
#SBATCH --cpus-per-task=5
#SBATCH --time=04:00:00
```

These lines request the resources that the script will need from the Slurm scheduler.

Also notice the line:
```bash
sample=$1
```

This lets us set the `sample` variable by passing a value as the first command-line argument when we run the script.

For example, to run exactly the same steps for the sample we just processed, we would run the command (YOU DO NOT NEED TO RUN THIS COMMAND):
```bash
bash /projects/course_3/data/day1/scripts/preprocessing_mapping.sh PRI-TJPGK-CATN-26-28
```

This will set the `sample` variable in the script to `PRI-TJPGK-CATN-26-28`. 

We also have 6 other samples. The sample IDs can be found in:
`/projects/course_3/data/day1/metadata.tsv` 

Try
```bash
column -t /projects/course_3/data/day1/metadata.tsv 
```

To run all the other samples, we need to write a `for` loop to submit 6 jobs to the slurm scheduler. 

```bash
for sample in $(tail -n+2 /projects/course_3/data/day1/metadata.tsv | awk '{print $1;}' | grep -v PRI-TJPGK-CATN-26-28); do
  sbatch -J process_${sample} -o process_${sample}.out -D /projects/course_3/scratch/$USER/day1 /projects/course_3/data/day1/scripts/preprocessing_mapping.sh $sample
done
```

Here:
- `sbatch` tells the server to submit the script to the scheduler.\
- `-J` names the job as `process_${sample}`
- `-o` tells the scheduler to store the standard output (text that would be printed to screen) into a file `process_${sample}.out`
- `-D` tells the scheduler to execute the script within this directory `/projects/course_3/scratch/$USER/day1`

You can run:
To see the status of the jobs you just submitted to the queue. 
```bash
squeue -u "$USER" -o "%.18i %.12P %.40j %.8u %.2t %.10M %.6D %R"
```

The `ST` column indicated the Status of the job.\
`R` = running,\
`PD` = pending.

## Part D — QC Statistics
Confirm all jobs have finished.
```bash
tail -n1 process_*.out
```

Should look something like this
```bash
==> process_PRI-TJPGK-CATN-112-114.out <==
Finished!

==> process_PRI-TJPGK-CATN-160-162.out <==
Finished!

==> process_PRI-TJPGK-CATN-224-226.out <==
Finished!

==> process_PRI-TJPGK-CATN-288-290.out <==
Finished!

==> process_PRI-TJPGK-CATN-96-98.out <==
Finished!

==> process_PRI-TJPGK-EC-1.out <==
Finished!

==> process_PRI-TJPGK-EC-3.out <==
Finished!
```

Once all samples have finished pre-processing and alignment. We can collect some QC statistics. 

```bash
echo -e "sample\tinput_reads\tpreprocessed_reads\ttotal_alignments\tunique_mapped_reads" > qc_summary.tsv

for sample in $(tail -n+2 /projects/course_3/data/day1/metadata.tsv | awk '{print $1;}'); do

  input=$(awk -F'\t' '$1=="raw"{print $2}' ${sample}.seqkit_stats.tsv)
  prepro=$(awk -F'\t' '$1=="final"{print $2}' ${sample}.seqkit_stats.tsv)
  total_aln=$(samtools view -c ${sample}_k100.bam)
  uniq_mapped=$(samtools view ${sample}_k100.bam | cut -f1 | sort -u | wc -l)

  echo -e "${sample}\t${input}\t${prepro}\t${total_aln}\t${uniq_mapped}" >> qc_summary.tsv

done
```

Lets take a look at the columns.

```bash
column -t qc_summary.tsv
```

### Bonus Exercise 
Download the `qc_summary.tsv` file. Can you generate some summary plots to visualise the numbers of reads in the raw FASTQ file, how many reads were filtered in each preprocessing step, and finally how many reads mapped to the reference database. 

