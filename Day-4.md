## Ancient Environmental Prokaryotic Genomics: Hands-on Session

In this tutorial, we will replicate some of the current analytical workflows for ancient prokaryotic metagenomes. By the end of this tutorial, you should be able to:
- Pre-process sequencing reads.
- Map reads to a reference database.
- Perform quality filtering on alignments.
- Assess post-mortem DNA damage patterns.
- Carry out taxonomic and functional profiling of ancient metagenomic samples.


The main data processing is organized into five Slurm jobs:

```text
01_dereplication.sh     quality control, extension, sequence dereplication, representative reads
02_mapping.sh           Bowtie2 mapping, coordinate sorting, duplicate removal
03_filterbam.sh         multimapping reassignment, filtering, taxonomic LCA
04_damage.sh            damage estimation and aggregation
05_combine_outputs.sh   combine sample-specific results into combined files
```

The scripts are written to make each processing decision visible. Mapping many
alternative alignments per read is computationally demanding, so the guided
part of the class uses one sample. The same scripts can then be applied to all
six samples.

> **Important:** commands beginning with `sbatch` submit work to Slurm. Do not
> run the four processing scripts directly on a login node.

## Step 0: Setting the stage

Navigate to your personal or group scratch directory. Replace `[group/kuid]`
with your assigned directory name:

```bash
cd /projects/course_3/scratch/[group/kuid]
mkdir -p day4
cd day4
```

Copy the editable student material, then link the shared original FASTQ files
and KEGG table. The links avoid making extra copies of shared data:

```bash
cp -r /projects/course_3/data/day4/materials/. .
ln -s /projects/course_3/data/course_raw_data fastq
ln -s /projects/course_3/data/day4/functional/kegg_modules.tsv.gz .
mkdir -p logs results
```

Make sure that all bash scrips are ready to be executed:

```bash
chmod +x scripts/*
```


`sample.list` is copied with the materials. Confirm that it contains the six
input samples:

```bash
cat sample.list
```

The six expected samples are:

```text
PRI-TJPGK-CATN-112-114
PRI-TJPGK-CATN-160-162
PRI-TJPGK-CATN-224-226
PRI-TJPGK-CATN-26-28
PRI-TJPGK-CATN-288-290
PRI-TJPGK-CATN-96-98
```

Each Slurm script declares the shared data paths it needs near its beginning.
At the end of this step, your directory should contain:

```text
day4/
├── fastq -> /projects/course_3/data/course_raw_data
├── logs/
├── metadata.tsv
├── kegg_modules.tsv.gz -> /projects/course_3/data/day4/functional/kegg_modules.tsv.gz
├── Rscripts/
├── results/
├── sample.list
└── scripts/
```



## Step 1 | Extension and de-replication

## Step 1 | Quality control, extension, and de-replication

To preserve the class timing, first keep only the guided sample active in
`sample.list`. Add `#` before the other sample names; the scripts ignore blank
lines and lines beginning with `#`.

```text
PRI-TJPGK-CATN-112-114
# PRI-TJPGK-CATN-160-162
# PRI-TJPGK-CATN-224-226
# PRI-TJPGK-CATN-26-28
# PRI-TJPGK-CATN-288-290
# PRI-TJPGK-CATN-96-98
```

Before submitting, open `scripts/01_dereplication.sh` and find:

- the input FASTQ path;
- the loop that reads `sample.list`;
- the output directories; and
- the CPU and memory requests in the `#SBATCH` header.

Submit the job and then continue reading while it runs:

```bash
sbatch scripts/01_dereplication.sh
```

Ok, while it runs let's check what is going on.


Our approach for analysing ancient microbial data is a bit different from what is the norm in the field. Read preparation follows this sequence:


```text
Raw reads
  → fastp quality, length, and low-complexity filtering
  → conservative k-mer extension
  → sequence dereplication of extended reads
  → recovery of the corresponding trimmed reads
  → mapping-ready representative reads
```


### 1.1 Inspect the input

We can check the initial number of reads and size distribution of the starting fastq files:


```bash
srun -A teaching --reservation=3610-26-00-00 \
  --cpus-per-task=1 --mem=10G --time=01:00:00 --pty bash

module load seqkit
seqkit stats -T -a fastq/PRI-TJPGK-CATN-112-114.fastq.gz

# file    format  type    num_seqs        sum_len min_len avg_len max_len Q1      Q2      Q3      sum_gap N50     N50_num Q20(%)  Q30(%)  AvgQual GC(%)   sum_n
# fastq/PRI-TJPGK-CATN-112-114.fastq.gz   FASTQ   DNA     5000000 405000000       81      81.0    81      81.0    81.0    81.0    0       81      1       99.41   98.05   32.71  52.19    4469
```


### 1.2 Quality-control raw reads

fastp filters low-quality, low-complexity, and short reads before extension.
It writes the filtered FASTQ file and an HTML/JSON report to `results/trim/`:

```bash
fastp \
  --in1 "$input" --out1 "$trimmed" \
  --trim_poly_g --trim_poly_x \
  --qualified_quality_phred 30 --average_qual 25 --length_required 30 \
  --low_complexity_filter --complexity_threshold 30
```


### 1.3 Extend short ancient reads

The next we do is to extend the reads by doing very gentle assemblies using a k-mer approach with [Tadpole](https://archive.jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/tadpole-guide/).

```bash

tadpole.sh -Xmx10G \
        k=17 \
        qin=33 \
        in="${TRIM}" \
        out="${EXTENDED}" \
        mode=extend \
        ibb=f \
        prefilter=0 \
        el=100 er=100 \
        threads=5 \
        overwrite=true \
        trimends=9 \
        ecc=f ecco=f \
        conservative=t \ 
        ignorebadquality

```

Key settings are:

- `k=17`: length of the k-mers used as extension evidence;
- `el=100 er=100`: maximum extension at the left and right ends;
- `trimends=9`: remove unreliable terminal positions before extension;
- `conservative=t`: require stronger evidence before extending; and
- `ecc=f`: keep the quality-control and extension stages separate.

The extended sequence is useful for identifying duplicates, but it is not
directly observed ancient DNA. We therefore do not map the extensions.

### 1.4 Dereplicate and recover observed reads

Extended sequences are dereplicated with seqkit:

```bash
seqkit rmdup -j 5 -s -o "${EXTENDED_DEREP}" "${EXTENDED}"
```

This step retains one extended read for each unique sequence. The retained
names are then used with `filterbyname.sh` to recover the corresponding trimmed
reads. This gives one mapping-ready observed read for each unique extended
sequence.


```bash
filterbyname.sh \
        in=results/trim/PRI-TJPGK-CATN-112-114.trim.fq.gz \
        out=resulst/dereplicated/PRI-TJPGK-CATN-112-114.derep.fastq.gz \
        names=${OUT_DIR}/extended/PRI-TJPGK-CATN-112-114.extended.derep.fq.gz \
        qin=33 \
        threads=5 \
        overwrite=t \
        include=t
```


Once finished we can have a look at all the generated files:

```bash
tree results/
```

And we can discuss the number and length distribution of the extended super-reads, dereplicated super-reads, and qc'd + de-replicated

```bash
seqkit stats -j 5 -T results/trim/PRI-TJPGK-CATN-112-114.trim.fq.gz

seqkit stats -j 5 -T results/extended/PRI-TJPGK-CATN-112-114.extended.derep.fq.gz 

seqkit stats -j 5 -T results/dereplicated/PRI-TJPGK-CATN-112-114.derep.fastq.gz 
```


Questions to discuss:

1. Why does extension alter sequence length but not necessarily sequence count?
2. Why does dereplication reduce the number of sequences?
3. Why do we map the original representative reads instead of the extensions?



This is a relativelly light processing, and the overall processing time should have taken something around to 7 min. Check the job state and elapsed time:

```bash
sacct -j [job-id] --format=JobID,JobName,Elapsed,TotalCPU,UserCPU,SystemCPU,State
#        JobID    JobName    Elapsed   TotalCPU    UserCPU  SystemCPU      State 
# ------------ ---------- ---------- ---------- ---------- ---------- ---------- 
# 40205703     read_exte+   00:07:03  31:51.904  30:55.028  00:56.875  COMPLETED 
# 40205703.ba+      batch   00:07:03  31:51.904  30:55.028  00:56.875  COMPLETED

```


## Step 2: Reads mapping

The next step is the mapping. We'll again submit the job and then check what's going on while it runs, but we need some additional considerations.

(1) Do we need to adjust any of the user-defined variable within the script?

(2) This is a significanly more computationally intense step. The processing of all samples would take some time so we will continue analyzing a single sample.


Once ready, we can submit it:


```bash
sbatch scripts/02_mapping.sh
```


We'll map our de-replicated reads against a curated DB using Bowtie2 with special parameters. The desired ones for ancient data are `-k 1000 -D 15 -R 2 -N 1 -L 22 -i S,1,1.5 --np 1 --mp 1,1 --rdg 0,1 --rfg 0,1 --score-min L,0,-0.1`, but in this exercise we'll use a modified version to speed it up. 

```bash
# Mapping with Bowtie2
bowtie2 -p 8 -k 100 \
    -N 1 -D 5 -R 1 -L 22 -i S,0,2.50 \
    --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1" \
    -x /projects/course_3/data/day4/db/aegenomics.db \
    -q results/dereplicated/PRI-TJPGK-CATN-112-114.derep.fastq.gz --no-unal \
    | samtools view -F 4 -b -o results/mapping/PRI-TJPGK-CATN-112-114.unsorted.bam
```

There's a lot going on in this last command. First, with <b>-k</b> we ask for 100 alignments per read. This is because many of those reads are going to be mapping equally well to multiple references. We can adjust the % identity in <b>--score-min "L,0,-0.1"</b>, where the -0.1 == 90, 0.05 == 95%
We will do a fast search by using <b>-N 1 -D 5 -R 1 -L 22 -i S,0,2.50</b>. Those are the preset parameters for a fast search in Bowtie2, but with the difference that we are using <b>-N 1</b> to allow a mismatch in the seed to increase sensitivity.

The part <b>-i S,0,2.5</b> sets the interval function f to f(x) = 1 + 2.5 * sqrt(x), where x is the read length. It means how many seed substrings will generate.

This is just an example for the tutorial, in real life you might want to use:

+ recommended, good compromise between sensitivity, specificity and speed: <b>-D 15 -R 2 -N 1 -L 22 -i S,1,1.15 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

+ faster: <b>-D 10 -R 2 -N 1 -L 22 -i S,0,2.50 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

+ more sensitive, but ~10X slower: <b>-D 15 -R 2 -N 1 -L 20 -i S,1,1.15  --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

+ super sensitive, but ~20X slower (Reduce -L if you want to be more sensitive): <b>-D 15 -R 3 -N 1 -L 20 -i S,1,0.5  --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>



Once the mapping is finished, the alignments are converted to BAM and sorted by reference coordinate. We can evaluate the Botiew2 log:


```bash
cat results/mapping/PRI-TJPGK-CATN-112-114.bowtie2.log
````

```text
2817811 reads; of these:
  2817811 (100.00%) were unpaired; of these:
    2634731 (93.50%) aligned 0 times
    96010 (3.41%) aligned exactly 1 time
    87070 (3.09%) aligned >1 times
6.50% overall alignment rate
```


Then Picard then removes reads with duplicate mapping coordinates:

```bash
# Soort by coordinates
samtools sort -@ 5 -m 5G \
    -o results/mapping/PRI-TJPGK-CATN-112-114.sorted.bam \
    results/mapping/PRI-TJPGK-CATN-112-114.unsorted.bam

# Remove duplicates
picard MarkDuplicates \
        -INPUT results/mapping/PRI-TJPGK-CATN-112-114.sorted.bam \
        -OUTPUT results/mapping/PRI-TJPGK-CATN-112-114.sorted.rmdup.bam \
        -METRICS_FILE results/mapping/PRI-TJPGK-CATN-112-114.rmdup.metrics \
        -ASO coordinate \
        -VALIDATION_STRINGENCY LENIENT \
        -MAX_FILE_HANDLES_FOR_READ_ENDS_MAP 1000 \
        -MAX_RECORDS_IN_RAM 25000000 \
        -REMOVE_DUPLICATES TRUE

```

Coordinate sorting is required by duplicate detection. Sequence dereplication
in Step 1 and mapping-coordinate duplicate removal answer different questions,
so both are retained.

After completion, inspect the duplicate metrics:

```bash
sed -n '1,12p' results/mapping/PRI-TJPGK-CATN-112-114.rmdup.metrics
```




## Step 3: alignments and references filtering.


Now is time to remove some noise. As we set `-k 100` for the mapping step, we will have lots of unspecific mappings. Also we will have references with uneven coverage or where the reads are clumped in a few regions. 



Reassignment resolves candidates using the complete mapping evidence; it does
not simply select the first Bowtie2 hit.


- `-A 92`: minimum read-level average nucleotide identity (ANI), in percent;
- `-n 3`: discard references initially supported by fewer than three reads;
- `-l 30`: minimum read length;
- `-i 0`: continue iterative reassignment until convergence


```bash
# Reassign
filterBAM reassign \
    -r /projects/course_3/data/day4/misc/aegenomics.db.len.map \
    --bam results/mapping/PRI-TJPGK-CATN-112-114.sorted.rmdup.bam \
    -o results/filterbam/PRI-TJPGK-CATN-112-114.reassigned.bam \
    -t 8 -m 5G \
    -i 0 -A 92 -n 3 -l 30

# INFO ::: 2025-09-21 15:29:05 ::: Using filterBAM version: 2.0.0
# INFO ::: 2025-09-21 15:29:05 ::: Temporary directory: /maps/projects/course_3/scratch/ngm902/tmps5kaq8oe
# INFO ::: 2025-09-21 15:29:05 ::: Checking BAM file status
# INFO ::: 2025-09-21 15:29:05 ::: ::: Found 2,689 reference sequences
# INFO ::: 2025-09-21 15:29:05 ::: ::: BAM index not found. Indexing...
# INFO ::: 2025-09-21 15:29:14 ::: ::: BAM file looks good.
# INFO ::: 2025-09-21 15:29:14 ::: Resolving multi-mapping reads...
# INFO ::: 2025-09-21 15:29:14 ::: ::: Loading BAM file
# INFO ::: 2025-09-21 15:29:14 ::: ::: IO Threads: 1 | Processing Threads: 8
# INFO ::: 2025-09-21 15:29:14 ::: ::: Found 2,689 reference sequences
# INFO ::: 2025-09-21 15:29:14 ::: ::: Removing references with less than 3 reads...
# INFO ::: 2025-09-21 15:29:14 ::: ::: Kept 61,158,546 alignments                 
# INFO ::: 2025-09-21 15:29:14 ::: ::: Keeping 2,496 references
# INFO ::: 2025-09-21 15:29:14 ::: ::: Creating reference chunks with uniform read amounts...
# INFO ::: 2025-09-21 15:29:14 ::: ::: ::: Created 8 chunks                       
# INFO ::: 2025-09-21 15:29:14 ::: ::: Extracting reads from BAM file...
# INFO ::: 2025-09-21 15:30:31 ::: ::: Collecting results...                      
# INFO ::: 2025-09-21 15:30:55 ::: ::: ::: Removed 0 references without alignments
# INFO ::: 2025-09-21 15:30:55 ::: ::: Indexing references...
# INFO ::: 2025-09-21 15:30:55 ::: ::: Indexing reads...
# INFO ::: 2025-09-21 15:31:01 ::: ::: Allocating data...
# INFO ::: 2025-09-21 15:31:01 ::: ::: Allocating data...
# INFO ::: 2025-09-21 15:31:25 ::: ::: References: 2,496 | Reads: 2,945,835 | Alignments: 54,994,583
# INFO ::: 2025-09-21 15:31:25 ::: ::: Initializing data structures...
# INFO ::: 2025-09-21 15:31:30 ::: ::: Reassigning reads until convergence
# INFO ::: 2025-09-21 15:31:47 ::: ::: Iter: 1 - R: 49,859,469 | U: 1,054,519 | NU: 1,968,695 | L: 5,135,114
# INFO ::: 2025-09-21 15:31:49 ::: ::: Iter: 2 - R: 1,618,363 | U: 1,966,199 | NU: 2,496,135 | L: 3,516,751
# INFO ::: 2025-09-21 15:31:50 ::: ::: Iter: 3 - R: 300,851 | U: 2,493,639 | NU: 2,700,961 | L: 3,215,900
# INFO ::: 2025-09-21 15:31:52 ::: ::: Iter: 4 - R: 160,397 | U: 2,698,465 | NU: 2,847,731 | L: 3,055,503
# INFO ::: 2025-09-21 15:31:53 ::: ::: Iter: 5 - R: 17,705 | U: 2,845,235 | NU: 2,865,215 | L: 3,037,798
# INFO ::: 2025-09-21 15:31:54 ::: ::: Iter: 6 - R: 40,636 | U: 2,862,719 | NU: 2,897,072 | L: 2,997,162
# INFO ::: 2025-09-21 15:31:55 ::: ::: Iter: 7 - R: 1,258 | U: 2,894,576 | NU: 2,898,317 | L: 2,995,904
# INFO ::: 2025-09-21 15:31:56 ::: ::: Iter: 8 - R: 8,387 | U: 2,895,821 | NU: 2,906,649 | L: 2,987,517
# INFO ::: 2025-09-21 15:31:57 ::: ::: Iter: 9 - R: 10,316 | U: 2,904,153 | NU: 2,916,965 | L: 2,977,201
# INFO ::: 2025-09-21 15:31:58 ::: ::: Iter: 10 - R: 25,203 | U: 2,914,469 | NU: 2,942,168 | L: 2,951,998
# INFO ::: 2025-09-21 15:31:59 ::: ::: Iter: 11 - R: 454 | U: 2,939,672 | NU: 2,942,622 | L: 2,951,544
# INFO ::: 2025-09-21 15:32:00 ::: ::: Iter: 12 - R: 8 | U: 2,940,126 | NU: 2,942,630 | L: 2,951,536
# INFO ::: 2025-09-21 15:32:01 ::: ::: Iter: 13 - R: 5 | U: 2,940,134 | NU: 2,942,635 | L: 2,951,531
# INFO ::: 2025-09-21 15:32:03 ::: ::: Iter: 14 - R: 5,431 | U: 2,940,139 | NU: 2,948,066 | L: 2,946,100
# INFO ::: 2025-09-21 15:32:04 ::: ::: Iter: 15 - R: 0 | U: 2,945,570 | NU: 2,948,066 | L: 2,946,100
# INFO ::: 2025-09-21 15:32:04 ::: ::: ::: No more alignments to remove. Stopping.
# INFO ::: 2025-09-21 15:32:04 ::: ::: References: 1,600 | Reads: 2,945,835 | Alignments: 2,946,100
# INFO ::: 2025-09-21 15:32:04 ::: ::: Unique mapping reads: 2,945,570 | Multimapping reads: 265
# INFO ::: 2025-09-21 15:32:04 ::: ::: Mapping back indices...
# INFO ::: 2025-09-21 15:32:05 ::: ::: Calculating reads per subject...
# INFO ::: 2025-09-21 15:32:05 ::: ::: Removing references with less than 3...
# INFO ::: 2025-09-21 15:32:05 ::: ::: Total refs/reads combination: 2,945,665
# INFO ::: 2025-09-21 15:32:05 ::: ::: Total references: 1,269
# INFO ::: 2025-09-21 15:32:05 ::: ::: Creating filtered set...
# INFO ::: 2025-09-21 15:32:07 ::: ::: ::: Keeping 1,269 references
# INFO ::: 2025-09-21 15:32:08 ::: ::: Writing to BAM file...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Getting reference names and lengths...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Creating new header...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Creating reference chunks with uniform read amounts...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Using 8 processes to write 8 chunk(s)      
# INFO ::: 2025-09-21 15:32:08 ::: ::: Total entries in all chunks: 1,269
# INFO ::: 2025-09-21 15:32:12 ::: ::: Collecting batches...                 

```

We can now run the `filter` function over the reassigned bam file. What parameters are we using for filteing references? You can find additional information about it in the [filterBAM github repo](https://github.com/genomewalker/bam-filter). 

```bash
# Filtering
filterBAM filter \
    -r /projects/course_3/data/day4/misc/aegenomics.db.len.map \
    -m 5G -t 8 \
    -n 3 -A 92 -a 94 -l 30 --min-normalized-gini 0.4 -e 0.6 \
    --bam results/filterbam/PRI-TJPGK-CATN-112-114.reassigned.bam \
    --stats results/filterbam/PRI-TJPGK-CATN-112-114.stats-all.tsv.gz \
    --stats-filtered results/filterbam/PRI-TJPGK-CATN-112-114.stats-filtered.tsv.gz \
    --bam-filtered results/filterbam/PRI-TJPGK-CATN-112-114.filtered.bam

samtools sort -n -@ 5 -m 8G -o "results/filterbam/PRI-TJPGK-CATN-112-114.filtered.n.bam" "results/filterbam/PRI-TJPGK-CATN-112-114.filtered.bam"
```

The `-r` specifies where we can find the non-concatenated length of the references for the abundance estimation. With `-A` we will only keep those reads with at least 92% ANI and `-a`  will keep those references with at least 94% of average ANI. The `-n` will keep only those references with at least 3 reads mapping. Additionally, we will only keep references with normalized Gini < 0.4 and references with entropy > 0.6 and expected-to-observed breadth ratio > 0.5. 

Is there a quick way of checking how many references have we filtered out?

```bash
zless results/filterbam/PRI-TJPGK-CATN-112-114.stats-all.tsv.gz | wc -l
# 906
zless results/filterbam/PRI-TJPGK-CATN-112-114.stats-filtered.tsv.gz | wc -l
# 232
```
After filtering, we sort the filtered BAM file by name using `samtools` so it can be used by metaDMG.



Questions to discuss:

1. Which filters describe individual reads, and which describe a reference?
2. Why can a reference with many reads still be a false positive?




Finally, we can run the LCA function which will give us not only the number of read across the tree, but also the estimated TAD80 abundance.

```bash
# LCA
filterBAM lca \
    -r /projects/course_3/data/day4/misc/aegenomics.db.len.map \
    -m 5G -t 8 \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
    --acc2taxid /projects/course_3/data/day4/taxonomy/acc2taxid.map.gz \
    --bam results/filterbam/PRI-TJPGK-CATN-112-114.filtered.bam" \
    --lca-summary results/filterbam/PRI-TJPGK-CATN-112-114.lca-summary.tsv.gz \
    --lca-rank genus \
    --stats results/filterbam/PRI-TJPGK-CATN-112-114.stats-filtered.tsv.gz

```




## Step 4: Damage


No that we have our set of refined references, is time to authenticate them, this means to look for [damage](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3685887/) patterns. Ancient DNA commonly contains elevated terminal cytosine deamination, observed as C-to-T substitutions near 5′ ends and the complementary pattern near 3′ ends.


The metaDMG steps are run with similar parameters as for eukaryotes. 

```bash

# LCA
metaDMG-cpp lca \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
    --acc2tax /projects/course_3/data/day4/taxonomy/acc2taxid.map.gz \
    --sim_score_low 0.90 --sim_score_high 1.0 --how_many 30 --weight_type 1 --fix_ncbi 0 --threads 6 \
    --bam results/filterbam/PRI-TJPGK-CATN-112-114.filtered.n.bam --out_prefix results/metadmg/PRI-TJPGK-CATN-112-114

# Rename output to avoid overwrite files
mv results/metadmg/PRI-TJPGK-CATN-112-114.stat.gz results/metadmg/PRI-TJPGK-CATN-112-114.lca.stat.gz

# DFIT
metaDMG-cpp dfit results/metadmg/PRI-TJPGK-CATN-112-114.bdamage.gz \
    --threads 6 \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --showfits 2 --nopt 10 --nbootstrap 20 --doboot 1 --seed 1234 --lib ss \
    --out results/metadmg/PRI-TJPGK-CATN-112-114

# AGGREGATE
metaDMG-cpp aggregate \
    results/metadmg/PRI-TJPGK-CATN-112-114.bdamage.gz \
    --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --lcastat results/metadmg/PRI-TJPGK-CATN-112-114.lca.stat.gz \
    --out results/metadmg/PRI-TJPGK-CATN-112-114

```



## Step 5: Run all samples and combine outputs


So far, we have been working with a single sample due to time constraints. We can now run the same scripts to process all the remaining samples.
To do this, remove the `#` symbols in front of the other samples, and comment out the sample we have already processed so that it is not processed again.

```text
# PRI-TJPGK-CATN-112-114
PRI-TJPGK-CATN-160-162
PRI-TJPGK-CATN-224-226
PRI-TJPGK-CATN-26-28
PRI-TJPGK-CATN-288-290
PRI-TJPGK-CATN-96-98
```

Once this is done, we can run all the scripts sequentially. To make sure that each script only starts once the previous one has finished successfully, we can use the following command:

```bash

jid1=$(sbatch --parsable scripts/01_dereplication.sh)
echo "01_dereplication: $jid1"

jid2=$(sbatch --parsable --dependency=afterok:$jid1 scripts/02_mapping.sh)
echo "02_mapping: $jid2 depends on $jid1"

jid3=$(sbatch --parsable --dependency=afterok:$jid2 scripts/03_filterbam.sh)
echo "03_filterbam: $jid3 depends on $jid2"

jid4=$(sbatch --parsable --dependency=afterok:$jid3 scripts/04_damage.sh)
echo "04_damage: $jid4 depends on $jid3"

```
This way, we create a chain of dependencies so that job 2 does not start until job 1 has finished successfully, job 3 waits for job 2, and so on until all jobs have been completed.





Now that all the samples have been processed, we can merge the individual (per-sample) outputs into combined tables, which we will then load into R for further analysis.

```bash
sbatch scripts/05_combine_outputs.sh
```

The combined tables will look like this:
```bash
tree results/combined/
```

```text
results/combined/
├── bam-filter_lca.tsv
├── bam-filter_stats-all.tsv
├── bam-filter_stats-filtered.tsv
├── lca-metadmg.tsv
└── tp-metadmg.tsv
```

## Step 5: post-processing and data visualization 

Now we can download all the necessary files to continue the analysis locally in R, preferably using a visual interface such as RStudio or VS Code. This is what we'll need:

```bash
# 1) filterBAM and metaDMG results
scp -r [kuid]@mjolnirgate01fl.unicph.domain:/maps/projects/course_3/scratch/[kuid]/day4/results/combined .

# 2) metadata
scp -r [kuid]@mjolnirgate01fl.unicph.domain:/maps/projects/course_3/scratch/[kuid]/day4/metadata.tsv .

# 3) Rscripts
scp -r [kuid]@mjolnirgate01fl.unicph.domain:/maps/projects/course_3/scratch/[kuid]/day4/Rscripts .

# 3) Genomes functional annotation
scp -r [kuid]@mjolnirgate01fl.unicph.domain:/projects/course_3/data/day4/functional/kegg_modules.tsv.gz .

# 4) References taxonomic annotation
scp -r [kuid]@mjolnirgate01fl.unicph.domain:/projects/course_3/data/day4/misc/aegenomics.tax.tsv .

```

R scripts are organized as:

`01_post_processing`: Preliminary data exploration. Combine taxonomic profiling with damage estimates. Damage authentication. 

`02_alpha_and_betadiversity.R`: Data handling, normalizations, richness and diversity estimations, NMDS ordinations.

`03_functional.R`: Reference-based functional profiling.

More specifically:

- `01_post_processing.R` reads the combined filterBAM and metaDMG tables, adds the reference taxonomic annotation and sample metadata, and explores mapping and filtering statistics. It evaluates the fit and magnitude of damage, classifies taxon-sample observations as `Damaged` or `Non-damaged`, and exports the master table `tax_data_dmg.tsv` used by the following scripts.

- `02_alpha_and_betadiversity.R` reads `tax_data_dmg.tsv` to calculate richness, Shannon and Simpson alpha-diversity metrics and to visualise taxonomic composition by damage class. It then compares samples using Bray-Curtis NMDS and hierarchical clustering, and Aitchison/CLR PCoA and clustering. The latter also illustrates how phylum-level taxonomic loadings can be overlaid on an ordination.

- `03_functional.R` links damage-authenticated bacterial and archaeal reference genomes to their KEGG-module annotations. It applies module-specific completeness and diagnostic-enzyme criteria, calculates a relative functional potential for every sample and module, and saves both summary tables and a depth-resolved figure. The plotted values are log2 fold changes from each module's median potential across the core; they describe inferred genomic potential, not metabolic activity or gene expression.

- `lib_aegenomics2026.R` contains reusable helper functions for the damage-fit analyses, including concordance correlation and damage-decay plotting. It is loaded by the scripts that use those functions.
