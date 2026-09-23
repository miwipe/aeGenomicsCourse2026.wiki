---

# Taxonomic classification of mtDNA with quicksand and kallisto

As has been discussed throughout this course, DNA from a given species will often also map to the genomes of other closely related species. There are many tools that have been designed to taxonomically assign this sequenced DNA. For capture of ancient mitochondrial DNA, we often use two tools:

1. *quicksand* takes sequencing data and compares it to the refseq collection of mitochondrial genomes. It uses kraken (kmer-based analysis) to classify reads to the *Family* level, and then maps the reads to all references within that family using bwa. From the set of mapped reads we can select the single reference with the most reads (which is not necessarily the correct reference!), and compute damage statistics, as well as other QC statistics.

2. *kallisto* : For many families, there is only one plausible species (i.e. in Holocene samples, Hominidae is always Homo sapiens). For other families, like Bovidae, there are many plausible species (goat, sheep, cow, etc). We use kallisto to estimate the relative abundance of different species. We find that this works well for Bovidae and some other families, but that there is always some amount of noise - that is, an incorrect taxa may have 3% or so of the DNA assigned to it. Therefore, these estimates should be carefully examined.

Unfortunately we couldn't get quicksand to run on the virtual machines, so I ran quicksand on the test samples and then copied the output to `/projects/course_3/data/day3/results/quicksand/`.

## activate environments, etc

```
module load kallisto/0.51.1
kallisto version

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
mkdir -p /projects/course_3/scratch/$USER/day3/kal
cd /projects/course_3/scratch/$USER/day3/kal
```
You can also replace $USER with your group folder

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

Nuclear and mito genomes can be downloaded from any source here we use [NCBI](https://www.ncbi.nlm.nih.gov/nuccore/MF770243.1?report=fasta). You can use curl for that:
```
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MF770243.1&rettype=fasta&retmode=text" > MF770243.1.fa
```

Now lets check the accession number/ID in the header of the fasta
```
head -1 MF770243.1.fa
```

And then check that the accession to taxid matches in the ncbi taxonomy 
```
zgrep MF770243 /projects/course_3/data/day1/taxonomy/acc2taxid.map2.gz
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
