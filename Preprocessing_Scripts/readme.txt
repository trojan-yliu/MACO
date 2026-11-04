raw_data_preprocessing.sh
==========================

Build the two files that `maco.py norm` reads. `--output` is required.
Nothing is written next to `maco.py`. In the directory you pass:

    OUT/assembly/assembly.fasta
    OUT/hic/MAP_HIC_SORTED.bam

Long reads are assembled with metaFlye (`--meta --plasmids`). Hi-C is
adapter-trimmed, quality-trimmed, duplicate-removed, mapped with
`bwa mem -5SP`, filtered to primary alignments at MAPQ >= 30, and
name-sorted. Marker search and the 30 bp aligned-tip filter are done
later by `maco.py norm`, not here.

Run it with bash, or submit that same file with sbatch. The script
activates the conda environment `maco_prep` itself. A `conda activate` in
the shell that launches bash or sbatch is not used.


Requirements before you submit
------------------------------

Install Miniforge or Miniconda in your home directory so a batch job can
see it, then create `maco_prep` once:

    conda env create -f Preprocessing_Scripts/maco_prep.yaml

That environment is separate from `maco_env.yaml`. It contains every
program the script runs:

    python >=3.10     reads FASTQ inside this file
    flye >=2.9.1      metaFlye, including --nano-hq and --hifi-error
    bbmap >=39        bbduk.sh and clumpify.sh, and resources/adapters.fa
    openjdk >=11      Java for those two BBMap programs
    bwa >=0.7.17      bwa mem -5SP. This is BWA, not bwa-mem2
    samtools >=1.15   name sort, and the HiFi rq filter
    gzip
    gawk              provides awk
    coreutils         stat, df, nproc

`bbduk.sh` and `clumpify.sh` are taken from this environment. The script
refuses copies of those programs that sit outside `maco_prep`.
`ref=adapters` is resolved by the BBMap wrapper in the environment.

bash 4 or newer has to be the shell that starts the file. sh cannot run
it. If conda is installed somewhere other than your home directory,
`/opt`, or `/usr/local`, set `MACO_CONDA` to that prefix in the job
environment. `--threads` is optional: on a batch job the script uses
`SLURM_CPUS_PER_TASK`.

metaFlye and the Hi-C BAM need substantial disk. The script warns when
the output disk has less than about 50 GB free.


Examples
--------

PacBio HiFi, one Hi-C pair:

    bash raw_data_preprocessing.sh \
        --platform pacbio-hifi \
        --long-reads hifi.fastq.gz \
        --hic-r1 hic_R1.fastq.gz \
        --hic-r2 hic_R2.fastq.gz \
        --output results/prep

ONT reads and Hi-C as directories:

    bash raw_data_preprocessing.sh \
        --platform ont-raw \
        --long-reads ont_reads/ \
        --hic hic_lanes/ \
        --output results/prep

An assembly that already exists (no Flye, no `--platform`):

    bash raw_data_preprocessing.sh \
        --assembly contigs.fasta \
        --hic hic_lanes/ \
        --output results/prep

See the plan without writing anything:

    bash raw_data_preprocessing.sh --platform pacbio-hifi \
        --long-reads hifi.fastq.gz --hic hic_lanes/ \
        --output results/prep --dry-run

On a cluster, take the HiFi command above and start it in either of
these two ways. Replace YOUR_PARTITION and YOUR_ACCOUNT. In both,
`--cpus-per-task=32` is the thread count, because `--threads` is not set.
The script activates `maco_prep` itself.

One command:

    sbatch --partition=YOUR_PARTITION --account=YOUR_ACCOUNT \
        --cpus-per-task=32 --mem=128G --time=48:00:00 \
        raw_data_preprocessing.sh \
        --platform pacbio-hifi \
        --long-reads hifi.fastq.gz \
        --hic-r1 hic_R1.fastq.gz \
        --hic-r2 hic_R2.fastq.gz \
        --output results/prep

Or save this as submit.sh and run `sbatch submit.sh`. The `#SBATCH` lines
stay in submit.sh.

    #!/bin/bash
    #SBATCH --job-name=maco_prep
    #SBATCH --partition=YOUR_PARTITION
    #SBATCH --account=YOUR_ACCOUNT
    #SBATCH --cpus-per-task=32
    #SBATCH --mem=128G
    #SBATCH --nodes=1
    #SBATCH --time=48:00:00
    bash raw_data_preprocessing.sh \
        --platform pacbio-hifi \
        --long-reads hifi.fastq.gz \
        --hic-r1 hic_R1.fastq.gz \
        --hic-r2 hic_R2.fastq.gz \
        --output results/prep

`--dry-run` does not create the output directory.
`bash raw_data_preprocessing.sh --help` lists every flag.


Platform
--------

    ont-raw       ONT R9, or raw/HAC/FAST. Also: ont, nano, nanopore.
                  Flye --nano-raw. Drop reads shorter than 500 nt.
                  `ont` warns: R10 / Q20 / SUP reads should be ont-hq.
    ont-hq        ONT R10, Q20, duplex, SUP. Also: ont-r10, ont-q20, dorado.
                  Flye --nano-hq (Flye >= 2.9).
                  >= 1000 nt, mean Phred >= 10, non-ACGT fraction <= 0.01.
    ont-corr      Corrected ONT. Flye --nano-corr. Drop reads under 500 nt.
    pacbio-hifi   HiFi or CCS. Also: hifi, ccs.
                  Flye --pacbio-hifi, error rate 0.003.
                  >= 1000 nt, mean Phred >= 20, non-ACGT fraction <= 0.01.
                  A BAM with rq tags keeps rq >= 0.99.
                  A file that is mostly Phred 0 is rejected.
    pacbio-raw    CLR or subreads. Also: clr, subreads.
                  Flye --pacbio-raw.
                  >= 1000 nt, error-probability mean Phred >= 7.
    pacbio-corr   Corrected PacBio. Flye --pacbio-corr. Drop reads under 1000 nt.

`pacbio` alone is rejected. `--min-overlap` defaults to 2000.
`--min-len` and `--min-q` override the cuts. `--min-q 0` turns the quality
cut off. `--no-filter` skips length and quality filtering.

The first read header is checked against `--platform`. A mismatch is a
warning. The platform you named is the one that is used.


Inputs
------

`--long-reads` (or `--reads`) takes files, directories, or both, and may be
repeated. Accepted names: fastq, fq, fasta, fa, fna, fas, bam, cram, with or
without .gz. A directory uses the reads in it, or one level of subdirectories
if the top level has none. FAST5, POD5, SRA, bz2, and unfinished `.part`
files are errors. A directory scan skips a FASTA whose name looks like
`assembly`, `contigs`, or `scaffolds`. Pass that file path itself if it
really is the read set.

Hi-C is `--hic PATH` (a directory, a pair of files, or a paired-end BAM;
repeat the flag to add another path) or explicit mates:

    --hic-r1 lane1_R1.fastq.gz --hic-r2 lane1_R2.fastq.gz

Mate names that are recognized: `_R1`/`_R2`, `.R1.`, `_1`/`_2`, and
Illumina `_R1_001`. Case can differ. An extra FASTQ that is not part of a
pair is an error. Lanes are merged, then cleaned once. R1 and R2 must
contain the same number of reads.

Do not put an input path inside `--output`.


What you get
------------

    OUT/assembly/assembly.fasta       contigs for MACO
    OUT/hic/MAP_HIC_SORTED.bam        name-sorted Hi-C
    OUT/DONE                           written only after success
    OUT/logs/raw_data_preprocessing.log
    OUT/long_reads/long_reads.fastq.gz reads actually given to Flye
    OUT/long_reads/filter_report.tsv
    OUT/hic/clean/                     Hi-C after BBDuk and after Clumpify
    OUT/hic/mapping_flagstat.txt

`OUT` is the directory passed to `--output`.

Hi-C cleaning, in order:

    bbduk.sh   ref=adapters ktrim=r k=23 mink=11 hdist=1 minlen=50 tpe tbo
    bbduk.sh   trimq=10 qtrim=r ftm=5 minlen=50
    bbduk.sh   ftl=10
    clumpify.sh dedupe
    bwa mem -5SP
    samtools view -F 0x904
    samtools view -q 30
    samtools sort -n

`bwa-mem2` cannot do `bwa mem -5SP`. Java heap is left to BBTools unless
you pass `--java-mem 32g`.

Run the same command again to skip steps whose inputs have not changed.
An interrupted Flye run resumes when its `params.json` matches these reads.
`--force` deletes the products under `--output` and starts over. The log is kept.


Next
----

    python maco.py norm \
        --bam OUT/hic/MAP_HIC_SORTED.bam \
        --fasta OUT/assembly/assembly.fasta \
        --output OUT/maco
