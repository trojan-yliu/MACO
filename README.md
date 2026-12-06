<p align="center">
  <img src="logo.png" alt="MACO" width="960">
</p>

MACO is a pipeline for long-read metagenomic Hi-C normalization. It normalizes each contact with single-copy markers and tetranucleotide composition, as defined in the Methods of the MACO paper.

The degree of a contig is the number of Hi-C read pairs that link it to any other contig. The degree-normalized contact is Z = n / sqrt(k_i k_j). A marker found on at least two contigs assigns every other contig to the carrier that one step on Z is most likely to reach, and c is the expected number of conflicts. The marker-adjusted strength is M = Z exp(-c). Tetranucleotide agreement is u = max(s, 0)^3, and the composition term t places that agreement on the robust scale of ln M. The ligation support theta is the larger of the shared-partner support and the direct support 1 - exp(-Z). The weight written for binning is w = Z exp(theta*t - c) when Z > 0 and theta*t > c, and 0 otherwise. The degree-normalized contact Z is written as well and is the contact used to assign plasmid hosts.

Already have an assembly FASTA and a query-name-sorted Hi-C BAM? Continue at [Install MACO](#install-maco). If not, start from [Preprocess raw reads](#preprocess-raw-reads) and process the long reads and the Hi-C reads from the beginning.

## Contents

- [Clone the repository](#clone-the-repository)
- [Preprocess raw reads](#preprocess-raw-reads)
- [Install MACO](#install-maco)
- [Normalize contacts](#normalize-contacts)
- [Bin the contacts](#bin-the-contacts)
- [Output](#output)
- [References](#references)
- [Version](#version)
- [License](#license)
- [Contact](#contact)

## Clone the repository

Clone the repository with git

```bash
git clone https://github.com/trojan-yliu/MACO.git
```

Enter the MACO folder

```bash
cd MACO
```

## Preprocess raw reads

`Preprocessing_Scripts/raw_data_preprocessing.sh` assembles long reads with metaFlye (`--meta --plasmids`) and maps Hi-C to that assembly. `--output` is required. The two files MACO reads are written in that directory:

```text
OUT/assembly/assembly.fasta
OUT/hic/MAP_HIC_SORTED.bam
```

`OUT` is the directory passed to `--output`.

### Install

```bash
cd MACO
conda env create -f Preprocessing_Scripts/maco_prep.yaml
```

The environment name is `maco_prep`. It is separate from `maco_env`, and it supplies Flye, BBMap, BWA, and SAMtools. The script activates `maco_prep` on its own. Use BWA from this environment: bwa-mem2 cannot run `bwa mem -5SP`.

bash 4 or newer is required. If conda is installed somewhere other than your home directory, `/opt`, or `/usr/local`, set `MACO_CONDA` to that prefix. The script warns when the output disk has less than about 50 GB free.

### Run

PacBio HiFi and one Hi-C pair:

```bash
bash Preprocessing_Scripts/raw_data_preprocessing.sh \
  --platform pacbio-hifi \
  --long-reads hifi.fastq.gz \
  --hic-r1 hic_R1.fastq.gz \
  --hic-r2 hic_R2.fastq.gz \
  --output results/prep
```

An assembly you already have, with Hi-C still to map. `--platform` is not used:

```bash
bash Preprocessing_Scripts/raw_data_preprocessing.sh \
  --assembly contigs.fasta \
  --hic-r1 hic_R1.fastq.gz \
  --hic-r2 hic_R2.fastq.gz \
  --output results/prep
```

On Slurm, `--cpus-per-task` is the thread count unless you also pass `--threads`. Replace the partition and account:

```bash
sbatch --partition=YOUR_PARTITION --account=YOUR_ACCOUNT \
  --cpus-per-task=32 --mem=128G --time=48:00:00 \
  Preprocessing_Scripts/raw_data_preprocessing.sh \
  --platform pacbio-hifi \
  --long-reads hifi.fastq.gz \
  --hic-r1 hic_R1.fastq.gz \
  --hic-r2 hic_R2.fastq.gz \
  --output results/prep
```

The log ends with the runtime and the `python maco.py norm` command for this run. Run the same command again to skip steps whose inputs have not changed. `--force` rebuilds them. `--dry-run` prints the plan and writes nothing.

### Parameters

| Flag | Default | Meaning |
|------|---------|---------|
| `--platform` | required, unless `--assembly` | `ont-raw`, `ont-hq`, `ont-corr`, `pacbio-hifi`, `pacbio-raw`, `pacbio-corr`. |
| `--long-reads` | required, unless `--assembly` | FASTQ, FASTA, or BAM, gzip optional. A file, several files, or a directory. Repeat the flag to add more. |
| `--assembly` | — | Map Hi-C to this FASTA and skip Flye. |
| `--hic` | — | A directory of R1/R2 FASTQs, or one paired-end BAM. Repeat to add another. |
| `--hic-r1`, `--hic-r2` | — | Explicit mates. Repeat once per lane, in the same order. |
| `--output` | required | Directory for the assembly and the Hi-C BAM. |
| `--threads` | Slurm allocation, otherwise all cores | Thread count. |
| `--min-len` | platform cut | Override the read-length cutoff. |
| `--min-q` | platform cut | Override the mean Phred cutoff. `0` turns it off. |
| `--min-overlap` | 2000 | Flye overlap length. |
| `--java-mem` | BBTools decides | Heap for BBDuk and Clumpify, for example `32g`. |
| `--no-filter` | off | Skip length and quality filtering of the long reads. |
| `--force` | off | Rebuild finished steps. |
| `--dry-run` | off | Show the plan and exit. |

### Platforms

`--platform` names the long-read chemistry. It chooses the Flye preset and which reads are kept. `--min-len` and `--min-q` replace those cuts. `--min-q 0` turns the quality cut off.

| Platform | Reads | Assembly |
|----------|-------|----------|
| `ont-raw` | Oxford Nanopore R9, or raw, HAC, or FAST basecalls. `ont` selects this platform. | Flye `--nano-raw`. Keep reads of at least 500 nt. No quality cutoff. |
| `ont-hq` | Oxford Nanopore R10, Q20, duplex, or SUP basecalls. | Flye `--nano-hq`. Keep reads of at least 1,000 nt with mean Phred at least 10. |
| `ont-corr` | Oxford Nanopore reads that are already corrected. | Flye `--nano-corr`. Keep reads of at least 500 nt. |
| `pacbio-hifi` | PacBio HiFi or CCS. | Flye `--pacbio-hifi`, error rate 0.003. Keep reads of at least 1,000 nt with mean Phred at least 20. A BAM with `rq` tags keeps `rq` at least 0.99. |
| `pacbio-raw` | PacBio CLR or subreads. | Flye `--pacbio-raw`. Keep reads of at least 1,000 nt with mean Phred at least 7. |
| `pacbio-corr` | PacBio reads that are already corrected. | Flye `--pacbio-corr`. Keep reads of at least 1,000 nt. |

R10, Q20, duplex, and SUP reads use `ont-hq`. PacBio HiFi uses `pacbio-hifi`, and CLR uses `pacbio-raw`. Hi-C cleaning is the same for every platform: adapter trim, quality trim, a 10 bp 5' trim, duplicate removal, then `bwa mem -5SP`. Primary alignments with MAPQ at least 30 are name-sorted.

`bash Preprocessing_Scripts/raw_data_preprocessing.sh --help` lists every accepted filename.

## Install MACO

```bash
cd MACO
conda env create -f maco_env.yaml
conda activate maco_env
```

`maco_env` provides the Python packages, Infomap, FragGeneScan, and HMMER. Confirm the installation on the bundled example. It does not need a sample of your own:

```bash
python maco.py check
python maco.py demo
```

`check` runs the internal tests and writes nothing. `demo` reads `Demo/data` and writes `Demo/demo_output/` inside this repository. It is the only command that does so.

## Normalize contacts

`norm` writes the contact files and does not cluster. `--output` is required:

```bash
python maco.py norm \
  --bam MAP_HIC_SORTED.bam \
  --fasta assembly.fasta \
  --output results/maco
```

After preprocessing, point the same command at the files just written. The preprocessing log prints this command with `--output` set to `OUT/maco`:

```bash
python maco.py norm \
  --bam results/prep/hic/MAP_HIC_SORTED.bam \
  --fasta results/prep/assembly/assembly.fasta \
  --output results/prep/maco
```

A pair is kept when both mates are primary, MAPQ is at least 30, and the aligned 5' tip is a match of at least 30 bp. A contig enters the graph at 1000 bp or longer when it has a within-contig contact and at least 2 pairs to one other contig. The counted graph stays in memory.

On Slurm, MACO uses `SLURM_CPUS_PER_TASK`. Set `MACO_THREADS` to choose another count.

## Bin the contacts

To also bin the contigs, `bin` runs this normalization and then clusters the MACO weight. The clustering is Infomap.

```bash
python maco.py bin \
  --bam results/prep/hic/MAP_HIC_SORTED.bam \
  --fasta results/prep/assembly/assembly.fasta \
  --output results/prep/maco
```

Infomap is two-level and undirected, with one trial, seed 42, and Markov time 1. A bin is written when its contigs sum to at least 150 kb, as `OUT/binning_results_infomap/bin0000.fasta` and onward. `OUT` is `--output`.

### Parameters

| Flag | Default | Meaning |
|------|---------|---------|
| `--output` | required | Directory for markers, contacts, and bins. |
| `--bam` | — | Query-name-sorted Hi-C BAM. |
| `--fasta` | with `--bam` | Assembly FASTA. |
| `--min-mapq` | 30 | Mapping quality while counting the BAM. |
| `--min-len` | 1000 | Contig length cutoff while counting, in bp. If `--min-contig-len` is larger, that value is used. |
| `--min-match` | 30 | Aligned 5' tip, in bp. |
| `--min-signal` | 2 | Minimum pairs from a contig to one other contig. |
| `--min-contig-len` | 1000 | Drop shorter contigs before the fit, in bp. `0` keeps them. |
| `--markers` | search `Scripts/marker.hmm` | An existing table with columns `marker_id` and `contig`. |
| `--seed` | 42 | Infomap seed. Used by `bin` only. |

## Output

`norm` and `bin` write these files under the directory given by `--output`. `bin` adds the FASTA bins. `demo` writes the same layout under `Demo/demo_output/` and does not take `--output`.

| Path | Content |
|------|---------|
| `OUT/markers/markers.tsv` | Single-copy marker hits |
| `OUT/normed_contacts/degree_normalized_contacts.npz` | Degree-normalized contacts |
| `OUT/normed_contacts/final_contacts.npz` | MACO contact weight |
| `OUT/binning_results_infomap/bin0000.fasta` | One FASTA per Infomap bin, from `bin` |

Both contact files store contig names, lengths, and one undirected edge list. A value of zero is omitted.

## References

`norm` finds single-copy markers with [FragGeneScan](https://sourceforge.net/projects/fraggenescan/) and [HMMER](http://hmmer.org/). If you use that result, please cite:

Rho, M., Tang, H. & Ye, Y. FragGeneScan: predicting genes in short and error-prone reads. *Nucleic Acids Res.* **38**, e191 (2010).

Eddy, S. R. Accelerated profile HMM searches. *PLoS Comput. Biol.* **7**, e1002195 (2011).

`bin` clusters with [Infomap](https://www.mapequation.org/infomap/). If you use that result, please cite:

Rosvall, M. & Bergstrom, C. T. Maps of random walks on complex networks reveal community structure. *Proc. Natl Acad. Sci. USA* **105**, 1118–1123 (2008).

## Version

v1.0

## License

MACO is released under the [MIT License](LICENSE). Infomap, used by `bin`, keeps its own license.

## Contact

Yangyang Liu (yliu9184@usc.edu), Department of Quantitative and Computational Biology, University of Southern California.
