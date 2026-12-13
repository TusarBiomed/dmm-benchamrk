# Transcript quantification with Salmon and Nextflow

A small Nextflow (DSL2) pipeline that estimates transcript abundance from paired-end
RNA-seq reads with [Salmon](https://salmon.readthedocs.io). The workflow processes several samples in parallel.

## How Salmon quantifies transcripts

Salmon maps reads to the **transcriptome** rather than performing a full spliced alignment
to the genome.

1. **Indexing:** the reference transcriptome is indexed once (`salmon index`), ideally with
   the genome as a decoy to reduce spurious mappings.

2. **Selective alignment:** each read pair is mapped to compatible transcripts, and the
   candidate mappings are verified by alignment scoring.

3. **Equivalence classes:** fragments compatible with the same set of transcripts are
   grouped, which makes inference fast.

4. **Abundance estimation:** multi-mapping fragments are allocated among transcripts by an
   iterative algorithm (variational Bayes EM by default), accounting for effective
   transcript length and estimated biases.

5. **Uncertainty:** Gibbs sampling draws repeated abundance estimates, showing how reliably
   each transcript is quantified.

### Options used

| Option | Meaning |
|---|---|
| `-l A` | Detect the library type automatically |
| `--gcBias` | Correct for fragment GC content bias |
| `--validateMappings` | Use selective alignment (default in Salmon 1.x) |
| `--numGibbsSamples 20` | Draw 20 posterior samples |
| `--thinningFactor 100` | Keep every 100th Gibbs iteration to reduce autocorrelation |
| `-p` | Number of threads, set from `cpus` in `nextflow.config` |

## Requirements

- Java 17 or newer
- [Nextflow](https://www.nextflow.io)
- Salmon available on your `PATH`
- A prebuilt Salmon index

## Input

Paired-end FASTQ files named `<sample>.1.fastq.gz` and `<sample>.2.fastq.gz`:

```
.
├── main.nf
├── nextflow.config
└── compCT/
    ├── sampleA.1.fastq.gz
    └── sampleA.2.fastq.gz
```

## Usage


```bash
nextflow run main.nf
```

Or pass the paths on the command line:

```bash
nextflow run main.nf \
    --index /path/to/salmon_index \
    --reads 'data/*.{1,2}.fastq.gz' \
    --outdir results/quant
```

Resume a failed or interrupted run:

```bash
nextflow run main.nf -resume
```

By default, the pipeline uses up to 64 cores, with 16 per sample.

