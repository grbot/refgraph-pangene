# refgraph-pangene

Nextflow DSL2 workflow to build a pangenome graph from protein-to-genome alignments.

## What the workflow does

1. **`MINIPROT_ALIGN`**
   - Aligns proteins (`.faa`) to each genome FASTA in the samplesheet using `miniprot`
   - Writes one PAF per sample/contigset label to:
   - `results/01_miniprot_paf/`

2. **`PANGENE_GRAPH`**
   - Combines all PAFs with `pangene`
   - Produces `graph.gfa` in:
   - `results/02_pangene_graph/`

3. **Optional utilities (`pangene.js` via `k8`)**
   - `PANGENE_CALL_BUBBLES` → `bubble.txt` in `results/03_pangene_call/`
   - `PANGENE_GFA2MATRIX` → `gene_presence_absence.Rtab` in `results/04_gfa2matrix/`

## Inputs

### Required

- `--samplesheet` : TSV file with a header
- `--proteins` : protein FASTA (`.faa`)

### Samplesheet format

Preferred columns:

```tsv
sample_id	contigset	genome_fasta
HG00096	hap1	/path/HG00096.hap1.fna
HG00096	hap2	/path/HG00096.hap2.fna
```

Accepted aliases in `main.nf`:

- `sample_id` (or `sample`, `id`)
- `contigset` (or `hap`, `haplotype`, `set`)
- `genome_fasta` (or `genome`, `fasta`)

## Quick start

### SLURM profile

```bash
nextflow run main.nf \
  --samplesheet /path/samples.tsv \
  --proteins /path/proteins.faa \
  --outdir /path/results \
  -profile slurm
```

### Local profile

```bash
nextflow run main.nf \
  --samplesheet /path/samples.tsv \
  --proteins /path/proteins.faa \
  --outdir results \
  -profile local
```

## Key parameters

- `--outdir` (default: `results`)
- `--threads` (default: `16`)
- `--miniprot_args` (default: `"--outs=0.97 --no-cs -Iut${params.threads}"`)
- `--bacterial` (default: `false`, adds `-S` to miniprot)
- `--pangene_args` (default: empty)
- `--run_call` (default: `true`)
- `--run_matrix` (default: `true`)

## Execution config notes

From `nextflow.config`:

- Default process container:
  - `docker://quay.io/grbot/pangene-miniprot-k8`
- `singularity.enabled = true` and `autoMounts = true`
- Singularity cache dir set to:
  - `/scratch3/users/gerrit/.singularity/cache/`
- SLURM profile:
  - `process.executor = 'slurm'`
  - queue: `Main`
  - submit rate limit: `10 sec`

## Outputs and reports

Pipeline metadata is written to:

- `${outdir}/pipeline_info/execution_trace.txt`
- `${outdir}/pipeline_info/execution_report.html`
- `${outdir}/pipeline_info/execution_timeline.html`
- `${outdir}/pipeline_info/pipeline_dag.svg` (requires Graphviz)

## Requirements

- Nextflow (DSL2)
- Java runtime compatible with your Nextflow version
- Singularity/Apptainer (enabled in config)

## Troubleshooting

- Keep all CLI paths on one line (especially `--proteins`).
- If Singularity pull/cache errors occur, verify permissions and free space for:
  - `/scratch3/users/gerrit/.singularity/cache/`
- If Nextflow fails with Java class version errors, use a Java version supported by your Nextflow release.
