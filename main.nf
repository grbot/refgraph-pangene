#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
  Pangene graph workflow (miniprot -> pangene -> optional pangene.js utilities)

  Samplesheet TSV (header required):
    sample_id    contigset    genome_fasta
    HG00096      hap1        /path/HG00096.hap1.fna
    HG00096      hap2        /path/HG00096.hap2.fna
    ...

  Run:
    nextflow run main.nf \
      --samplesheet samples.tsv \
      --proteins proteins.faa \
      --outdir results \
      -profile conda
*/

params.samplesheet   = params.samplesheet ?: null
params.proteins      = params.proteins    ?: null
params.outdir        = params.outdir      ?: "results"

params.threads       = params.threads     ?: 16
params.miniprot_args = params.miniprot_args ?: "--outs=0.97 --no-cs -Iut${params.threads}"
params.bacterial     = params.bacterial   ?: false  // if true, add -S (disable splicing) per pangene README
params.pangene_args  = params.pangene_args ?: ""    // e.g. "-a2 -p0"

params.run_call      = params.run_call    ?: true   // k8 pangene.js call
params.run_matrix    = params.run_matrix  ?: true   // k8 pangene.js gfa2matrix

process MINIPROT_ALIGN {
  tag "${sample_id}:${contigset}"
  publishDir "${params.outdir}/01_miniprot_paf", mode: 'copy'

  cpus params.threads

  input:
    tuple val(sample_id), val(contigset), val(label), path(genome_fasta)
    path proteins_faa

  output:
    tuple val(sample_id), val(contigset), val(label), path("${label}.paf")

  script:
    def extra = params.bacterial ? "-S" : ""
    """
    miniprot ${params.miniprot_args} ${extra} ${genome_fasta} ${proteins_faa} > ${label}.paf
    """
}

process PANGENE_GRAPH {
  tag "pangene_graph"
  publishDir "${params.outdir}/02_pangene_graph", mode: 'copy'

  input:
    path pafs

  output:
    path "graph.gfa"

  script:
    def paf_list = pafs.collect { it.getName() }.join(' ')
    """
    pangene ${params.pangene_args} ${paf_list} > graph.gfa
    """
}

process PANGENE_CALL_BUBBLES {
  tag "pangene_call"
  publishDir "${params.outdir}/03_pangene_call", mode: 'copy'

  input:
    path graph_gfa

  output:
    path "bubble.txt"

  script:
    """
    k8 /usr/local/bin/pangene.js call ${graph_gfa} > bubble.txt # pangene.js is located here in container: /usr/local/bin/pangene.js
    """
}

process PANGENE_GFA2MATRIX {
  tag "pangene_matrix"
  publishDir "${params.outdir}/04_gfa2matrix", mode: 'copy'

  input:
    path graph_gfa

  output:
    path "gene_presence_absence.Rtab"

  script:
    """
    k8 /usr/local/bin/pangene.js gfa2matrix ${graph_gfa} > gene_presence_absence.Rtab # pangene.js is located here in container: /usr/local/bin/pangene.js
    """
}

workflow {

  if( !params.samplesheet )
    error "Missing --samplesheet (TSV with sample_id, contigset, genome_fasta)."

  if( !params.proteins )
    error "Missing --proteins (FAA)."

  nextflow.Channel
    .fromPath(params.samplesheet)
    .splitCsv(header:true, sep:'\t')
    .map { row ->
      def sid = row.sample_id ?: row.sample ?: row.id
      if( !sid ) error "samplesheet must have column 'sample_id'"

      def cset = row.contigset ?: row.hap ?: row.haplotype ?: row.set
      if( !cset ) error "samplesheet must have column 'contigset' (e.g., hap1/hap2)"

      def g = row.genome_fasta ?: row.genome ?: row.fasta
      if( !g ) error "samplesheet must have column 'genome_fasta'"

      def label = "${sid}_${cset}".toString()
      tuple(sid.toString(), cset.toString(), label, file(g))
    }
    .set { genomes_ch }

  def proteins_faa = file(params.proteins)

  // 1) miniprot align proteins to each (sample,contigset) genome -> per-label PAF
  paf_ch = MINIPROT_ALIGN(genomes_ch, proteins_faa)

  // 2) pangene builds a single graph from all PAFs
  graph_ch = paf_ch
    .map { sid, cset, label, paf -> paf }
    .collect()
    | PANGENE_GRAPH

  // 3) optional utilities
  if( params.run_call ) {
    PANGENE_CALL_BUBBLES(graph_ch)
  }

  if( params.run_matrix ) {
    PANGENE_GFA2MATRIX(graph_ch)
  }
}
