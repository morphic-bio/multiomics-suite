multiomics-profile 1
name multiome
summary 10x Multiome: RNA and ATAC
# Generated from recipes/run_star_multiome_lane_smoke.sh --profile matrices-peaks with FASTQ inputs
# (STAR_COMMAND, then the native atac-peak-mex step); option order is the recipe's.
libraries Gene Expression; Chromatin Accessibility
default atac_output sidecar
default solo_features gene-genefull
package rna atac
analysis run regulatory
mkdir {tmp}/chromap_tmp
output atac_sidecar {processing}/atac_fragments.bin
output atac_peaks {processing}/atac_peaks.narrowPeak
output atac_summits {processing}/atac_summits.bed
output atac_peak_mex {processing}/atac/peak_mex
output atac_metrics {processing}/atac/atac_metrics.tsv
output atac_bam {processing}/atac_possorted.bam
command processing
--runThreadN {threads}
--genomeDir {star_genome_dir}
--readFilesIn {gex_r2} {gex_r1}
?max_reads --readMapNumber {max_reads}
--outFileNamePrefix {processing}/
--outTmpDir {tmp}/tmp
--outSAMtype None
--clipAdapterType CellRanger4
--clip3pPolyG yes
--alignEndsType Local
--chimSegmentMin 1000000
--soloType CB_UMI_Simple
--soloCBstart 1
--soloCBlen 16
--soloUMIstart 17
--soloUMIlen 12
--soloBarcodeReadLength 0
--soloCBwhitelist {gex_whitelist}
--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
--soloUMIfiltering MultiGeneUMI_CR
--soloUMIdedup 1MM_CR
--soloMultiMappers Unique
--soloCellFilter EmptyDrops_CR
--soloCbUbRequireTogether no
--soloStrand Forward
--soloFeatures {solo_features}
--soloCrGexFeature genefull
--soloCrMultimapRescue yes
--soloInlineHashMode no
--dynamicThreadInterface 1
--dynamicThreadConstMapPermits {threads}
--dynamicThreadFifoWaiters 1
--chromapAtacEnable 1
--chromapAtacStartMode concurrent
--chromapAtacReferenceFasta {chromap_fasta}
--chromapAtacIndex {chromap_index}
--chromapAtacRead1 {atac_r1}
--chromapAtacRead2 {atac_r3}
--chromapAtacBarcode {atac_r2}
--chromapAtacReadFormat {atac_read_format}
--chromapAtacBarcodeWhitelist {atac_whitelist}
--chromapAtacBarcodeTranslate {atac_to_gex}
--chromapAtacBarcodeTranslateFromFirst 1
--chromapAtacOutputFormat {atac_format}
?atac_output=bam --chromapAtacOutputFragments {processing}/atac_possorted.bam
--chromapAtacSecondaryFragments {processing}/atac_fragments.bin
?atac_output=bam --chromapAtacSortBam 1
?atac_summary --chromapAtacSummary {processing}/chromap_summary.csv
--chromapAtacThreads {chromap_threads}
--chromapAtacLowMem 0
--chromapAtacLowMemRam 0
--chromapAtacMacs3FragLowMem 0
--chromapAtacTempDir {tmp}/chromap_tmp
--chromapAtacTn5ShiftMode classical
end
command atac-peak-mex
--sidecar {processing}/atac_fragments.bin
--barcode-translate {atac_to_gex}
--barcode-translate-from-first
--call-peaks-from-sidecar
?macs3_qvalue --macs3-frag-qvalue {macs3_qvalue}
--peaks {processing}/atac_peaks.narrowPeak
--summits-out {processing}/atac_summits.bed
--out-dir {processing}/atac/peak_mex
--metrics-tsv {processing}/atac/atac_metrics.tsv
--threads {chromap_threads}
--temp-dir {tmp}/chromap_tmp
end
