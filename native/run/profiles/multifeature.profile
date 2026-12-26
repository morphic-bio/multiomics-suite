multiomics-profile 1
name multifeature
summary RNA, ATAC and CRISPR guides with antibodies, sample hashtags or Custom libraries in one run
# The catatac profile with more than one kind of feature library. Every feature row names its own
# star_feature_ref, so there is no run-wide feature reference; a row whose barcodes need a fixed
# chemistry names it in star_chemistry.
libraries Gene Expression; Chromatin Accessibility; CRISPR Guide Capture; Antibody Capture; Multiplexing Capture; Custom
default atac_output sidecar
package rna atac guide protein hash state
analysis run perturbation
mkdir {tmp}/chromap_tmp
output atac_sidecar {processing}/atac_fragments.bin
output atac_peaks {processing}/atac/atac_peaks.narrowPeak
output atac_summits {processing}/atac/atac_summits.bed
output atac_peak_mex {processing}/atac/peak_mex
output atac_metrics {processing}/atac/atac_metrics.tsv
output atac_bam {processing}/atac_possorted.bam
command processing
--runThreadN {threads}
--genomeDir {star_genome_dir}
--readFilesIn {gex_r2} {gex_r1}
--readFilesCommand zcat
?max_reads --readMapNumber {max_reads}
--outFileNamePrefix {processing}/
--outTmpDir {tmp}/star_tmp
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
--soloFeatures GeneFull
--soloCrGexFeature genefull
--soloCrMultimapRescue yes
--soloInlineHashMode no
--defaultCrCompat yes
--pfMultiConfig {config}
--crWhitelist {gex_whitelist}
--dynamicThreadInterface 1
--dynamicThreadConstMapPermits {threads}
--dynamicThreadFifoWaiters 1
--dynamicThreadTelemetry 1
--crAssignConsumerThreads -1
--crAssignSearchThreads 1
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
--chromapAtacThreads {threads}
--chromapAtacLowMem 1
--chromapAtacLowMemRam 0
--chromapAtacMacs3FragLowMem 1
--chromapAtacTempDir {tmp}/chromap_tmp
--chromapAtacTn5ShiftMode classical
--multiomeAtacPeakMexInline yes
--multiomeAtacPeakMexOutDir {processing}/atac/peak_mex
--multiomeAtacPeakNarrowPeak {processing}/atac/atac_peaks.narrowPeak
--multiomeAtacPeakSummits {processing}/atac/atac_summits.bed
--multiomeAtacPeakMetricsTsv {processing}/atac/atac_metrics.tsv
--multiomeAtacPeakThreads {threads}
?macs3_qvalue --chromapAtacMacs3FragQvalue {macs3_qvalue}
end
