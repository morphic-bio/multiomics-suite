multiomics-profile 1
name protein
summary RNA, ATAC and protein (Antibody Capture), with optional table-backed Custom libraries (for example HIV state)
# Generated from tests/multi_feature/test_hiv_dogma_four_arm_table_smoke.sh (CMD); option order is the runner's.
libraries Gene Expression; Chromatin Accessibility; Antibody Capture; Custom
default atac_output sidecar
package rna atac protein state
analysis run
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
--outTmpDir {tmp}/star_tmp/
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
--pfMultiConfig {config}
--crWhitelist {gex_whitelist}
--crChemistry TRU
--crOutputChemistry TRU
--crMinUmi 10
--defaultCrCompat yes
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
--chromapAtacMacs3FragLowMem 1
--chromapAtacTempDir {tmp}/chromap_tmp
--chromapAtacTn5ShiftMode classical
--multiomeAtacPeakMexInline yes
--multiomeAtacPeakMetricsTsv {processing}/atac/atac_metrics.tsv
--multiomeAtacPeakMexOutDir {processing}/atac/peak_mex
--multiomeAtacPeakNarrowPeak {processing}/atac/atac_peaks.narrowPeak
--multiomeAtacPeakSummits {processing}/atac/atac_summits.bed
--multiomeAtacPeakThreads {threads}
?macs3_qvalue --chromapAtacMacs3FragQvalue {macs3_qvalue}
end
