// Integration code derived from STAR Suite 6e8385375942d59b25b90b3aa9db0a87b9fefc7a.
// MIT license: see native/STAR-SUITE-LICENSE.
#pragma once
#include "StarHost.h"
#include <cstdint>
#include <map>
#include <ostream>
#include <string>
#include <vector>
struct AtacRunContext : star::host::RunView {
        // In-process Chromap ATAC (STAR libchromap contract); off unless chromapAtacEnable=1
        struct {
            int enabled = 0;
            std::string referenceFasta;
            std::string chromapIndex;
            std::string inputFormat = "fastq";
            std::string read1Csv;
            std::string read2Csv;
            std::string barcodeCsv;
            std::string readPairCbqCsv;
            std::string barcodeCbqCsv;
            std::string readFormat;
            std::string barcodeWhitelist;
            uint64_t barcodeSampleLimit = 20000000;
            std::string barcodeTranslate;
            // If 1, the barcode translate table is read in natural
            // <from_bc>\t<to_bc> order (col1 = source / hash key). Default 0
            // preserves the historical Chromap convention where col2 is the
            // hash key.
            int barcodeTranslateFromFirst = 0;
            std::string outputFragments;
            std::string secondaryFragments;
            std::string outputFormat = "BED";
            std::string summary;
            std::string tempDir;
            int threads = 1;
            int htsThreads = 0;
            int sortBam = 0;
            int writeIndex = 0;
            uint64_t sortBamRam = 8ULL * 1024 * 1024 * 1024;
            int emitNoYBam = 0;
            int emitYBam = 0;
            std::string noYOutput;
            std::string YOutput;
            int lowMem = 0;
            uint64_t lowMemRam = 0;
            // Threads for Chromap's low-memory merge (0 = chromapAtacThreads, 1 = serial).
            int lowMemFinalizeThreads = 0;
            int callMacs3FragPeaks = 0;
            std::string macs3FragPeaksOutput;
            std::string macs3FragSummitsOutput;
            std::string macs3FragKeepIntermediates;
            double macs3FragPvalue = 1e-5;
            double macs3FragQvalue = 0.0;
            int macs3FragMinLength = 200;
            int macs3FragMaxGap = 30;
            int macs3FragUint8Counts = 1;
            int macs3FragLowMem = 0;
            // Optional per-barcode ATAC evidence-from-peaks output (single-
            // process equivalent of the standalone scrna_build_atac_evidence
            // _from_peaks tool). When set to a real path, after concurrent
            // chromap ATAC + MACS3 FRAG peaks finish, STAR's orchestration
            // calls libscrna::atac::RunAtacEvidenceFromPeaks on the
            // just-produced binary sidecar + atac_peaks.narrowPeak and writes
            // the per-barcode evidence TSV here. Empty / "-" disables. No
            // effect when the FRAG narrowPeak isn't produced.
            std::string evidenceFromPeaksOutput;
            std::string tn5ShiftMode = "classical";
            std::string startMode = "postMapping";
        } chromapAtac;

        // Phase-2 Multiome ATAC peak/MEX materialization from the Chromap AEV1
        // sidecar. This is off by default for Phase B parity validation.
        struct {
            std::string inlineMode = "no";
            std::string barcodeTranslate;
            std::string barcodeTranslateFromFirst = "yes";
            std::string metricsTsv;
            std::string mexOutDir;
            std::string narrowPeak;
            std::string summits;
            std::string peakCallMode = "frag";
            std::string macsProfile;
            int threads = 0;       // 0 inherits runThreadN
            uint64_t maxBarcodes = 0;
        } multiomeAtacPeakMex;

    int dynamicThreadTelemetryIntervalSec;
    int dynamicThreadAtacFloor;
    int dynamicThreadAtacController;
    uint64_t dynamicThreadAtacWorkEstimate;
    std::map<std::string, int> inputLevels;
    AtacRunContext();
};
struct AtacParameterInfo { const char *name; const char *type; const char *defaultValue; };
const std::vector<AtacParameterInfo>& atacParameterTable();
bool parseAtacParameter(AtacRunContext&, const std::string&, const std::vector<std::string>&, int, std::string*);
bool validateAtacPermitOptions(const AtacRunContext&, std::string*);
std::ostream& hostLog();
