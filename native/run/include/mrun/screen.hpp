// The plan of a screen: `multiomics count` on an experiment file that lists several captures.
// Each capture is planned as the single-capture run of its derived experiment file, in
// <out>/captures/<capture>/; the pooled stages analyse every capture's packaged object and
// fragments together. Design: docs/design/COUNT_CAPTURES_20261007.md.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "mrun/experiment.hpp"
#include "mrun/plan.hpp"
#include "mrun/reference.hpp"

namespace mrun {

struct CapturePlan {
  std::string id;
  std::string directory;     // <out>/captures/<id>: a single-capture run directory
  Experiment experiment;     // the derived single-capture experiment
  std::string fingerprint;   // capture_fingerprint of that experiment
  bool adopted = false;      // the pooled command: a finished run is used, nothing is processed
  std::string adopted_from;  // its run directory
  Plan plan;                 // the capture's stages (not built for an adopted capture)
};

struct ScreenPlan {
  std::string out_dir;
  const Profile* profile = nullptr;  // one profile per screen
  bool per_capture = false;          // [analysis] per_capture: captures also run their own analysis
  std::vector<CapturePlan> captures;
  Plan pooled;                       // the pooled analysis stages; its directories are the screen's
  std::string samples_path, samples_text;  // rendered/samples.tsv, the input of the pooled analyze run
};

// Plans every capture (unless adopted) and the pooled stages, with the preflight checks of each;
// throws UsageError on the first problem. `adopted` maps capture identifiers to finished run
// directories; it is empty (the single command) or names every capture (the pooled command).
ScreenPlan make_screen_plan(const Experiment& screen, const Reference& reference, const CountOptions& options,
                            const std::map<std::string, std::string>& adopted);

// The samplesheet of the pooled analyze run: one row per capture with its packaged object, its
// fragments (the AEV1 sidecar), the reference's barcode translation and, for the profiles whose
// single run passes --protein-raw-mex, its raw matrix.
std::string samplesheet_text(const ScreenPlan& plan, const Reference& reference);

}  // namespace mrun
