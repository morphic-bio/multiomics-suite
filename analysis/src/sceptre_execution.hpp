// Adapter for the MIT-licensed RapidGLM workflows, pareto and gpu_adaptive interfaces.
// See licenses/RapidGLM-MIT.txt and THIRD_PARTY_LICENSES.md.
// Opt-in high-MOI execution. Keep the ordinary CPU call independent of CUDA.
#pragma once

#include <filesystem>
#include <functional>
#include <iomanip>
#include <sstream>
#include <type_traits>
#ifdef MSA_WITH_CUDA
#include <boost/property_tree/json_parser.hpp>
#include <rapidglm/gpu_trial.hpp>
#include <adaptive_recount.hpp>
#endif

namespace msa::execution {
using rapidglm::Guide;
using rapidglm::Pair;
using rapidglm::SceptreOptions;
using rapidglm::SceptreResult;
namespace tail = rapidglm::pareto;

struct ControlFamily {
  std::vector<Guide> guides;
  std::map<std::string, size_t> folds;
  std::map<std::string, std::string> ids;
  std::vector<rapidglm::PairResult> fixed;
};

#ifdef MSA_WITH_CUDA
// RapidGLM's CRT backend has process-wide state. The command runs one test
// family at a time. Always release worker buffers, including on exceptions.
struct Device {
  bool active = false;
  ~Device() {
    if (!active) return;
    using namespace rapidglm::gpu_trial;
    end_screen();
    direct_enabled = false;
    boundary = {};
    cpu_reason = nullptr;
  }
  void start(const rapidglm::Matrix& x, SceptreOptions& o, RunRecord& rec) {
    using namespace rapidglm::gpu_trial;
    int n = 0;
    cudaDeviceProp prop{};
    if (cudaGetDeviceCount(&n) != cudaSuccess || n != 1 || cudaGetDeviceProperties(&prop, 0) != cudaSuccess)
      fail("--device cuda needs one usable GPU. Select one with CUDA_VISIBLE_DEVICES");
    active = true;
    configure_crt();
    if (!crt_tuning.counts || o.resampling.confirm) fail("CUDA requires device counts and --confirm-draws 0");
    mode = Mode::crt;
    crt_mode = CrtMode::fused;
    philox_hazard = true;
    direct_enabled = true;
    fit_mode = FitMode::compact;
    binomial_assignments = true;
    t3::plan_device(x, o);
    if (cpu_reason) fail(std::string("CUDA cannot run this screen: ") + cpu_reason);
    begin_screen();
    auto& info = rec.results()["cuda"];
    info["device"] = prop.name;
    std::ostringstream id;
    for (unsigned char c : prop.uuid.bytes) id << std::hex << std::setfill('0') << std::setw(2) << int(c);
    info["uuid"] = id.str();
    info["ordinal"] = 0;
  }
  void record(const SceptreResult& out, RunRecord& rec) {
    using namespace rapidglm::gpu_trial;
    const auto stats = crt_stats();
    if (!stats.draws) fail("CUDA was requested but no draws reached the device");
    const auto fits = fit_stats();
    auto& info = rec.results()["cuda"];
    info["crt_draws"] = stats.draws;
    info["batches"] = stats.batches;
    info["device_counted_pairs"] = stats.counted_pairs;
    info["null_attempts"] = fits.null_attempts;
    info["null_cpu_retries"] = fits.null_retries;
    info["assignment_attempts"] = fits.assignment_attempts;
    info["assignment_cpu_retries"] = fits.assignment_retries;
    info["effect_fits"] = out.effects_on_gpu;
    info["effect_fits_on_cpu"] = out.effects_on_cpu;
    std::ostringstream counters;
    write_record(counters);
    std::istringstream stream("{\"schema\":1" + counters.str() + "}");
    boost::property_tree::ptree root;
    boost::property_tree::read_json(stream, root);
    info["direct_counted_pairs"] = root.get<uint64_t>("gpu_trial.direct_counted_pairs");
  }
};

// Whether any listed discovery pair passes pair QC: one grid request per target,
// up to the first that has such a pair.
inline bool any_pair_passes(const rapidglm::Matrix& design, const rapidglm::CountMatrix& y,
    const rapidglm::SparseCSC& assignments, const std::vector<Guide>& guides, const std::vector<Pair>& pairs,
    const SceptreOptions& o) {
  std::map<std::string, std::set<size_t>> requested;
  for (const auto& p : pairs) requested[p.target].insert(p.response);
  for (const auto& target : requested) {
    rapidglm::SceptreGrid grid;
    grid.discovery_targets = {target.first};
    grid.responses.assign(target.second.begin(), target.second.end());
    if (!rapidglm::sceptre_pair_qc(design, y, assignments, guides, grid, {}, o).passing.empty()) return true;
  }
  return false;
}

inline SceptreResult adaptive_run(const rapidglm::Matrix& design, const rapidglm::CountMatrix& y,
    const rapidglm::SparseCSC& assignments, const std::vector<Guide>& guides, const std::vector<Pair>& pairs,
    const SceptreOptions& o, boost::property_tree::ptree plan, RunRecord& rec, const std::string& dir,
    const ControlFamily* controls, const std::function<void(const SceptreResult&)>& publish) {
  const auto prefix = join_path(dir, "adaptive");
  auto& a = rec.results()["adaptive_empirical"];
  plan.put("pairs", prefix + ".pairs.tsv");
  std::ofstream list(prefix + ".pairs.tsv");
  list << "response\ttarget\tkind\n";
  for (const auto& p : pairs) {
    if (p.kind != rapidglm::PairKind::discovery) fail("adaptive empirical accepts discovery pairs only");
    list << p.response << '\t' << p.target << "\tdiscovery\n";
  }
  list.close();
  if (!list) fail("cannot write adaptive input");
  size_t excluded = 0;
  t3::Depths depths{};
  auto result = t3::run(plan, prefix, design, y, assignments, guides, {}, o, excluded, &depths,
                        controls ? &controls->folds : nullptr);
  a["prior_exceeded"] = depths.prior_exceeded;
  a["excluded"] = excluded;
  a["promoted"] = result.tests.size();
  a["valid_pilots"] = pairs.size() - excluded;
  a["not_promoted"] = pairs.size() - excluded - result.tests.size();
  std::map<std::pair<size_t, std::string>, rapidglm::PairResult> confirmed;
  for (const auto& r : result.tests) confirmed.emplace(std::make_pair(r.response, r.target), r);
  result.tests.clear();
  for (const auto& p : pairs) {
    auto it = confirmed.find({p.response, p.target});
    if (it != confirmed.end()) result.tests.push_back(it->second);
    else {
      rapidglm::PairResult r;
      r.target = p.target;
      r.response = p.response;
      r.guide = "union";
      r.status = "not_promoted";
      r.cells = design.rows;
      result.tests.push_back(r);
    }
  }
  std::ifstream failures(prefix + ".failed.tsv");
  std::string line;
  if (!std::getline(failures, line)) fail("missing adaptive failure table");
  std::ifstream screen(prefix + ".screen.bin", std::ios::binary);
  for (auto& r : result.tests) {
    t3::Info info{};
    if (!screen.read(reinterpret_cast<char*>(&info), sizeof(info))) fail("incomplete adaptive pilot");
    if (r.status == "not_promoted" && info.n) {
      r.draws = info.n;
      r.statistic = info.statistic;
    }
  }
  size_t seen = 0;
  while (std::getline(failures, line)) {
    const auto f = split(line, '\t');
    if (f.size() != 4) fail("invalid adaptive failure table");
    auto& r = result.tests.at(std::stoull(f[0]));
    if (r.target != f[2] || r.response != std::stoull(f[1]) || r.status != "not_promoted")
      fail("inconsistent adaptive failure table");
    r.status = f[3];
    if (r.status == "failed_pair_qc") {
      r.adjusted_p = std::numeric_limits<double>::quiet_NaN();
      std::vector<bool> treated(design.rows);
      for (size_t j = 0; j < guides.size(); ++j)
        if (guides[j].target == r.target)
          assignments.for_each(j, [&](size_t cell, double x) { if (x) treated[cell] = true; });
      y.for_each(r.response, [&](size_t cell, double) {
        ++(treated[cell] ? r.nonzero_treatment : r.nonzero_control);
      });
    }
    ++seen;
  }
  if (seen != excluded) fail("incomplete adaptive failure table");
  // The held-out recount cannot change these rows. Publish the complete
  // request (including failed and unpromoted pairs) before starting it.
  if (controls) {
    confirmed.clear();
    publish(result);
    const auto& fixed = controls->fixed;
    const auto held = t3::recount_controls(design, y, assignments, controls->guides, {}, o, depths,
        o.resampling.seed, plan.get<uint64_t>("confirmation_seed"), fixed);
    const auto path = prefix + ".held.tsv";
    std::ofstream audit(path + ".tmp");
    if (!audit) fail("cannot create adaptive held-out control table: " + path);
    audit << std::setprecision(17)
          << "response\ttarget\tfold\tdraws\tp_native\tpareto_status\tp_value\tfixed_q"
             "\tconfirmation_draws\tconfirmation_p\tadaptive_p\tadaptive_q\tguide\tfeature\n";
    size_t passes = 0, recounted = 0;
    tail::Counts counts;
    for (size_t i = 0; i < fixed.size(); ++i) {
      const auto& r = fixed[i];
      const bool fallback = tail::is_fallback(r.pareto_status);
      recounted += fallback;
      passes += held.q[i] <= o.alpha;
      counts.add({held.p[i], r.pareto_status});
      audit << r.response << '\t' << r.target << '\t' << controls->folds.at(r.target) << '\t'
            << r.draws << '\t' << r.native_p << '\t' << rapidglm::pareto_status(r.pareto_status)
            << '\t' << r.p_value << '\t' << held.fixed_q[i] << '\t' << held.draws[i] << '\t'
            << (fallback ? held.p[i] : r.native_p) << '\t' << held.p[i] << '\t' << held.q[i] << '\t'
            << controls->ids.at(r.target) << '\t' << o.response_ids.at(r.response) << '\n';
    }
    audit.close();
    if (!audit) fail("cannot write adaptive held-out control table: " + path);
    std::filesystem::rename(path + ".tmp", path);
    auto& report = rec.results()["tail_calibration"];
    report["fixed_held_out_bh"] = report["held_out_bh"];
    report["held_out_bh"] = passes;
    report["adaptive_recounts"] = recounted;
    report["adaptive_held_out_hits"] = std::vector<int64_t>(counts.hits.begin(), counts.hits.end());
  }
  return result;
}
#endif

inline Value summary(const tail::Counts& c) {
  auto v = Value::dict();
  v["valid"] = c.pairs;
  v["hits"] = std::vector<int64_t>(c.hits.begin(), c.hits.end());
  v["fitted"] = c.fitted;
  v["loss"] = c.loss();
  return v;
}

// Keep source compatibility with RapidGLM 1.8.0, whose rule holds only
// the three fitted parameters. Preserve all training metadata on newer rules.
template <class Rule>
Rule held_out_rule(Rule trained, size_t i) {
  const auto chosen = tail::candidate(i);
  trained.q = chosen.q;
  trained.scale_multiplier = chosen.scale_multiplier;
  trained.shape_addition = chosen.shape_addition;
  return trained;
}

template <class Responses>
void train(const rapidglm::Matrix& design, const Responses& y, const rapidglm::SparseCSC& assignments,
           std::vector<Guide> guides, SceptreOptions& o, const std::set<size_t>& features,
           size_t folds, RunRecord& rec, const std::string& dir, ControlFamily* controls_out = nullptr) {
  std::map<std::string, size_t> controls, multiplicity;
  for (const auto& g : guides) ++multiplicity[g.target];
  for (size_t i = 0; i < guides.size(); ++i)
    if (guides[i].non_targeting) controls.emplace(guides[i].id, i);
  if (controls.size() < folds) fail("need at least one non-targeting guide per fold");
  auto& report = rec.results()["tail_calibration"];
  report["levels"] = std::vector<double>(tail::levels.begin(), tail::levels.end());
  std::map<std::string, size_t> fold_of;
  std::map<std::string, std::string> ids;
  size_t rank = 0;
  for (const auto& c : controls) {
    auto& g = guides[c.second];
    if (multiplicity.at(g.target) > 1) {
      g.target = "control_" + g.id;
      if (multiplicity.count(g.target)) fail("ambiguous non-targeting guide name");
    }
    const size_t fold = rank++ % folds;
    fold_of[g.target] = fold;
    ids[g.target] = g.id;
    report["fold_by_guide"][g.id] = fold;
  }
  std::vector<Pair> panel;
  for (auto j : features)
    for (const auto& c : controls) panel.push_back({j, guides[c.second].target, rapidglm::PairKind::discovery});
  rapidglm::ParetoCalibration training(fold_of);
  auto opt = o;
  opt.family = rapidglm::AdjustmentFamily::tested;
  opt.family_size = {};
  opt.effect_fits = rapidglm::EffectFits::none;
  opt.pareto_controls = &training;
  const auto raw = rapidglm::sceptre(design, y, assignments, guides, panel, {}, opt);
  opt.pareto_controls = nullptr;
  o.pareto_rule = training.rule();
  const auto all = training.grid();
  const auto groups = training.folds();
  std::ofstream grid(join_path(dir, "tail_grid.tsv"));
  grid << std::setprecision(17) << "training\tquantile\tscale_multiplier\tshape_addition\tloss\tpairs\tfitted\tp01\tp001\tp0001\tchosen\n";
  auto choose = [&](const std::string& name, const tail::Grid& g) {
    if (std::none_of(g.begin(), g.end(), [](const auto& c){ return c.fitted > 0; }))
      fail("no usable tail in control training set " + name);
    size_t best = tail::best(g);
    std::vector<double> loss;
    for (size_t i = 0; i < g.size(); ++i) {
      auto rule = tail::candidate(i);
      const auto& c = g[i];
      loss.push_back(c.loss());
      grid << name << '\t' << rule.q << '\t' << rule.scale_multiplier << '\t' << rule.shape_addition << '\t'
           << c.loss() << '\t' << c.pairs << '\t' << c.fitted;
      for (auto n : c.hits) grid << '\t' << n;
      grid << '\t' << (i == best) << '\n';
    }
    const auto r = tail::candidate(best);
    auto& record = report["training"][name];
    record["loss_grid"] = loss;
    record["chosen_index"] = best;
    record["quantile"] = r.q;
    record["scale_multiplier"] = r.scale_multiplier;
    record["shape_addition"] = r.shape_addition;
    return best;
  };
  choose("all", all);
  std::ofstream table(join_path(dir, "tail_controls.tsv")), counts(join_path(dir, "tail_counts.tsv"));
  table << std::setprecision(17) << "fold\tguide\ttarget\tfeature\tnative_p\theld_out_p\tstatus\n";
  counts << "fold\tvalid\tbefore_01\tbefore_001\tbefore_0001\tafter_01\tafter_001\tafter_0001\tloss\n";
  auto write_counts = [&](const std::string& key, const tail::Counts& x, const tail::Counts& z) {
    report["controls"][key]["before"] = summary(x);
    report["controls"][key]["held_out"] = summary(z);
    counts << key << '\t' << x.pairs;
    for (auto n : x.hits) counts << '\t' << n;
    for (auto n : z.hits) counts << '\t' << n;
    counts << '\t' << std::setprecision(17) << z.loss() << '\n';
  };
  tail::Counts before, after;
  std::map<std::string, int64_t> excluded;
  std::vector<double> held;
  for (const auto& e : groups) {
    const auto key = std::to_string(e.first);
    auto i = choose("without_" + key, tail::without(all, e.second));
    opt.pareto_rule = held_out_rule(*o.pareto_rule, i);
    std::vector<Pair> subset;
    for (const auto& pair : panel) if (fold_of.at(pair.target) == e.first) subset.push_back(pair);
    auto cv = rapidglm::sceptre(design, y, assignments, guides, subset, {}, opt);
    tail::Counts x, z;
    for (const auto& t : cv.tests) {
      if (!std::isfinite(t.native_p)) {
        if (t.status == "ok" || t.status == "not_run" || !std::isnan(t.native_p) || !std::isnan(t.p_value))
          fail("inconsistent held-out control failure");
        ++excluded[t.status];
        continue;
      }
      if (t.status != "ok" || !std::isfinite(t.p_value)) fail("invalid held-out control result");
      if (controls_out) controls_out->fixed.push_back(t);
      x.add({t.native_p, rapidglm::ParetoStatus::native});
      z.add({t.p_value, t.pareto_status});
      held.push_back(t.p_value);
      table << key << '\t' << ids.at(t.target) << '\t' << t.target << '\t' << o.response_ids.at(t.response)
            << '\t' << t.native_p << '\t' << t.p_value << '\t' << rapidglm::pareto_status(t.pareto_status) << '\n';
    }
    if (e.second[i].hits != z.hits || e.second[i].pairs != z.pairs) fail("held-out calibration replay changed counts");
    write_counts(key, x, z);
    before.merge(x);
    after.merge(z);
  }
  write_counts("all", before, after);
  std::sort(held.begin(), held.end());
  // Adaptive recounts use the fitted pairs in the frozen grid. Preserve the
  // original QC denominator for the ordinary fixed-depth workflow.
  if (held.size() != all.front().pairs) fail("control replay differs from training");
  std::vector<double> native;
  for (const auto& t : raw.tests) if (std::isfinite(t.p_value)) native.push_back(t.p_value);
  if (native.size() != held.size()) fail("control replay changed the fitted family");
  std::sort(native.begin(), native.end());
  const size_t family_size = controls_out ? held.size() : raw.family_size[0];
  size_t bh = 0, initial = 0;
  for (size_t j = 0; j < held.size(); ++j)
    if (held[j] <= o.alpha * (j+1) / family_size) bh = j+1;
  for (size_t j = 0; j < native.size(); ++j)
    if (native[j] <= o.alpha * (j+1) / family_size) initial = j+1;
  if (controls_out) {
    if (controls_out->fixed.size() != held.size()) fail("adaptive control family size changed");
    controls_out->guides = std::move(guides);
    controls_out->folds = std::move(fold_of);
    controls_out->ids = std::move(ids);
  }
  report["requested"] = panel.size();
  report["family_size"] = family_size;
  report["held_excluded"] = panel.size() - held.size();
  for (const auto& x : excluded) report["excluded_by_status"][x.first] = x.second;
  report["before_bh"] = initial;
  report["held_out_bh"] = bh;
  grid.close(); table.close(); counts.close();
  if (!grid || !table || !counts) fail("cannot write calibration tables");
}

template <class Responses>
SceptreResult screen(const rapidglm::Matrix& design, const Responses& y, const rapidglm::SparseCSC& assignments,
    const std::vector<Guide>& guides, const std::vector<Pair>& pairs, SceptreOptions o,
    const std::set<size_t>& features, bool cuda, bool calibration, size_t folds, bool adaptive,
    const Args& args, RunRecord& rec, const std::string& dir,
    const std::function<void(const SceptreResult&)>& publish) {
#ifdef MSA_WITH_CUDA
  Device device;
  if (cuda) device.start(design, o, rec);
  if (adaptive) {
    if constexpr (std::is_same_v<Responses, rapidglm::CountMatrix>) {
      boost::property_tree::ptree plan;
      auto& a = rec.results()["adaptive_empirical"];
      for (std::string key : {"prior-m", "prior-r", "confirmation-seed"}) {
        auto value = args.get_int(key, -1);
        if (value < 0) fail("negative --" + key);
        std::replace(key.begin(), key.end(), '-', '_');
        plan.put(key, value);
        a[key] = value;
      }
      t3::validate_plan(plan, join_path(dir, "adaptive"), o);
      ControlFamily controls;
      if (calibration) {
        const auto seed = plan.get<uint64_t>("confirmation_seed");
        auto training = o;
        training.resampling.seed = seed;
        training.resampling.budgets = {499, rapidglm::gpu_trial::calibration_draws};
        training.resampling.screen = .02;
        training.pareto_fallback = rapidglm::ParetoFallback::counted;
        train(design, y, assignments, guides, training, features, folds, rec, dir, &controls);
        o.pareto_rule = training.pareto_rule;
        auto& report = rec.results()["tail_calibration"];
        report["training_seed"] = seed;
        report["training_draws"] = rapidglm::gpu_trial::calibration_draws;
        report["fallback"] = "counted";
      }
      if (!any_pair_passes(design, y, assignments, guides, pairs, o)) {
        // The adaptive screen needs a pair that passes pair QC. Without one, report the
        // family as not evaluable: every row is failed_pair_qc and nothing is drawn.
        auto out = rapidglm::sceptre(design, y, assignments, guides, pairs, {}, o);
        auto& plan_record = rec.results()["adaptive_empirical"];  // training added entries: look it up again
        plan_record["prior_exceeded"] = false;
        plan_record["excluded"] = pairs.size();
        for (const char* key : {"promoted", "valid_pilots", "not_promoted"}) plan_record[key] = 0;
        rec.results()["cuda"]["no_evaluable_pairs"] = true;
        if (calibration) device.record(out, rec);  // the control training drew on the device
        return out;
      }
      auto out = adaptive_run(design, y, assignments, guides, pairs, o, std::move(plan), rec, dir,
                              calibration ? &controls : nullptr, publish);
      device.record(out, rec);
      return out;
    } else fail("adaptive empirical needs a count response");
  }
#else
  (void)publish;
  (void)adaptive;
  (void)args;
  if (cuda) fail("--device cuda requested on a CPU build. Rebuild with -DMSA_WITH_CUDA=ON");
#endif
  if (calibration) train(design, y, assignments, guides, o, features, folds, rec, dir);
  auto out = rapidglm::sceptre(design, y, assignments, guides, pairs, {}, o);
#ifdef MSA_WITH_CUDA
  if (cuda) {
    if (!out.tests.empty() && std::all_of(out.tests.begin(), out.tests.end(),
          [](const auto& test) { return test.status == "failed_pair_qc"; }) && !calibration) {
      // No resampling is possible for a family that fails pair QC in its entirety.
      rec.results()["cuda"]["no_evaluable_pairs"] = true;
    } else device.record(out, rec);
  }
#endif
  return out;
}
} // namespace msa::execution
