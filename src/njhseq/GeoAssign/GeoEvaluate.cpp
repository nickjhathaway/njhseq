#include "njhseq/GeoAssign/GeoEvaluate.hpp"

#include "njhseq/GeoAssign/GeoYearBins.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <numeric>
#include <set>
#include <thread>

#include <unordered_set>

namespace njhseq {
namespace geoassign {

namespace {

constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

/**@brief mean, ignoring NaN, matching numpy's nanmean (NaN when nothing is left)
 */
double nanMean(const std::vector<double>& v) {
  double s = 0;
  uint32_t n = 0;
  for (double x : v)
    if (!std::isnan(x)) { s += x; ++n; }
  return n ? s / n : NaN;
}

/**@brief sample standard deviation, ddof=1, which is what pandas .std() gives
 *
 * NaN for a single observation, as pandas returns, rather than 0.
 */
double sampleSd(const std::vector<double>& v) {
  std::vector<double> keep;
  for (double x : v) if (!std::isnan(x)) keep.push_back(x);
  if (keep.size() < 2) return NaN;
  const double m = nanMean(keep);
  double ss = 0;
  for (double x : keep) ss += (x - m) * (x - m);
  return std::sqrt(ss / double(keep.size() - 1));
}

/**@brief round half to even, which is what Python's round() does
 *
 * Not std::lround, which rounds half away from zero. The two differ on every group whose
 * sample count makes prop_test * n land exactly on a half -- 5 of the 45 countries in the
 * measured reference -- and the difference is a silent off-by-one in how many samples a
 * group holds out. std::nearbyint uses the current rounding mode, which is FE_TONEAREST
 * by default and is round-half-to-even.
 */
size_t halfToEven(double x) { return size_t(std::nearbyint(x)); }

/**@brief the levels' canonical order, for output sorting*/
const std::vector<std::string>& levelOrder() {
  static const std::vector<std::string> o{"country", "sub_region", "region", "continent"};
  return o;
}

size_t levelRank(const std::string& level) {
  const auto& o = levelOrder();
  for (size_t i = 0; i < o.size(); ++i) if (o[i] == level) return i;
  return o.size();
}

}  // namespace

uint32_t Split::nTrain() const {
  uint32_t n = 0;
  for (char c : inTrain) n += c ? 1 : 0;
  return n;
}
uint32_t Split::nTest() const {
  uint32_t n = 0;
  for (char c : inTest) n += c ? 1 : 0;
  return n;
}

Split stratifiedSplit(const std::vector<std::string>& groupOf,
                      const std::vector<std::string>& clusterOf, double propTest,
                      std::mt19937_64& rng) {
  const size_t N = groupOf.size();
  Split sp;
  sp.inTrain.assign(N, 0);
  sp.inTest.assign(N, 0);

  // group -> its samples, in a deterministic order
  std::map<std::string, std::vector<uint32_t>> byGroup;
  for (uint32_t i = 0; i < N; ++i)
    if (!groupOf[i].empty()) byGroup[groupOf[i]].push_back(i);

  const bool byCluster = !clusterOf.empty();
  for (auto& kv : byGroup) {
    auto& members = kv.second;

    if (byCluster) {
      // hold out whole collections, so relatives cannot straddle the split
      std::map<std::string, std::vector<uint32_t>> byClust;
      std::vector<uint32_t> noCluster;
      for (uint32_t i : members) {
        if (i < clusterOf.size() && !clusterOf[i].empty()) byClust[clusterOf[i]].push_back(i);
        else noCluster.push_back(i);
      }
      std::vector<std::string> names;
      for (const auto& c : byClust) names.push_back(c.first);
      std::shuffle(names.begin(), names.end(), rng);
      const size_t n = names.size();
      size_t nTest = halfToEven(propTest * double(n));
      nTest = n >= 2 ? std::min(std::max<size_t>(nTest, 1), n - 1) : 0;
      std::unordered_set<std::string> held(names.begin(), names.begin() + long(nTest));
      for (const auto& c : byClust)
        for (uint32_t i : c.second)
          (held.count(c.first) ? sp.inTest : sp.inTrain)[i] = 1;
      // a sample with no collection id cannot be held out as part of one
      for (uint32_t i : noCluster) sp.inTrain[i] = 1;
      continue;
    }

    std::vector<uint32_t> ids = members;
    std::shuffle(ids.begin(), ids.end(), rng);
    const size_t n = ids.size();
    size_t nTest = halfToEven(propTest * double(n));
    nTest = n >= 2 ? std::min(std::max<size_t>(nTest, 1), n - 1) : 0;
    for (size_t k = 0; k < n; ++k) (k < nTest ? sp.inTest : sp.inTrain)[ids[k]] = 1;
  }
  return sp;
}

double multiclassMcc(const std::vector<std::string>& yTrue,
                     const std::vector<std::string>& yPred) {
  std::set<std::string> labs(yTrue.begin(), yTrue.end());
  labs.insert(yPred.begin(), yPred.end());
  std::map<std::string, size_t> idx;
  for (const auto& l : labs) idx.emplace(l, idx.size());
  const size_t L = idx.size();

  std::vector<double> C(L * L, 0.0);
  for (size_t i = 0; i < yTrue.size(); ++i) C[idx[yTrue[i]] * L + idx[yPred[i]]] += 1.0;

  std::vector<double> tK(L, 0.0), pK(L, 0.0);
  double c = 0, s = 0;
  for (size_t r = 0; r < L; ++r)
    for (size_t q = 0; q < L; ++q) {
      const double v = C[r * L + q];
      tK[r] += v;
      pK[q] += v;
      s += v;
      if (r == q) c += v;
    }
  double pt = 0, pp = 0, tt = 0;
  for (size_t k = 0; k < L; ++k) { pt += pK[k] * tK[k]; pp += pK[k] * pK[k]; tt += tK[k] * tK[k]; }
  const double num = c * s - pt;
  const double den = std::sqrt((s * s - pp) * (s * s - tt));
  return den > 0 ? num / den : 0.0;
}

std::vector<ClassStats> perClassStats(const std::vector<std::string>& yTrue,
                                      const std::vector<std::string>& yPred) {
  const size_t n = yTrue.size();
  std::set<std::string> classes(yTrue.begin(), yTrue.end());   // sorted, as np.unique
  std::vector<ClassStats> out;
  out.reserve(classes.size());
  for (const auto& c : classes) {
    uint32_t tp = 0, fp = 0, fn = 0;
    for (size_t i = 0; i < n; ++i) {
      const bool t = yTrue[i] == c, p = yPred[i] == c;
      if (t && p) ++tp;
      else if (!t && p) ++fp;
      else if (t && !p) ++fn;
    }
    const double tn = double(n) - double(tp) - double(fp) - double(fn);
    ClassStats s;
    s.group = c;
    s.nTrue = tp + fn;
    s.recall      = (tp + fn) ? double(tp) / double(tp + fn) : NaN;
    s.precision   = (tp + fp) ? double(tp) / double(tp + fp) : NaN;
    s.specificity = (tn + fp) > 0 ? tn / (tn + double(fp)) : NaN;
    s.npv         = (tn + fn) > 0 ? tn / (tn + double(fn)) : NaN;
    s.f1 = (!std::isnan(s.precision) && !std::isnan(s.recall) && s.precision + s.recall > 0)
               ? 2 * s.precision * s.recall / (s.precision + s.recall)
               : NaN;
    out.push_back(s);
  }
  return out;
}

std::vector<FoldLevel> runFold(
    uint32_t boot, const AlleleTable& ref, const Split& split,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder, const CentroidLookup& centroids,
    const CvPars& pars) {
  std::vector<FoldLevel> out;
  if (split.nTest() == 0 || split.nTrain() == 0) return out;

  // restrict_panel, per fold: both halves come from the same table, but a locus may be
  // absent from one of them, and that changes `coverage` and so the intersect panel
  std::vector<char> inTrainLocus(ref.nLoci(), 0), inTestLocus(ref.nLoci(), 0);
  for (const auto& o : ref.obs) {
    if (split.inTrain[o.samp]) inTrainLocus[o.locus] = 1;
    if (split.inTest[o.samp]) inTestLocus[o.locus] = 1;
  }
  std::vector<char> locusMask(ref.nLoci(), 0);
  bool anyLocus = false;
  for (uint32_t l = 0; l < ref.nLoci(); ++l)
    if (inTrainLocus[l] && inTestLocus[l]) { locusMask[l] = 1; anyLocus = true; }
  if (!anyLocus) return out;

  for (const auto& level : pars.assign.levels) {
    auto labelOf = labelRefSamples(ref, countryOfSample, geo, level);
    // the geographic truth, kept before any binning relabels it
    const auto truthOf = labelOf;

    // year binning is planned from the TRAINING half only; planning it from the whole
    // reference would let the held-out samples shape the populations they are scored
    // against, which is the leak cross-validation exists to avoid
    std::map<std::string, std::string> parentOf;
    if (pars.assign.yearBins && !pars.yearOfSample.empty()) {
      auto trainLabel = labelOf;
      for (size_t s = 0; s < trainLabel.size(); ++s)
        if (!split.inTrain[s]) trainLabel[s].clear();
      const std::map<std::string, BinPlan>* plans = nullptr;
      if (pars.assign.yearBinPlans) {
        auto it = pars.assign.yearBinPlans->find(level);
        if (it != pars.assign.yearBinPlans->end()) plans = &it->second;
      }
      std::map<std::string, BinPlan> made;
      if (!plans) {
        YearBinPars yp = pars.assign.yearBin;
        yp.nJobs = 1;                    // the fold itself is already on a thread
        made = planYearBins(ref, trainLabel, pars.yearOfSample, yp);
        plans = &made;
      }
      std::map<std::pair<std::string, int32_t>, std::string> lookup;
      for (const auto& kv : *plans)
        for (const auto& m : kv.second.mapping()) lookup[{kv.first, m.first}] = m.second;
      for (size_t s = 0; s < labelOf.size(); ++s) {
        if (labelOf[s].empty()) continue;
        const std::string unit = labelOf[s];
        if (pars.yearOfSample[s] != INT32_MIN) {
          auto it = lookup.find({unit, pars.yearOfSample[s]});
          if (it != lookup.end()) labelOf[s] = it->second;
        }
        parentOf[labelOf[s]] = unit;
      }
    }

    // candidates come from the TRAINING half only
    std::map<std::string, std::vector<char>> seen;
    for (const auto& o : ref.obs) {
      if (!split.inTrain[o.samp] || !locusMask[o.locus]) continue;
      const auto& lab = labelOf[o.samp];
      if (lab.empty()) continue;
      auto it = seen.find(lab);
      if (it == seen.end())
        it = seen.emplace(lab, std::vector<char>(ref.nSamples(), 0)).first;
      it->second[o.samp] = 1;
    }
    std::vector<std::string> candidates;
    for (const auto& kv : seen) {
      uint32_t n = 0;
      for (char c : kv.second) n += c ? 1 : 0;
      if (n >= pars.assign.minSamplesPerPop) candidates.push_back(kv.first);
    }
    std::sort(candidates.begin(), candidates.end());
    if (candidates.size() < pars.assign.minCandidatePops) continue;

    const auto counts = countsFor(ref, labelOf, candidates, level, &split.inTrain, &locusMask);
    if (counts.targetName.empty()) continue;
    const auto levelCoords = levelCentroids(countryOrder, geo, centroids, level);
    const auto coords = popCoords(counts.popName, levelCoords, &parentOf);
    GeoRefModel model = estimateFreqs(counts, coords, pars.assign.freq);

    // the held-out half, keyed to the model by locus name and allele sequence -- but
    // resolved through an index map rather than parallel string vectors, which is what
    // keeps a fold's cost in megabytes rather than a gigabyte
    std::vector<SampleScore> scores;
    try {
      const auto ts = resolveTestSetFromTable(model, ref, &split.inTest, &locusMask);
      if (ts.obs.empty()) continue;
      scores = scoreSamples(model, ts, pars.assign.score);
    } catch (const std::exception&) {
      continue;   // a fold that cannot be scored is skipped, as Python skips it
    }

    // true label, prediction, and whether the true group was ever a candidate.
    // Under rollUpToParent both sides are plain units, so a binned model is compared on
    // the question it is meant to answer rather than scored as unevaluable.
    const bool rollUp = pars.binTruth == BinTruth::rollUpToParent && !parentOf.empty();
    auto toCompare = [&](const std::string& pop) {
      if (!rollUp) return pop;
      auto it = parentOf.find(pop);
      return it == parentOf.end() ? pop : it->second;
    };
    std::unordered_set<std::string> candSet;
    for (const auto& p : model.popName) candSet.insert(toCompare(p));
    std::vector<std::string> yTrue, yPred;
    std::map<std::string, std::pair<uint32_t, uint32_t>> availTally;   // evaluable, total
    std::vector<std::pair<std::string, std::string>> all;
    for (const auto& sc : scores) {
      const std::string& truth = truthOf[sc.samp];
      if (truth.empty()) continue;                       // dropna on the true label
      const std::string pred = toCompare(model.popName[sc.ranked.front()]);
      const bool evaluable = candSet.count(truth) > 0;
      auto& t = availTally[truth];
      t.second += 1;
      if (evaluable) t.first += 1;
      if (pars.excludeUnevaluable && !evaluable) continue;
      yTrue.push_back(truth);
      yPred.push_back(pred);
    }
    if (yTrue.empty()) continue;

    FoldLevel fl;
    fl.boot = boot;
    fl.level = level;
    fl.nTest = uint32_t(yTrue.size());
    uint32_t right = 0;
    for (size_t i = 0; i < yTrue.size(); ++i) if (yTrue[i] == yPred[i]) ++right;
    fl.accuracy = double(right) / double(yTrue.size());
    fl.perGroup = perClassStats(yTrue, yPred);
    std::vector<double> recalls;
    recalls.reserve(fl.perGroup.size());
    for (const auto& s : fl.perGroup) recalls.push_back(s.recall);
    fl.balancedAccuracy = nanMean(recalls);
    fl.nZeroRecall = uint32_t(std::count(recalls.begin(), recalls.end(), 0.0));
    fl.nGroups = uint32_t(fl.perGroup.size());
    fl.mcc = multiclassMcc(yTrue, yPred);
    for (const auto& kv : availTally)
      fl.trueAvail[kv.first] = double(kv.second.first) / double(kv.second.second);
    for (size_t i = 0; i < yTrue.size(); ++i)
      if (yTrue[i] != yPred[i]) ++fl.confusion[{yTrue[i], yPred[i]}];
    out.push_back(std::move(fl));
  }
  return out;
}

CvResult crossValidate(
    const AlleleTable& ref,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder, const CentroidLookup& centroids,
    const std::unordered_map<std::string, std::string>& clusterOfSample,
    const CvPars& pars) {
  CvResult res;

  std::vector<std::string> groupOf(ref.nSamples()), clusterOf;
  for (size_t s = 0; s < ref.nSamples(); ++s) {
    auto it = countryOfSample.find(ref.sampleName[s]);
    if (it != countryOfSample.end()) groupOf[s] = it->second;
  }
  if (!clusterOfSample.empty()) {
    clusterOf.assign(ref.nSamples(), "");
    for (size_t s = 0; s < ref.nSamples(); ++s) {
      auto it = clusterOfSample.find(ref.sampleName[s]);
      if (it != clusterOfSample.end()) clusterOf[s] = it->second;
    }
    // a group with one collection cannot be split by collection, so it falls back to a
    // random split and its recall stays optimistic -- say so rather than hide it
    std::map<std::string, std::set<std::string>> clustOfGroup;
    for (size_t s = 0; s < ref.nSamples(); ++s)
      if (!groupOf[s].empty() && !clusterOf[s].empty())
        clustOfGroup[groupOf[s]].insert(clusterOf[s]);
    uint32_t thin = 0;
    for (const auto& kv : clustOfGroup) if (kv.second.size() < 2) ++thin;
    if (thin)
      res.warnings.push_back(
          std::to_string(thin) +
          " population(s) have fewer than two collection values and cannot be split by "
          "collection; they fall back to a random split and their recall stays optimistic");
  }

  // build every split up front: deterministic regardless of how the folds are scheduled
  std::vector<Split> splits;
  if (!pars.suppliedSplits.empty()) {
    std::unordered_map<std::string, uint32_t> idOf;
    for (uint32_t s = 0; s < ref.nSamples(); ++s) idOf.emplace(ref.sampleName[s], s);
    for (const auto& names : pars.suppliedSplits) {
      Split sp;
      sp.inTest.assign(ref.nSamples(), 0);
      sp.inTrain.assign(ref.nSamples(), 0);
      for (const auto& nm : names) {
        auto it = idOf.find(nm);
        if (it != idOf.end()) sp.inTest[it->second] = 1;
      }
      for (uint32_t s = 0; s < ref.nSamples(); ++s)
        if (!sp.inTest[s] && !groupOf[s].empty()) sp.inTrain[s] = 1;
      splits.push_back(std::move(sp));
    }
  } else {
    for (uint32_t b = 0; b < pars.nBoot; ++b) {
      std::mt19937_64 rng(pars.seed + b);
      splits.push_back(stratifiedSplit(groupOf, clusterOf, pars.propTest, rng));
    }
  }

  // one shared read-only reference, masks per fold: no copying, so threads are free
  std::vector<std::vector<FoldLevel>> perFold(splits.size());
  const uint32_t nThreads = std::max(1u, std::min<uint32_t>(
      pars.nJobs ? pars.nJobs : std::thread::hardware_concurrency(),
      uint32_t(splits.size())));
  if (nThreads <= 1) {
    for (size_t b = 0; b < splits.size(); ++b)
      perFold[b] = runFold(uint32_t(b), ref, splits[b], countryOfSample, geo, countryOrder,
                           centroids, pars);
  } else {
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (uint32_t t = 0; t < nThreads; ++t)
      pool.emplace_back([&] {
        for (size_t b = next++; b < splits.size(); b = next++)
          perFold[b] = runFold(uint32_t(b), ref, splits[b], countryOfSample, geo,
                               countryOrder, centroids, pars);
      });
    for (auto& th : pool) th.join();
  }
  for (size_t b = 0; b < perFold.size(); ++b) {
    if (perFold[b].empty()) ++res.foldsSkipped;
    else ++res.foldsRun;
    for (auto& fl : perFold[b]) res.folds.push_back(std::move(fl));
  }
  if (res.folds.empty()) {
    res.warnings.push_back("no split produced results; the reference may be too small to split");
    return res;
  }

  // ---- per level
  {
    std::map<std::string, std::vector<const FoldLevel*>> byLevel;
    for (const auto& fl : res.folds) byLevel[fl.level].push_back(&fl);
    for (const auto& kv : byLevel) {
      std::vector<double> acc, bal, mcc, nzr, ngr, nte;
      for (const auto* fl : kv.second) {
        acc.push_back(fl->accuracy);
        bal.push_back(fl->balancedAccuracy);
        mcc.push_back(fl->mcc);
        nzr.push_back(double(fl->nZeroRecall));
        ngr.push_back(double(fl->nGroups));
        nte.push_back(double(fl->nTest));
      }
      LevelSummary ls;
      ls.level = kv.first;
      ls.meanAccuracy = nanMean(acc);           ls.sdAccuracy = sampleSd(acc);
      ls.meanBalancedAccuracy = nanMean(bal);   ls.sdBalancedAccuracy = sampleSd(bal);
      ls.meanMcc = nanMean(mcc);                ls.sdMcc = sampleSd(mcc);
      ls.meanNZeroRecall = nanMean(nzr);
      ls.meanNGroups = nanMean(ngr);
      ls.meanNTest = nanMean(nte);
      ls.nBoot = uint32_t(kv.second.size());
      res.perLevel.push_back(std::move(ls));
    }
    std::stable_sort(res.perLevel.begin(), res.perLevel.end(),
                     [](const LevelSummary& a, const LevelSummary& b) {
                       return levelRank(a.level) < levelRank(b.level);
                     });
  }

  // ---- per group. total_n_samples counts the WHOLE labelled reference, not the fold,
  // so a reader can see a low recall against how much data the group actually has.
  std::map<std::pair<std::string, std::string>, uint32_t> totalN;
  for (const auto& level : pars.assign.levels) {
    const auto labelOf = labelRefSamples(ref, countryOfSample, geo, level);
    for (size_t s = 0; s < ref.nSamples(); ++s)
      if (!labelOf[s].empty()) ++totalN[{level, labelOf[s]}];
  }
  {
    std::map<std::pair<std::string, std::string>, std::vector<const ClassStats*>> byGroup;
    std::map<std::pair<std::string, std::string>, std::vector<double>> avail;
    for (const auto& fl : res.folds)
      for (const auto& cs : fl.perGroup) {
        byGroup[{fl.level, cs.group}].push_back(&cs);
        auto it = fl.trueAvail.find(cs.group);
        avail[{fl.level, cs.group}].push_back(it == fl.trueAvail.end() ? NaN : it->second);
      }
    for (const auto& kv : byGroup) {
      std::vector<double> rec, prec, f1, spec, npv, nte;
      for (const auto* cs : kv.second) {
        rec.push_back(cs->recall);
        prec.push_back(cs->precision);
        f1.push_back(cs->f1);
        spec.push_back(cs->specificity);
        npv.push_back(cs->npv);
        nte.push_back(double(cs->nTrue));
      }
      GroupSummary gs;
      gs.level = kv.first.first;
      gs.group = kv.first.second;
      gs.meanRecall = nanMean(rec);     gs.sdRecall = sampleSd(rec);
      gs.meanPrecision = nanMean(prec);
      gs.meanF1 = nanMean(f1);
      gs.meanSpecificity = nanMean(spec);
      gs.meanNpv = nanMean(npv);
      gs.meanNTest = nanMean(nte);
      gs.meanTrueAvail = nanMean(avail[kv.first]);
      gs.nBoot = uint32_t(kv.second.size());
      auto tn = totalN.find(kv.first);
      gs.totalNSamples = tn == totalN.end() ? 0 : tn->second;
      res.perGroup.push_back(std::move(gs));
    }
    std::stable_sort(res.perGroup.begin(), res.perGroup.end(),
                     [](const GroupSummary& a, const GroupSummary& b) {
                       const size_t la = levelRank(a.level), lb = levelRank(b.level);
                       if (la != lb) return la < lb;
                       return a.meanRecall > b.meanRecall;      // descending
                     });
  }

  // ---- misassignment, top 3 per (level, true group)
  {
    std::map<std::tuple<std::string, std::string, std::string>, uint32_t> agg;
    for (const auto& fl : res.folds)
      for (const auto& kv : fl.confusion)
        agg[{fl.level, kv.first.first, kv.first.second}] += kv.second;
    std::map<std::pair<std::string, std::string>, uint32_t> evaluable;
    for (const auto& fl : res.folds)
      for (const auto& cs : fl.perGroup) evaluable[{fl.level, cs.group}] += cs.nTrue;

    std::vector<MisRow> rows;
    for (const auto& kv : agg) {
      MisRow m;
      m.level = std::get<0>(kv.first);
      m.trueGroup = std::get<1>(kv.first);
      m.assignedTo = std::get<2>(kv.first);
      m.nMisassigned = kv.second;
      auto it = evaluable.find({m.level, m.trueGroup});
      m.fracOfTrueGroup = it == evaluable.end() || it->second == 0
                              ? NaN
                              : double(m.nMisassigned) / double(it->second);
      rows.push_back(std::move(m));
    }
    std::stable_sort(rows.begin(), rows.end(), [](const MisRow& a, const MisRow& b) {
      const size_t la = levelRank(a.level), lb = levelRank(b.level);
      if (la != lb) return la < lb;
      if (a.trueGroup != b.trueGroup) return a.trueGroup < b.trueGroup;
      return a.nMisassigned > b.nMisassigned;
    });
    std::map<std::pair<std::string, std::string>, uint32_t> rank;
    for (auto& m : rows) {
      m.rank = ++rank[{m.level, m.trueGroup}];
      if (m.rank <= 3) res.mis.push_back(m);
    }
  }
  return res;
}

}  // namespace geoassign
}  // namespace njhseq
