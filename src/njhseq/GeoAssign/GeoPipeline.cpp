#include "njhseq/GeoAssign/GeoPipeline.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>

namespace njhseq {
namespace geoassign {

const LevelResult* AssignResult::find(const std::string& level) const {
  for (const auto& l : levels) if (l.level == level) return &l;
  return nullptr;
}

namespace {

/**@brief log(sum(exp(v))), with the max pulled out so exp() cannot overflow
 *
 * An empty run has no mass at all, which is -inf rather than 0: a group nothing belongs
 * to must not come out as the likeliest.
 */
double logSumExp(const std::vector<double>& v) {
  if (v.empty()) return -std::numeric_limits<double>::infinity();
  double mx = -std::numeric_limits<double>::infinity();
  for (const auto x : v) mx = std::max(mx, x);
  if (!std::isfinite(mx)) return mx;
  double sum = 0.0;
  for (const auto x : v) sum += std::exp(x - mx);
  return mx + std::log(sum);
}

/**@brief base-level label -> coarse-level label, composed through the country table
 *
 * `geo` only ever states country -> label, so any relation between two non-country
 * levels has to be read off the countries they share. A hierarchy where one base label
 * sits under two different coarse labels is not a hierarchy, and picking either one
 * would make every call at the coarse level wrong in a way the output could not show,
 * so this refuses instead.
 */
std::unordered_map<std::string, std::string> levelParentMap(
    const std::string& baseLevel, const std::string& level,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder) {
  std::unordered_map<std::string, std::string> out;
  for (const auto& country : countryOrder) {
    auto git = geo.find(country);
    if (git == geo.end()) continue;
    std::string from = country;
    if (baseLevel != "country") {
      auto bit = git->second.find(baseLevel);
      if (bit == git->second.end() || bit->second.empty()) continue;
      from = bit->second;
    }
    std::string to;
    if (level == "country") to = country;
    else {
      auto lit = git->second.find(level);
      if (lit == git->second.end() || lit->second.empty()) continue;
      to = lit->second;
    }
    auto have = out.find(from);
    if (have == out.end()) out.emplace(from, to);
    else if (have->second != to)
      throw std::runtime_error(
          "cannot roll '" + baseLevel + "' up to '" + level + "': '" + from +
          "' is under both '" + have->second + "' and '" + to +
          "' in the geo metadata, so the two levels are not nested");
  }
  return out;
}

}  // namespace

LevelResult rollUpLevel(const LevelResult& base, const std::string& newLevel,
                        const std::unordered_map<std::string, std::string>& groupOf,
                        const std::unordered_map<std::string, Coord>& groupCoords) {
  LevelResult out;
  out.level = newLevel;
  out.rolledFrom = base.level;
  if (!base.skipped.empty()) {
    out.skipped = "the level it rolls up from was skipped -- " + base.skipped;
    return out;
  }

  // group index per base population, assigned in first-appearance order of the base's
  // own population order, then sorted, so the output order does not depend on the hash
  std::vector<std::string> groupName;
  {
    std::set<std::string> names;
    for (const auto& pop : base.model.popName) {
      auto it = groupOf.find(pop);
      if (it == groupOf.end() || it->second.empty()) {
        names.insert(pop);
        out.ungrouped.push_back(pop);
      } else {
        names.insert(it->second);
      }
    }
    groupName.assign(names.begin(), names.end());
  }
  std::unordered_map<std::string, size_t> groupIdx;
  for (size_t g = 0; g < groupName.size(); ++g) groupIdx.emplace(groupName[g], g);
  std::vector<size_t> groupOfPop(base.model.nPops());
  for (size_t p = 0; p < base.model.nPops(); ++p) {
    auto it = groupOf.find(base.model.popName[p]);
    const std::string& g = (it == groupOf.end() || it->second.empty())
                               ? base.model.popName[p] : it->second;
    groupOfPop[p] = groupIdx.at(g);
  }

  out.model.level = newLevel;
  out.model.popName = groupName;
  // the loci are the base's: a rolled level scores on exactly what the fitted one did,
  // and nLoci is read off this. The frequency tables are deliberately not carried over,
  // because there is no rolled-up frequency -- the posterior is the whole result.
  out.model.targetName = base.model.targetName;

  const size_t G = groupName.size();
  out.popN.assign(G, 0u);
  for (size_t p = 0; p < base.model.nPops(); ++p)
    if (p < base.popN.size()) out.popN[groupOfPop[p]] += base.popN[p];
  out.scores.reserve(base.scores.size());
  std::vector<std::string> ls, lp;
  std::vector<double> lw;
  std::unordered_map<std::string, std::string> topCall;
  for (const auto& sc : base.scores) {
    SampleScore g;
    g.samp = sc.samp;
    g.sampleName = sc.sampleName;
    g.nLoci = sc.nLoci;
    g.nRows = sc.nRows;
    g.nNovel = sc.nNovel;
    g.posterior.assign(G, 0.0);
    std::vector<std::vector<double>> members(G);
    for (size_t p = 0; p < base.model.nPops(); ++p) {
      const size_t gi = groupOfPop[p];
      g.posterior[gi] += sc.posterior[p];
      members[gi].push_back(sc.loglik[p]);
    }
    g.loglik.assign(G, -std::numeric_limits<double>::infinity());
    for (size_t gi = 0; gi < G; ++gi) g.loglik[gi] = logSumExp(members[gi]);

    g.ranked.resize(G);
    std::iota(g.ranked.begin(), g.ranked.end(), 0u);
    // by log-likelihood and stably, matching scoreSamples: the posterior may carry a
    // non-uniform prior, and the base level does not rank on it either
    std::stable_sort(g.ranked.begin(), g.ranked.end(),
                     [&](uint32_t x, uint32_t y) { return g.loglik[x] > g.loglik[y]; });

    topCall.emplace(g.sampleName, groupName[g.ranked.front()]);
    for (size_t gi = 0; gi < G; ++gi) {
      ls.push_back(g.sampleName);
      lp.push_back(groupName[gi]);
      lw.push_back(g.posterior[gi]);
    }
    out.scores.push_back(std::move(g));
  }
  out.locations = posteriorLocation(ls, lp, lw, topCall, groupCoords);
  return out;
}

std::vector<std::string> labelRefSamples(
    const AlleleTable& ref,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::string& level) {
  std::vector<std::string> out(ref.nSamples());
  for (size_t s = 0; s < ref.nSamples(); ++s) {
    auto cit = countryOfSample.find(ref.sampleName[s]);
    if (cit == countryOfSample.end() || cit->second.empty()) continue;
    if (level == "country") { out[s] = cit->second; continue; }
    auto git = geo.find(cit->second);
    if (git == geo.end()) continue;
    auto lit = git->second.find(level);
    if (lit == git->second.end() || lit->second.empty()) continue;
    out[s] = lit->second;
  }
  return out;
}

LevelCounts countsFor(const AlleleTable& ref, const std::vector<std::string>& labelOf,
                      const std::vector<std::string>& candidates,
                      const std::string& level, const std::vector<char>* sampleMask,
                      const std::vector<char>* locusMask) {
  std::unordered_map<std::string, uint32_t> popId;
  for (size_t i = 0; i < candidates.size(); ++i) popId.emplace(candidates[i], uint32_t(i));
  const size_t P = candidates.size();

  // weight per (population, locus, allele), then drop what nothing observed
  std::unordered_map<uint64_t, double> w;
  std::vector<char> locusUsed(ref.nLoci(), 0);
  for (const auto& o : ref.obs) {
    if (sampleMask && !(*sampleMask)[o.samp]) continue;
    if (locusMask && !(*locusMask)[o.locus]) continue;
    auto it = popId.find(labelOf[o.samp]);
    if (it == popId.end()) continue;
    w[(uint64_t(it->second) << 40) | (uint64_t(o.locus) << 24) | uint64_t(o.allele)] += o.wsaf;
    locusUsed[o.locus] = 1;
  }

  // invert the weight map once: which alleles does any candidate carry at each locus.
  // Scanning every allele at every locus instead would be nLoci * nAlleles * nPops
  // lookups -- 329 million on the full reference -- for the same answer.
  std::vector<std::vector<uint32_t>> have(ref.nLoci());
  for (const auto& kv : w) {
    if (kv.second <= 0.0) continue;
    have[(kv.first >> 24) & 0xFFFF].push_back(uint32_t(kv.first & 0xFFFFFF));
  }

  LevelCounts lc;
  lc.level = level;
  lc.popName = candidates;
  for (uint32_t l = 0; l < ref.nLoci(); ++l) {
    if (!locusUsed[l] || have[l].empty()) continue;
    auto& as = have[l];
    std::sort(as.begin(), as.end());
    as.erase(std::unique(as.begin(), as.end()), as.end());
    // sorted by SEQUENCE, which is the order the Python model's allele list has
    std::sort(as.begin(), as.end(), [&](uint32_t x, uint32_t y) {
      return ref.alleleSeq[x] < ref.alleleSeq[y];
    });

    lc.targetName.push_back(ref.locusName[l]);
    std::vector<std::string> seqs;
    seqs.reserve(as.size());
    for (uint32_t a : as) seqs.push_back(ref.alleleSeq[a]);
    std::vector<double> m(P * as.size(), 0.0);
    for (uint32_t p = 0; p < P; ++p)
      for (size_t ai = 0; ai < as.size(); ++ai) {
        auto it = w.find((uint64_t(p) << 40) | (uint64_t(l) << 24) | uint64_t(as[ai]));
        if (it != w.end()) m[p * as.size() + ai] = it->second;
      }
    lc.alleleSeq.push_back(std::move(seqs));
    lc.count.push_back(std::move(m));
  }
  return lc;
}

TestSet resolveTestSetFromTable(const GeoRefModel& model, const AlleleTable& t,
                                const std::vector<char>* sampleMask,
                                const std::vector<char>* locusMask) {
  std::unordered_map<std::string, uint32_t> locusId;
  for (size_t i = 0; i < model.targetName.size(); ++i)
    locusId.emplace(model.targetName[i], uint32_t(i));
  std::vector<std::unordered_map<std::string, uint32_t>> alleleId(model.nLoci());
  for (size_t i = 0; i < model.nLoci(); ++i)
    for (size_t a = 0; a < model.alleleSeq[i].size(); ++a)
      alleleId[i].emplace(model.alleleSeq[i][a], uint32_t(a));

  // the table's indices mapped onto the model's, once
  constexpr uint32_t NO_LOCUS = UINT32_MAX;
  std::vector<uint32_t> locusTo(t.nLoci(), NO_LOCUS);
  for (uint32_t l = 0; l < t.nLoci(); ++l) {
    auto it = locusId.find(t.locusName[l]);
    if (it != locusId.end()) locusTo[l] = it->second;
  }
  std::vector<uint32_t> alleleTo(t.alleleSeq.size(), TestObs::NOVEL);

  TestSet ts;
  ts.sampleName = t.sampleName;
  std::vector<char> seenMissing(t.nLoci(), 0);
  std::vector<char> mapped(t.alleleSeq.size(), 0);
  for (const auto& o : t.obs) {
    if (sampleMask && !(*sampleMask)[o.samp]) continue;
    if (locusMask && !(*locusMask)[o.locus]) continue;
    const uint32_t ml = locusTo[o.locus];
    if (ml == NO_LOCUS) {
      if (!seenMissing[o.locus]) {
        seenMissing[o.locus] = 1;
        ts.unmatchedLocus.push_back(t.locusName[o.locus]);
      }
      ++ts.obsInUnmatchedLocus;
      continue;
    }
    if (!mapped[o.allele]) {
      mapped[o.allele] = 1;
      auto it = alleleId[ml].find(t.alleleSeq[o.allele]);
      alleleTo[o.allele] = it == alleleId[ml].end() ? TestObs::NOVEL : it->second;
    }
    const uint32_t a = alleleTo[o.allele];
    if (a == TestObs::NOVEL) ++ts.obsNovelAllele; else ++ts.obsMatched;
    ts.obs.push_back(TestObs{o.samp, ml, a, o.wsaf});
  }
  std::sort(ts.unmatchedLocus.begin(), ts.unmatchedLocus.end());
  return ts;
}

AssignResult assign(
    AlleleTable ref, AlleleTable test,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder,
    const CentroidLookup& centroids, const AssignPars& pars,
    const std::vector<int32_t>& yearOfRefSample) {
  if (ref.hasReads)  prepare(ref, pars.minReads, pars.minWsaf, pars.dropLoci);
  if (test.hasReads) prepare(test, pars.minReads, pars.minWsaf, pars.dropLoci);

  AssignResult out;
  // trim detection runs BEFORE the panel is cut to shared loci, because a trim can
  // change which alleles match but never which loci do, and the report should describe
  // the panels as supplied
  if (pars.detectTrimming || pars.checkOverlap)
    out.match = matchPanels(ref, test, pars.trim, pars.minReads, pars.minWsaf);
  if (out.match.refuse) throw std::runtime_error(out.match.refusal);

  restrictPanel(ref, test, pars.keepLoci);

  // with rollUp on, exactly one model is fitted -- the first level, which AssignPars
  // documents as the finest -- and every other level is a marginalisation of it
  const std::string baseLevel = pars.levels.empty() ? std::string() : pars.levels.front();
  const bool rollUp = pars.rollUp && pars.levels.size() > 1;

  for (const auto& level : pars.levels) {
    if (rollUp && level != baseLevel) continue;
    LevelResult lr;
    lr.level = level;

    auto labelOf = labelRefSamples(ref, countryOfSample, geo, level);
    bool anyLabel = false;
    for (const auto& l : labelOf) if (!l.empty()) { anyLabel = true; break; }
    if (!anyLabel) {
      lr.skipped = "no reference sample carries a '" + level + "' label";
      out.levels.push_back(std::move(lr));
      continue;
    }

    // year binning, if asked for: this replaces the population labels, so it must run
    // before candidates are chosen and before any coordinate is looked up
    if (pars.yearBins && !yearOfRefSample.empty()) {
      const std::map<std::string, BinPlan>* plans = nullptr;
      if (pars.yearBinPlans) {
        auto it = pars.yearBinPlans->find(level);
        if (it != pars.yearBinPlans->end()) plans = &it->second;
      }
      auto back = applyYearBinsToLabels(ref, labelOf, yearOfRefSample, level, plans,
                                        pars.yearBin, pars.keepUndatedRefSamples);
      if (!back.empty()) out.parentOf[level] = std::move(back);
    }

    // a population is a candidate on its SAMPLE count, not its observation count
    std::unordered_map<std::string, std::vector<char>> seen;
    for (const auto& o : ref.obs) {
      const auto& lab = labelOf[o.samp];
      if (lab.empty()) continue;
      auto it = seen.find(lab);
      if (it == seen.end()) it = seen.emplace(lab, std::vector<char>(ref.nSamples(), 0)).first;
      it->second[o.samp] = 1;
    }
    std::vector<std::string> candidates;
    std::unordered_map<std::string, uint32_t> nOf;
    for (const auto& kv : seen) {
      uint32_t n = 0;
      for (char c : kv.second) n += c ? 1 : 0;
      nOf.emplace(kv.first, n);
      if (n >= pars.minSamplesPerPop) candidates.push_back(kv.first);
      else { lr.droppedPops.push_back(kv.first); lr.droppedPopN.push_back(n); }
    }
    std::sort(candidates.begin(), candidates.end());   // sorted(unique), as the model wants
    {  // report the dropped ones in a stable order too
      std::vector<size_t> idx(lr.droppedPops.size());
      for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
      std::sort(idx.begin(), idx.end(),
                [&](size_t x, size_t y) { return lr.droppedPops[x] < lr.droppedPops[y]; });
      std::vector<std::string> dp;
      std::vector<uint32_t> dn;
      for (size_t i : idx) { dp.push_back(lr.droppedPops[i]); dn.push_back(lr.droppedPopN[i]); }
      lr.droppedPops = std::move(dp);
      lr.droppedPopN = std::move(dn);
    }
    if (candidates.size() < pars.minCandidatePops) {
      lr.skipped = "fewer than " + std::to_string(pars.minCandidatePops) +
                   " candidate populations";
      out.levels.push_back(std::move(lr));
      continue;
    }

    const auto counts = countsFor(ref, labelOf, candidates, level);
    const auto levelCoords = levelCentroids(countryOrder, geo, centroids, level);
    const auto pit = out.parentOf.find(level);
    const auto coords = popCoords(counts.popName, levelCoords,
                                  pit == out.parentOf.end() ? nullptr : &pit->second);

    lr.model = estimateFreqs(counts, coords, pars.freq);
    lr.popN.reserve(lr.model.nPops());
    for (const auto& pop : lr.model.popName) {
      const auto it = nOf.find(pop);
      lr.popN.push_back(it == nOf.end() ? 0u : it->second);
    }

    // the test set is keyed to the model by locus name and allele sequence; a test PMO
    // and a test table number their own targets and alleles independently of each other
    // and of the reference, so an index would be meaningless
    std::vector<std::string> locusOf, seqOf;
    std::vector<uint32_t> sampOf;
    std::vector<double> wsafOf;
    locusOf.reserve(test.obs.size());
    for (const auto& o : test.obs) {
      locusOf.push_back(test.locusName[o.locus]);
      seqOf.push_back(test.seqOf(o));
      sampOf.push_back(o.samp);
      wsafOf.push_back(o.wsaf);
    }
    const auto ts = resolveTestSet(lr.model, test.sampleName, locusOf, seqOf, sampOf, wsafOf);
    lr.scores = scoreSamples(lr.model, ts, pars.score);

    std::vector<std::string> ls, lp;
    std::vector<double> lw;
    std::unordered_map<std::string, std::string> topCall;
    for (const auto& sc : lr.scores) {
      topCall.emplace(ts.sampleName[sc.samp], lr.model.popName[sc.ranked.front()]);
      for (size_t p = 0; p < lr.model.nPops(); ++p) {
        ls.push_back(ts.sampleName[sc.samp]);
        lp.push_back(lr.model.popName[p]);
        lw.push_back(sc.posterior[p]);
      }
    }
    lr.locations = posteriorLocation(ls, lp, lw, topCall, coords);

    // the scores carry test-set sample ids; rewrite them to names so a caller holding
    // only the LevelResult can still say which sample is which
    for (auto& sc : lr.scores) sc.sampleName = ts.sampleName[sc.samp];
    out.levels.push_back(std::move(lr));
  }

  if (rollUp) {
    const LevelResult* base = out.find(baseLevel);
    if (nullptr == base)
      throw std::runtime_error("rollUp: the base level '" + baseLevel +
                               "' produced no result to roll up from");
    // year binning renamed the base's populations to place-and-year bins, so the chain
    // to a coarse label runs bin -> unit -> label; without binning the first step is
    // the identity
    const auto bit = out.parentOf.find(baseLevel);
    const std::map<std::string, std::string>* binParent =
        bit == out.parentOf.end() ? nullptr : &bit->second;
    std::vector<LevelResult> rolled;

    // Year binning leaves the fitted level holding populations like "Honduras_2017-2023",
    // which is not a country, so reporting it under the name "country" is already wrong.
    // Name it for what it is and roll the bins back to the plain unit, which also undoes
    // the one real cost of binning: the posterior was spread over every era of every
    // place, so the unit's own call came out far weaker than it does unbinned.
    if (nullptr != binParent && !binParent->empty()) {
      LevelResult* fitted = nullptr;
      for (auto& l : out.levels) if (l.level == baseLevel) fitted = &l;
      if (nullptr != fitted) {
        std::unordered_map<std::string, std::string> toUnit;
        for (const auto& kv : *binParent) toUnit.emplace(kv.first, kv.second);
        const auto unitCoords = levelCentroids(countryOrder, geo, centroids, baseLevel);
        // rename first, so every rolled level reports the name the fitted level will
        // carry in the output rather than the one it had while being read
        const std::string binnedName = baseLevel + "_year";
        fitted->level = binnedName;
        fitted->model.level = binnedName;
        auto node = out.parentOf.extract(baseLevel);
        if (!node.empty()) { node.key() = binnedName; out.parentOf.insert(std::move(node)); }
        rolled.push_back(rollUpLevel(*fitted, baseLevel, toUnit, unitCoords));
      }
    }
    for (const auto& level : pars.levels) {
      if (level == baseLevel) continue;
      const auto unitToLevel = levelParentMap(baseLevel, level, geo, countryOrder);
      std::unordered_map<std::string, std::string> groupOf;
      for (const auto& pop : base->model.popName) {
        std::string unit = pop;
        if (nullptr != binParent) {
          auto pit = binParent->find(pop);
          if (pit != binParent->end()) unit = pit->second;
        }
        auto lit = unitToLevel.find(unit);
        if (lit != unitToLevel.end()) groupOf.emplace(pop, lit->second);
      }
      const auto levelCoords = levelCentroids(countryOrder, geo, centroids, level);
      rolled.push_back(rollUpLevel(*base, level, groupOf, levelCoords));
    }
    for (auto& r : rolled) out.levels.push_back(std::move(r));
  }

  bool any = false;
  for (const auto& l : out.levels) if (l.skipped.empty()) any = true;
  if (!any) throw std::runtime_error("no geographic level produced results");
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
