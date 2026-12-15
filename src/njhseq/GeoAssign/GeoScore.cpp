#include "njhseq/GeoAssign/GeoScore.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace njhseq {
namespace geoassign {

LocusMode locusModeFromName(const std::string& name) {
  if (name == "intersect") return LocusMode::intersect;
  if (name == "union")     return LocusMode::union_;
  throw std::runtime_error("locus_mode must be intersect or union, got '" + name + "'");
}

std::string locusModeName(LocusMode m) {
  return m == LocusMode::intersect ? "intersect" : "union";
}

double SampleScore::marginToNext() const {
  if (ranked.size() < 2) return std::numeric_limits<double>::quiet_NaN();
  return loglik[ranked[0]] - loglik[ranked[1]];
}

std::vector<char> usableLoci(const GeoRefModel& model, const ScorePars& pars) {
  std::vector<char> allowed(model.nLoci(), 1);
  if (pars.locusMode == LocusMode::union_) return allowed;
  const size_t P = model.nPops();
  for (size_t t = 0; t < model.nLoci(); ++t) {
    size_t typed = 0;
    for (size_t p = 0; p < P; ++p) typed += model.typed[t][p] ? 1 : 0;
    const double frac = P ? double(typed) / double(P) : 0.0;
    allowed[t] = frac >= pars.minPopsTyped ? 1 : 0;
  }
  return allowed;
}

TestSet resolveTestSet(const GeoRefModel& model,
                       const std::vector<std::string>& sampleName,
                       const std::vector<std::string>& locusOf,
                       const std::vector<std::string>& seqOf,
                       const std::vector<uint32_t>& sampOf,
                       const std::vector<double>& wsafOf) {
  std::unordered_map<std::string, uint32_t> locusId;
  for (size_t t = 0; t < model.targetName.size(); ++t)
    locusId.emplace(model.targetName[t], uint32_t(t));
  // one sequence -> allele index map per locus; the same sequence at two loci is a
  // different allele, so these cannot be merged into one table
  std::vector<std::unordered_map<std::string, uint32_t>> alleleId(model.nLoci());
  for (size_t t = 0; t < model.nLoci(); ++t)
    for (size_t a = 0; a < model.alleleSeq[t].size(); ++a)
      alleleId[t].emplace(model.alleleSeq[t][a], uint32_t(a));

  TestSet ts;
  ts.sampleName = sampleName;
  std::unordered_map<std::string, bool> reportedMissing;
  for (size_t i = 0; i < locusOf.size(); ++i) {
    auto lit = locusId.find(locusOf[i]);
    if (lit == locusId.end()) {
      if (!reportedMissing.count(locusOf[i])) {
        reportedMissing.emplace(locusOf[i], true);
        ts.unmatchedLocus.push_back(locusOf[i]);
      }
      ++ts.obsInUnmatchedLocus;
      continue;
    }
    const uint32_t t = lit->second;
    auto ait = alleleId[t].find(seqOf[i]);
    const uint32_t a = ait == alleleId[t].end() ? TestObs::NOVEL : ait->second;
    if (a == TestObs::NOVEL) ++ts.obsNovelAllele; else ++ts.obsMatched;
    ts.obs.push_back(TestObs{sampOf[i], t, a, wsafOf[i]});
  }
  std::sort(ts.unmatchedLocus.begin(), ts.unmatchedLocus.end());
  return ts;
}

std::vector<SampleScore> scoreSamples(
    const GeoRefModel& model, const TestSet& test, const ScorePars& pars,
    const std::unordered_map<std::string, double>& priors) {
  const size_t P = model.nPops();
  const auto allowed = usableLoci(model, pars);

  std::vector<double> logPrior(P, 0.0);
  if (!priors.empty()) {
    double tot = 0.0;
    std::vector<double> pv(P);
    for (size_t p = 0; p < P; ++p) {
      auto it = priors.find(model.popName[p]);
      pv[p] = std::max(it == priors.end() ? 0.0 : it->second, 1e-300);
      tot += pv[p];
    }
    for (size_t p = 0; p < P; ++p) logPrior[p] = std::log(pv[p] / tot);
  }

  // one accumulator per sample, over the samples that carry a usable observation
  std::unordered_map<uint32_t, size_t> slot;
  std::vector<SampleScore> out;
  std::vector<double> novelW;
  std::vector<std::vector<char>> locusSeen;
  for (const auto& o : test.obs) {
    if (!allowed[o.locus]) continue;
    auto it = slot.find(o.samp);
    if (it == slot.end()) {
      it = slot.emplace(o.samp, out.size()).first;
      SampleScore s;
      s.samp = o.samp;
      s.loglik.assign(P, 0.0);
      out.push_back(std::move(s));
      novelW.push_back(0.0);
      locusSeen.emplace_back(model.nLoci(), 0);
    }
    const size_t si = it->second;
    auto& s = out[si];
    ++s.nRows;
    if (!locusSeen[si][o.locus]) { locusSeen[si][o.locus] = 1; ++s.nLoci; }
    if (o.allele == TestObs::NOVEL) {
      ++s.nNovel;
      novelW[si] += o.wsaf;             // a population-independent term
      continue;
    }
    const size_t A = model.alleleSeq[o.locus].size();
    const auto& lf = model.logFreq[o.locus];
    for (size_t p = 0; p < P; ++p) s.loglik[p] += o.wsaf * lf[p * A + o.allele];
  }

  if (out.empty())
    throw std::runtime_error(
        "no usable loci shared between the test data and the reference model: the test "
        "set carries " + std::to_string(test.obs.size()) + " observations and " +
        std::to_string(test.unmatchedLocus.size()) +
        " of its loci are absent from the model. Refusing to assign rather than guess.");

  for (size_t si = 0; si < out.size(); ++si) {
    auto& s = out[si];
    for (size_t p = 0; p < P; ++p) s.loglik[p] += pars.novelLogP * novelW[si];

    // softmax in log space; subtracting the max keeps exp() in range
    double mx = -std::numeric_limits<double>::infinity();
    for (size_t p = 0; p < P; ++p) mx = std::max(mx, s.loglik[p] + logPrior[p]);
    double sum = 0.0;
    s.posterior.assign(P, 0.0);
    for (size_t p = 0; p < P; ++p) {
      s.posterior[p] = std::exp(s.loglik[p] + logPrior[p] - mx);
      sum += s.posterior[p];
    }
    for (size_t p = 0; p < P; ++p) s.posterior[p] /= sum;

    // stable sort, so equal log-likelihoods keep population order rather than an
    // arbitrary one -- pandas sorts these with quicksort and leaves ties unspecified
    s.ranked.resize(P);
    std::iota(s.ranked.begin(), s.ranked.end(), 0u);
    std::stable_sort(s.ranked.begin(), s.ranked.end(),
                     [&](uint32_t x, uint32_t y) { return s.loglik[x] > s.loglik[y]; });
  }

  std::sort(out.begin(), out.end(), [&](const SampleScore& a, const SampleScore& b) {
    return test.sampleName[a.samp] < test.sampleName[b.samp];
  });
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
