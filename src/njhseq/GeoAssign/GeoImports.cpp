#include "njhseq/GeoAssign/GeoImports.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <unordered_set>

namespace njhseq {
namespace geoassign {

namespace {

/**@brief numpy's median: the mean of the two middles at even length, NaN on empty*/
double medianOf(std::vector<double> v) {
  if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
  const size_t n = v.size(), h = n / 2;
  std::nth_element(v.begin(), v.begin() + h, v.end());
  const double hi = v[h];
  if (n % 2) return hi;
  const double lo = *std::max_element(v.begin(), v.begin() + h);
  return 0.5 * (lo + hi);
}

/**@brief pandas' Series.std(ddof=0)*/
double sdPop(const std::vector<double>& v) {
  if (v.empty()) return 0.0;
  double m = 0;
  for (double x : v) m += x;
  m /= double(v.size());
  double ss = 0;
  for (double x : v) ss += (x - m) * (x - m);
  return std::sqrt(ss / double(v.size()));
}

/**@brief Python's round(), which is half-to-EVEN
 *
 * Not std::lround, which rounds half away from zero. The two differ whenever
 * 0.1 * n_loci lands exactly on a half -- n = 5, 15, 25, 35 and so on, which for a panel
 * of 25 usable loci is every sample in the dataset.
 */
size_t halfToEven(double x) { return size_t(std::nearbyint(x)); }

}  // namespace

std::vector<double> robustZ(const std::vector<double>& v) {
  std::vector<double> out(v.size(), std::numeric_limits<double>::quiet_NaN());
  if (v.empty()) return out;
  const double med = medianOf(v);
  std::vector<double> dev;
  dev.reserve(v.size());
  for (double x : v) dev.push_back(std::fabs(x - med));
  double scale = medianOf(dev) * 1.4826;
  if (!std::isfinite(scale) || scale <= 0) {
    scale = sdPop(v);
    if (scale == 0) scale = 1.0;     // pandas' `or 1.0`, which also catches NaN-free zero
  }
  for (size_t i = 0; i < v.size(); ++i) out[i] = (v[i] - med) / scale;
  return out;
}

std::vector<uint32_t> makeFolds(const std::vector<std::string>& sampleNames,
                                uint32_t nFolds, uint64_t seed) {
  std::vector<size_t> order(sampleNames.size());
  std::iota(order.begin(), order.end(), size_t(0));
  // sorted by NAME first, so the shuffle starts from a defined permutation whatever order
  // the caller's table happens to be in
  std::sort(order.begin(), order.end(),
            [&](size_t a, size_t b) { return sampleNames[a] < sampleNames[b]; });
  std::mt19937_64 rng(seed);
  std::shuffle(order.begin(), order.end(), rng);
  std::vector<uint32_t> fold(sampleNames.size(), 0);
  for (size_t i = 0; i < order.size(); ++i) fold[order[i]] = uint32_t(i % nFolds);
  return fold;
}

std::vector<std::pair<std::string, uint32_t>> smallDonorPopulations(
    const std::unordered_map<std::string, std::string>& countryOfSample,
    uint32_t minSamplesPerPop, uint32_t floor) {
  std::map<std::string, uint32_t> n;
  for (const auto& kv : countryOfSample)
    if (!kv.second.empty()) ++n[kv.second];
  std::vector<std::pair<std::string, uint32_t>> out;
  for (const auto& kv : n)
    if (kv.second < floor && kv.second >= minSamplesPerPop) out.push_back(kv);
  // ascending by count, as the Python's sort_values does, so the thinnest reads first
  std::stable_sort(out.begin(), out.end(),
                   [](const auto& a, const auto& b) { return a.second < b.second; });
  return out;
}

ScanResult scanDataset(const AlleleTable& test, const std::string& assumedCountry,
                       const AlleleTable* backgroundRef,
                       const std::unordered_map<std::string, std::string>& backgroundCountry,
                       const std::unordered_map<std::string, int32_t>& backgroundYear,
                       const std::unordered_map<std::string,
                                                std::unordered_map<std::string,
                                                                   std::string>>& geo,
                       const std::vector<std::string>& countryOrder,
                       const CentroidLookup& centroids, const ScanPars& pars) {
  ScanResult res;
  res.hasBackground = backgroundRef != nullptr && backgroundRef->nSamples() > 0
                      && !backgroundCountry.empty();

  AssignPars ap = pars.assign;
  ap.levels = {pars.level};
  ap.checkOverlap = false;
  if (!res.hasBackground) {
    // The peers are the only population, so the two-population guard that protects
    // assignment would skip the level entirely. The posterior degenerates to 1.0 and is
    // meaningless here; the per-sample likelihood it carries is the whole point.
    ap.minCandidatePops = 1;
  }

  // Prepare each input under its OWN reads semantics, before anything is concatenated.
  // A PMO ingest keeps wsaf and discards reads while a flat table keeps reads, so the two
  // cannot be thresholded together; prepare works only within a (sample, locus), so doing
  // it per side is equivalent to doing it once on the whole. Both are marked reads-less
  // afterwards, which is now true of them -- wsaf is the quantity of record -- and stops
  // assign() thresholding a second time.
  AlleleTable scanTest = test;
  if (scanTest.hasReads) {
    prepare(scanTest, ap.minReads, ap.minWsaf, ap.dropLoci);
    scanTest.hasReads = false;
  }

  // a background sample that is also being scanned must not help build the reference
  std::unordered_set<std::string> testIds(scanTest.sampleName.begin(),
                                          scanTest.sampleName.end());
  AlleleTable bg;
  std::unordered_map<std::string, std::string> bgCountry;
  std::unordered_map<std::string, int32_t> bgYear;
  if (res.hasBackground) {
    std::vector<char> keep(backgroundRef->nSamples(), 1);
    for (size_t s = 0; s < backgroundRef->nSamples(); ++s) {
      if (testIds.count(backgroundRef->sampleName[s])) {
        keep[s] = 0;
        ++res.nDroppedBackground;
      }
    }
    bg = res.nDroppedBackground ? subsetSamples(*backgroundRef, keep) : *backgroundRef;
    if (bg.hasReads) {
      prepare(bg, ap.minReads, ap.minWsaf, ap.dropLoci);
      bg.hasReads = false;
    }
    for (const auto& nm : bg.sampleName) {
      auto it = backgroundCountry.find(nm);
      if (it != backgroundCountry.end()) bgCountry.emplace(nm, it->second);
      auto yt = backgroundYear.find(nm);
      if (yt != backgroundYear.end()) bgYear.emplace(nm, yt->second);
    }
    if (res.nDroppedBackground) {
      std::ostringstream os;
      os << "dropping " << res.nDroppedBackground << " background samples that also "
         << "appear in the dataset being scanned";
      res.warnings.push_back(os.str());
    }
    for (const auto& kv : smallDonorPopulations(bgCountry, ap.minSamplesPerPop)) {
      std::ostringstream os;
      os << "candidate population " << kv.first << " has " << kv.second
         << " reference samples, under " << IMP_SMALL_REF_N
         << ", and will attract donor calls out of proportion to its size; treat which "
            "population is named as weak";
      res.warnings.push_back(os.str());
    }
  }

  const auto folds = pars.suppliedFolds.empty()
                         ? makeFolds(scanTest.sampleName, pars.nFolds, pars.seed)
                         : pars.suppliedFolds;
  res.foldOf = folds;

  // Plan year bins ONCE. The plan depends on the background reference, which is the same
  // for every fold, so planning inside each fold repeated the most expensive part of the
  // run nFolds times over.
  std::map<std::string, std::map<std::string, BinPlan>> plans;
  if (res.hasBackground && ap.yearBins && ap.yearBinPlans == nullptr && !bgYear.empty()) {
    auto labelOf = labelRefSamples(bg, bgCountry, geo, pars.level);
    std::vector<int32_t> yearOf(bg.nSamples(), INT32_MIN);
    for (size_t s = 0; s < bg.nSamples(); ++s) {
      auto it = bgYear.find(bg.sampleName[s]);
      if (it != bgYear.end()) yearOf[s] = it->second;
    }
    plans[pars.level] = planYearBins(bg, labelOf, yearOf, ap.yearBin);
    ap.yearBinPlans = &plans;
    std::ostringstream os;
    os << "planned year bins once for " << plans[pars.level].size()
       << " unit(s); reused across folds";
    res.warnings.push_back(os.str());
  }

  const auto coords = levelCentroids(countryOrder, geo, centroids, pars.level);
  std::unordered_map<std::string, Coord> coordMap(coords.begin(), coords.end());

  for (uint32_t f = 0; f < pars.nFolds; ++f) {
    std::vector<char> isHeld(scanTest.nSamples(), 0), isPeer(scanTest.nSamples(), 0);
    uint32_t nHeld = 0;
    for (size_t s = 0; s < scanTest.nSamples(); ++s) {
      if (folds[s] != f) { isPeer[s] = 1; continue; }
      // Held out either way, so it is never its own peer; only whether it gets SCORED
      // depends on the restriction. Leaving it in isPeer when restricted would move it
      // into the reference and change every other sample's answer.
      if (pars.restrictTo.empty() || pars.restrictTo.count(scanTest.sampleName[s])) {
        isHeld[s] = 1;
        ++nHeld;
      }
    }
    if (!nHeld) continue;

    const auto peers = subsetSamples(scanTest, isPeer);
    const auto held = subsetSamples(scanTest, isHeld);
    AlleleTable ref = res.hasBackground ? concatTables(bg, peers) : peers;

    // Every peer is labelled with the country the dataset was collected in. The peers
    // carry no year, so they stay ONE unbinned population named for that country, which
    // is what the affinity statistic compares everything else against.
    auto countryOf = bgCountry;
    for (const auto& nm : peers.sampleName) countryOf[nm] = assumedCountry;

    std::vector<int32_t> yearOfRef;
    if (ap.yearBins) {
      yearOfRef.assign(ref.nSamples(), INT32_MIN);
      for (size_t s = 0; s < ref.nSamples(); ++s) {
        auto it = bgYear.find(ref.sampleName[s]);
        if (it != bgYear.end()) yearOfRef[s] = it->second;
      }
    }

    AssignResult ar;
    try {
      ar = assign(std::move(ref), held, countryOf, geo, countryOrder, centroids, ap,
                  yearOfRef);
    } catch (const std::exception& e) {
      std::ostringstream os;
      os << "fold " << f << " could not be scored: " << e.what();
      res.warnings.push_back(os.str());
      continue;
    }
    for (const auto& lr : ar.levels) {
      if (!lr.skipped.empty()) {
        res.warnings.push_back("fold " + std::to_string(f) + ": " + lr.skipped);
        continue;
      }
      for (const auto& sc : lr.scores) {
        for (uint32_t r = 0; r < sc.ranked.size(); ++r) {
          const uint32_t p = sc.ranked[r];
          ScanRow row;
          row.sampleName = sc.sampleName;
          row.population = lr.model.popName[p];
          row.loglik = sc.loglik[p];
          row.meanLoglik = sc.meanLoglik(p);
          row.posterior = sc.posterior[p];
          row.rank = r + 1;
          row.nLoci = sc.nLoci;
          row.novelAlleleFrac = sc.novelAlleleFrac();
          res.full.push_back(std::move(row));
        }
      }
    }
  }
  if (res.full.empty()) {
    // Carry the per-fold reasons into the message. Without them "no fold produced
    // results" says nothing about which guard refused, and the caller has no other
    // channel to read them from once this throws.
    std::ostringstream os;
    os << "no fold produced results";
    for (const auto& w : res.warnings) os << "\n  " << w;
    throw std::runtime_error(os.str());
  }
  // The assumed population can be dropped like any other -- by min_samples_per_pop,
  // once the peers of one fold fall below it. Nothing then throws: every margin is just
  // NaN and the scan reports a tidy table that answers none of its own question. Say so
  // here, where the cause is still visible.
  bool sawAssumed = false;
  for (const auto& r : res.full)
    if (r.population == assumedCountry) { sawAssumed = true; break; }
  if (!sawAssumed) {
    std::ostringstream os;
    os << "the assumed population '" << assumedCountry << "' is in no fold's candidate "
       << "set, so every margin is undefined; its peers are likely below "
          "min_samples_per_pop (" << ap.minSamplesPerPop << ") once a fold is held out";
    res.warnings.push_back(os.str());
  }
  res.summary = summarizeScan(res.full, assumedCountry, coordMap);
  return res;
}

std::vector<ScanSummaryRow> summarizeScan(
    const std::vector<ScanRow>& full, const std::string& assumedCountry,
    const std::unordered_map<std::string, Coord>& coords) {
  // the posterior-weighted location needs the whole vector per sample
  std::vector<std::string> locSample, locPop;
  std::vector<double> locPost;
  std::unordered_map<std::string, std::string> topCallOf;
  std::map<std::string, ScanSummaryRow> bySample;
  bool anyForeign = false;

  for (const auto& r : full) {
    auto& row = bySample[r.sampleName];
    row.sampleName = r.sampleName;
    if (r.rank == 1) {
      row.topCall = r.population;
      row.topPosterior = r.posterior;
      row.topLoglik = r.loglik;
      row.meanLoglik = r.meanLoglik;
      row.nLoci = r.nLoci;
      row.novelAlleleFrac = r.novelAlleleFrac;
    }
    if (r.population == assumedCountry) {
      row.assumedPosterior = r.posterior;
      row.assumedLoglik = r.loglik;
      row.assumedRank = r.rank;
    } else {
      anyForeign = true;
      // best foreign by LOGLIK, not by posterior: the two agree here, but the Python
      // sorts on loglik and ties would break differently
      if (row.topForeign.empty() || r.loglik > row.foreignLoglik
          || (r.loglik == row.foreignLoglik && r.population < row.topForeign)) {
        row.topForeign = r.population;
        row.foreignPosterior = r.posterior;
        row.foreignLoglik = r.loglik;
      }
    }
    if (r.rank == 1) topCallOf[r.sampleName] = r.population;
    locSample.push_back(r.sampleName);
    locPop.push_back(r.population);
    locPost.push_back(r.posterior);
  }
  const auto locs = posteriorLocation(locSample, locPop, locPost, topCallOf, coords);
  std::unordered_map<std::string, const LocationEstimate*> locOf;
  for (const auto& l : locs) locOf.emplace(l.sample, &l);

  std::vector<ScanSummaryRow> out;
  out.reserve(bySample.size());
  for (auto& kv : bySample) {
    auto& row = kv.second;
    if (anyForeign && !row.topForeign.empty()) {
      row.foreignMargin = row.foreignLoglik - row.assumedLoglik;
      row.looksImported = row.foreignMargin > 0;
    }
    auto lit = locOf.find(kv.first);
    if (lit != locOf.end()) row.location = *lit->second;
    out.push_back(std::move(row));
  }
  if (anyForeign) {
    // strongest margin first; NaN margins sort last, as pandas' descending sort puts them
    std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
      const bool na = std::isnan(a.foreignMargin), nb = std::isnan(b.foreignMargin);
      if (na != nb) return nb;
      if (na) return false;
      return a.foreignMargin > b.foreignMargin;
    });
  }
  return out;
}

std::vector<ScanSummaryRow> rankCandidates(const std::vector<ScanSummaryRow>& summary,
                                           double minMargin, uint32_t minLoci) {
  std::vector<ScanSummaryRow> out;
  for (const auto& r : summary) {
    if (!(r.foreignMargin > minMargin)) continue;
    if (minLoci && r.nLoci < minLoci) continue;
    out.push_back(r);
  }
  return out;
}

std::vector<LocalFitRow> localFit(const std::vector<ScanRow>& full,
                                  const std::string& assumedCountry, double minLociFrac,
                                  std::vector<std::string>* notes) {
  std::map<std::string, LocalFitRow> bySample;
  for (const auto& r : full) {
    if (r.population != assumedCountry) continue;
    if (bySample.count(r.sampleName)) continue;      // drop_duplicates keeps the first
    LocalFitRow row;
    row.sampleName = r.sampleName;
    row.assumedMeanLoglik = r.meanLoglik;
    row.assumedLoglik = r.loglik;
    row.nLoci = r.nLoci;
    row.novelAlleleFrac = r.novelAlleleFrac;
    bySample.emplace(r.sampleName, std::move(row));
  }
  if (bySample.empty())
    throw std::runtime_error("no rows for the assumed population '" + assumedCountry
                             + "'; there is nothing to measure a local fit against");

  std::vector<LocalFitRow> out;
  out.reserve(bySample.size());
  for (auto& kv : bySample) out.push_back(std::move(kv.second));

  double panel = 0;
  for (const auto& r : out) panel = std::max(panel, double(r.nLoci));
  for (auto& r : out) r.lociFrac = panel > 0 ? double(r.nLoci) / panel : 0.0;

  if (minLociFrac > 0) {
    const size_t before = out.size();
    out.erase(std::remove_if(out.begin(), out.end(),
                             [&](const LocalFitRow& r) {
                               return !(r.lociFrac >= minLociFrac);
                             }),
              out.end());
    if (out.size() != before && notes) {
      std::ostringstream os;
      os << "local fit: dropping " << (before - out.size()) << " sample(s) typed at under "
         << minLociFrac * 100 << "% of the panel";
      notes->push_back(os.str());
    }
    if (out.empty())
      throw std::runtime_error("no sample is typed at that fraction of the panel or more; "
                               "lower the minimum locus fraction");
  }

  std::vector<double> ml, nv;
  ml.reserve(out.size());
  nv.reserve(out.size());
  for (const auto& r : out) { ml.push_back(r.assumedMeanLoglik); nv.push_back(r.novelAlleleFrac); }
  const auto lz = robustZ(ml), nz = robustZ(nv);
  for (size_t i = 0; i < out.size(); ++i) { out[i].localZ = lz[i]; out[i].novelZ = nz[i]; }

  // ascending: a strongly negative sample is one its own population does not explain
  std::stable_sort(out.begin(), out.end(),
                   [](const auto& a, const auto& b) { return a.localZ < b.localZ; });
  return out;
}

std::vector<OutlierRow> flagOutliers(const std::vector<ScanRow>& full,
                                      const std::string& assumedCountry,
                                      const OutlierPars& pars,
                                      std::vector<std::string>* notes) {
  // localFit already does the coverage filter and the robust standardisation, and does
  // them in that order, which is the part that matters: a thin sample must not help set
  // the scale it is then measured against
  const auto lf = localFit(full, assumedCountry, pars.minLociFrac, notes);

  std::vector<OutlierRow> out;
  out.reserve(lf.size());
  for (const auto& r : lf) {
    OutlierRow o;
    o.sampleName = r.sampleName;
    o.localZ = r.localZ;
    o.novelZ = r.novelZ;
    o.lociFrac = r.lociFrac;
    o.nLoci = r.nLoci;
    o.assumedMeanLoglik = r.assumedMeanLoglik;
    const bool poorFit = !std::isnan(r.localZ) && r.localZ <= pars.localZMax;
    const bool manyNovel = !std::isnan(pars.novelZMin) && !std::isnan(r.novelZ)
                           && r.novelZ >= pars.novelZMin;
    o.flagged = pars.requireBoth ? (poorFit && manyNovel) : (poorFit || manyNovel);
    if (poorFit) o.reason = "local_fit";
    if (manyNovel) o.reason += o.reason.empty() ? "novel_alleles" : ",novel_alleles";
    out.push_back(std::move(o));
  }

  if (notes) {
    uint32_t n = 0;
    for (const auto& o : out) n += o.flagged ? 1 : 0;
    std::ostringstream os;
    os << "flagged " << n << " of " << out.size() << " samples as outliers in '"
       << assumedCountry << "' with no reference consulted (local_z <= "
       << pars.localZMax;
    if (!std::isnan(pars.novelZMin))
      os << (pars.requireBoth ? " AND novel_z >= " : " OR novel_z >= ") << pars.novelZMin;
    os << ")";
    notes->push_back(os.str());
    // A flag count near the whole dataset is the trimming-mismatch signature, not a
    // discovery; say so here rather than letting a caller read it as biology.
    if (out.size() >= 10 && n * 2 >= out.size())
      notes->push_back(
          "over half the dataset is flagged, which is far more likely a panel mismatch "
          "or a coverage problem than an import wave; check the allele overlap report "
          "and the novel-allele fraction before reading this as biology");
  }
  // localFit already sorted ascending by localZ, worst fit first
  return out;
}

std::vector<AttributionRow> attributeOutliers(
    const std::vector<OutlierRow>& outliers,
    const std::vector<ScanSummaryRow>& summary,
    const std::unordered_map<std::string, std::string>& backgroundCountry,
    uint32_t smallRefFloor, bool includeAll) {
  std::unordered_map<std::string, const ScanSummaryRow*> byName;
  for (const auto& r : summary) byName.emplace(r.sampleName, &r);

  std::map<std::string, uint32_t> refN;
  for (const auto& kv : backgroundCountry)
    if (!kv.second.empty()) ++refN[kv.second];

  std::vector<AttributionRow> out;
  for (const auto& f : outliers) {
    if (!includeAll && !f.flagged) continue;
    AttributionRow a;
    a.sampleName = f.sampleName;
    a.localZ = f.localZ;
    a.novelZ = f.novelZ;
    a.reason = f.reason;
    a.flagged = f.flagged;
    auto it = byName.find(f.sampleName);
    if (it != byName.end()) {
      a.topForeign = it->second->topForeign;
      a.foreignMargin = it->second->foreignMargin;
      a.foreignPosterior = it->second->foreignPosterior;
      a.assumedRank = it->second->assumedRank;
      a.assumedPosterior = it->second->assumedPosterior;
      a.prefersForeign = it->second->looksImported;
      a.location = it->second->location;
    }
    auto n = refN.find(a.topForeign);
    a.donorRefSamples = n == refN.end() ? 0 : n->second;
    a.donorThinlyReferenced = !a.topForeign.empty() && a.donorRefSamples < smallRefFloor;
    out.push_back(std::move(a));
  }
  // strongest evidence of not fitting home first, which is the margin where there is one
  // and the local-fit z where there is not
  std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
    const bool na = std::isnan(a.foreignMargin), nb = std::isnan(b.foreignMargin);
    if (na != nb) return nb;
    if (na) return a.localZ < b.localZ;
    return a.foreignMargin > b.foreignMargin;
  });
  return out;
}

std::vector<AffinityRow> foreignAffinity(const std::vector<ScanRow>& full,
                                         const std::string& assumedCountry) {
  std::unordered_map<std::string, double> assumedLoglik;
  for (const auto& r : full)
    if (r.population == assumedCountry) assumedLoglik[r.sampleName] = r.loglik;

  std::vector<AffinityRow> out;
  std::map<std::string, std::vector<size_t>> byPop;
  for (const auto& r : full) {
    if (r.population == assumedCountry) continue;
    AffinityRow a;
    a.sampleName = r.sampleName;
    a.foreignPopulation = r.population;
    a.loglik = r.loglik;
    auto it = assumedLoglik.find(r.sampleName);
    a.margin = it == assumedLoglik.end()
                   ? std::numeric_limits<double>::quiet_NaN()
                   : r.loglik - it->second;
    byPop[r.population].push_back(out.size());
    out.push_back(std::move(a));
  }
  // the z is taken WITHIN each foreign population, which is what keeps a population's
  // reference size from biasing it
  for (const auto& kv : byPop) {
    std::vector<double> m;
    m.reserve(kv.second.size());
    for (size_t i : kv.second) m.push_back(out[i].margin);
    const auto z = robustZ(m);
    for (size_t j = 0; j < kv.second.size(); ++j) out[kv.second[j]].z = z[j];
  }
  return out;
}

std::vector<AffinityRow> topAffinity(const std::vector<AffinityRow>& affinity) {
  std::map<std::string, size_t> best;
  for (size_t i = 0; i < affinity.size(); ++i) {
    const auto& r = affinity[i];
    if (std::isnan(r.z)) continue;
    auto it = best.find(r.sampleName);
    // idxmax takes the FIRST maximum, so a later equal z does not displace it
    if (it == best.end() || r.z > affinity[it->second].z) best[r.sampleName] = i;
  }
  std::vector<AffinityRow> out;
  out.reserve(best.size());
  for (const auto& kv : best) out.push_back(affinity[kv.second]);
  std::stable_sort(out.begin(), out.end(),
                   [](const auto& a, const auto& b) { return a.z > b.z; });
  return out;
}

std::vector<GroupAffinityRow> groupAffinity(
    const std::vector<AffinityRow>& affinity,
    const std::map<std::string, std::string>& groups, uint32_t k, uint32_t nDraws,
    uint64_t seed, const std::vector<std::vector<std::string>>* suppliedDraws) {
  // wide: per (sample, population) the maximum z, as pivot_table(aggfunc="max") gives
  std::map<std::string, std::map<std::string, double>> wide;
  std::map<std::string, std::set<std::string>> byGroup;
  for (const auto& r : affinity) {
    auto g = groups.find(r.foreignPopulation);
    if (g == groups.end()) continue;
    // operator[] INSERTS a zero before the membership test can see it, so testing after
    // indexing makes every first write a max(0, z) -- which silently clamps every
    // negative z to zero, and most of these are negative. Find first, insert second.
    if (std::isnan(r.z)) continue;          // pivot_table's max skips NaN
    auto& row = wide[r.sampleName];
    auto it = row.find(r.foreignPopulation);
    if (it == row.end()) row.emplace(r.foreignPopulation, r.z);
    else it->second = std::max(it->second, r.z);
    byGroup[g->second].insert(r.foreignPopulation);
  }
  if (k == 0) {
    size_t mn = SIZE_MAX;
    for (const auto& kv : byGroup) mn = std::min(mn, kv.second.size());
    k = uint32_t(std::max<size_t>(1, mn == SIZE_MAX ? 1 : mn));
  }
  k = std::max(1u, k);
  std::map<std::string, std::vector<std::string>> usable;
  for (const auto& kv : byGroup)
    if (kv.second.size() >= k) usable.emplace(kv.first, std::vector<std::string>(
                                                            kv.second.begin(), kv.second.end()));
  if (usable.size() < 2)
    throw std::runtime_error("fewer than two groups have enough populations to draw from");

  std::vector<std::string> samples;
  for (const auto& kv : wide) samples.push_back(kv.first);

  std::map<std::string, std::vector<double>> total;
  for (const auto& kv : usable) total[kv.first].assign(samples.size(), 0.0);

  std::mt19937_64 rng(seed);
  size_t drawIdx = 0;
  for (uint32_t d = 0; d < nDraws; ++d) {
    for (const auto& kv : usable) {
      std::vector<std::string> pick;
      if (suppliedDraws) {
        if (drawIdx >= suppliedDraws->size())
          throw std::runtime_error("ran out of supplied draws");
        pick = (*suppliedDraws)[drawIdx++];
      } else if (kv.second.size() > k) {
        pick = kv.second;
        std::shuffle(pick.begin(), pick.end(), rng);
        pick.resize(k);
      } else {
        pick = kv.second;
      }
      auto& acc = total[kv.first];
      for (size_t si = 0; si < samples.size(); ++si) {
        const auto& row = wide.at(samples[si]);
        double mx = -std::numeric_limits<double>::infinity();
        bool any = false;
        for (const auto& p : pick) {
          auto it = row.find(p);
          if (it == row.end() || std::isnan(it->second)) continue;
          mx = std::max(mx, it->second);
          any = true;
        }
        acc[si] += (any ? mx : std::numeric_limits<double>::quiet_NaN()) / double(nDraws);
      }
    }
  }
  std::vector<GroupAffinityRow> out;
  for (size_t si = 0; si < samples.size(); ++si)
    for (const auto& kv : total)
      out.push_back({samples[si], kv.first, kv.second[si]});
  return out;
}

std::vector<GroupAffinityRow> topGroup(const std::vector<GroupAffinityRow>& table) {
  std::map<std::string, size_t> best;
  for (size_t i = 0; i < table.size(); ++i) {
    if (std::isnan(table[i].z)) continue;
    auto it = best.find(table[i].sampleName);
    if (it == best.end() || table[i].z > table[it->second].z) best[table[i].sampleName] = i;
  }
  std::vector<GroupAffinityRow> out;
  out.reserve(best.size());
  for (const auto& kv : best) out.push_back(table[kv.second]);
  std::stable_sort(out.begin(), out.end(),
                   [](const auto& a, const auto& b) { return a.z > b.z; });
  return out;
}

std::vector<PerLocusRow> perLocusSupport(const AlleleTable& test,
                                         const GeoRefModel& model,
                                         const std::string& assumedCountry,
                                         const std::vector<std::string>* populations,
                                         const std::vector<std::string>* samples) {
  std::vector<char> usePop(model.nPops(), 1);
  if (populations) {
    std::unordered_set<std::string> want(populations->begin(), populations->end());
    want.insert(assumedCountry);
    for (size_t p = 0; p < model.nPops(); ++p) usePop[p] = want.count(model.popName[p]) ? 1 : 0;
  }
  std::unordered_set<std::string> wantSamp;
  if (samples) wantSamp.insert(samples->begin(), samples->end());

  // locus name -> locus index, and the allele sequence -> allele index within it
  std::unordered_map<std::string, size_t> locusIdx;
  for (size_t l = 0; l < model.nLoci(); ++l) locusIdx.emplace(model.targetName[l], l);

  // (sample, locus, pop) -> sum of wsaf * logfreq, exactly the inner join the Python does:
  // an allele absent from the frequency table contributes nothing at all here, rather
  // than taking the novel-allele penalty the scorer would apply
  std::map<std::tuple<std::string, std::string, size_t>, double> acc;
  for (const auto& o : test.obs) {
    if (samples && !wantSamp.count(test.sampleName[o.samp])) continue;
    auto li = locusIdx.find(test.locusName[o.locus]);
    if (li == locusIdx.end()) continue;
    const size_t l = li->second;
    const auto& seqs = model.alleleSeq[l];
    const auto ai = std::lower_bound(seqs.begin(), seqs.end(), test.seqOf(o));
    if (ai == seqs.end() || *ai != test.seqOf(o)) continue;
    const size_t a = size_t(ai - seqs.begin());
    for (size_t p = 0; p < model.nPops(); ++p) {
      if (!usePop[p] || !model.typed[l][p]) continue;
      const double lf = model.logFreqAt(l, p, a);
      if (!std::isfinite(lf)) continue;
      acc[{test.sampleName[o.samp], test.locusName[o.locus], p}] += o.wsaf * lf;
    }
  }
  size_t assumedIdx = SIZE_MAX;
  for (size_t p = 0; p < model.nPops(); ++p)
    if (model.popName[p] == assumedCountry) assumedIdx = p;

  std::vector<PerLocusRow> out;
  if (assumedIdx == SIZE_MAX) return out;
  for (const auto& kv : acc) {
    const size_t p = std::get<2>(kv.first);
    if (p == assumedIdx) continue;
    auto own = acc.find({std::get<0>(kv.first), std::get<1>(kv.first), assumedIdx});
    if (own == acc.end()) continue;                 // dropna on delta_loglik
    out.push_back({std::get<0>(kv.first), std::get<1>(kv.first), model.popName[p],
                   kv.second - own->second});
  }
  return out;
}

std::vector<SupportProfileRow> supportProfile(const std::vector<PerLocusRow>& perLocus) {
  std::map<std::pair<std::string, std::string>, std::vector<double>> byPair;
  for (const auto& r : perLocus)
    byPair[{r.sampleName, r.foreignPopulation}].push_back(r.deltaLoglik);

  std::vector<SupportProfileRow> out;
  for (auto& kv : byPair) {
    auto& d = kv.second;
    SupportProfileRow row;
    row.sampleName = kv.first.first;
    row.foreignPopulation = kv.first.second;
    row.nLoci = uint32_t(d.size());
    uint32_t fav = 0;
    double total = 0, sum = 0;
    for (double x : d) {
      if (x > 0) { ++fav; total += x; }
      sum += x;
    }
    row.fracLociFavouring = double(fav) / double(d.size());
    row.sumPositiveDelta = total;
    row.meanDelta = sum / double(d.size());
    const size_t kk = std::max<size_t>(1, halfToEven(0.1 * double(d.size())));
    std::vector<double> sorted = d;
    std::sort(sorted.begin(), sorted.end(), std::greater<double>());
    double top = 0;
    for (size_t i = 0; i < kk && i < sorted.size(); ++i)
      if (sorted[i] > 0) top += sorted[i];
    row.topDecileShare = total > 0 ? top / total
                                   : std::numeric_limits<double>::quiet_NaN();
    out.push_back(std::move(row));
  }
  std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
    return a.sumPositiveDelta > b.sumPositiveDelta;
  });
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
