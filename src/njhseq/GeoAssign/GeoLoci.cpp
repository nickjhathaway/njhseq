#include "njhseq/GeoAssign/GeoLoci.hpp"
#include "njhseq/IO/InputStream.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace njhseq {
namespace geoassign {

namespace {

/**@brief The last two dash-separated integers of a target name, if it ends in that shape
 *
 * Mirrors `^(?P<chrom>.+?)-(?P<start>\d+)-(?P<end>\d+)$`. The chromosome match is
 * non-greedy and `.+?` needs at least one character, so a name must have something
 * before the first dash; and because the two integer groups are anchored to the end,
 * scanning backwards for the last two dashes is the same decision the regex makes.
 */
bool parseCoords(const std::string& t, std::string& chrom, int64_t& start, int64_t& end) {
  const auto d2 = t.rfind('-');
  if (d2 == std::string::npos || d2 == 0 || d2 + 1 >= t.size()) return false;
  const auto d1 = t.rfind('-', d2 - 1);
  if (d1 == std::string::npos || d1 == 0) return false;
  const std::string a = t.substr(d1 + 1, d2 - d1 - 1), b = t.substr(d2 + 1);
  if (a.empty() || b.empty()) return false;
  auto allDigits = [](const std::string& s) {
    return std::all_of(s.begin(), s.end(),
                       [](unsigned char c) { return c >= '0' && c <= '9'; });
  };
  if (!allDigits(a) || !allDigits(b)) return false;
  try {
    start = std::stoll(a);
    end = std::stoll(b);
  } catch (...) {
    return false;
  }
  chrom = t.substr(0, d1);
  return true;
}

std::vector<std::string> splitTab(const std::string& line) {
  std::vector<std::string> f;
  std::stringstream ss(line);
  std::string c;
  while (std::getline(ss, c, '\t')) f.push_back(c);
  return f;
}

}  // namespace

std::vector<BedRegion> readRegionsBed(const std::string& fnp) {
  InputStream in{InOptions(bfs::path(fnp))};
  if (!in) throw std::runtime_error("cannot open BED " + fnp);
  std::vector<BedRegion> out;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    const auto f = splitTab(line);
    if (f.size() < 4) continue;
    BedRegion r;
    r.chrom = f[0];
    try {
      r.start = std::stoll(f[1]);
      r.end = std::stoll(f[2]);
    } catch (...) {
      continue;
    }
    r.name = f[3];
    out.push_back(std::move(r));
  }
  return out;
}

std::vector<TargetCoord> parseTargetCoords(const std::vector<std::string>& targets) {
  // unique in order of first appearance, as pandas' unique() is -- not sorted, because
  // the caller's panel order is meaningful and the Python preserves it
  std::vector<TargetCoord> out;
  std::unordered_map<std::string, char> seen;
  for (const auto& t : targets) {
    if (!seen.emplace(t, 1).second) continue;
    TargetCoord tc;
    tc.targetName = t;
    tc.parsed = parseCoords(t, tc.chrom, tc.start, tc.end);
    if (!tc.parsed) { tc.chrom.clear(); tc.start = 0; tc.end = 0; }
    out.push_back(std::move(tc));
  }
  return out;
}

std::vector<TargetCoord> flagDrugResistanceLoci(const std::vector<std::string>& targets,
                                                const std::vector<BedRegion>& regions,
                                                int64_t padding, uint32_t* unparsedOut) {
  auto out = parseTargetCoords(targets);
  uint32_t unparsed = 0;
  for (auto& tc : out) {
    if (!tc.parsed) { ++unparsed; continue; }
    std::set<std::string> names;
    bool hit = false;
    for (const auto& r : regions) {
      if (r.chrom != tc.chrom) continue;
      if (!(r.start - padding < tc.end && r.end + padding > tc.start)) continue;
      hit = true;
      // the Python takes the last underscore-separated field of the BED name, which for
      // these files is the gene id with its transcript suffix
      const auto u = r.name.rfind('_');
      names.insert(u == std::string::npos ? r.name : r.name.substr(u + 1));
    }
    tc.isDrugResistance = hit;
    std::string joined;
    for (const auto& n : names) {
      if (!joined.empty()) joined.push_back(',');
      joined += n;
    }
    tc.overlappingGenes = joined;
  }
  if (unparsedOut) *unparsedOut = unparsed;
  return out;
}

std::vector<PairD> jostDPerLocus(const LevelCounts& counts) {
  std::vector<PairD> out;
  const size_t P = counts.popName.size();
  if (P < 2) return out;

  for (size_t l = 0; l < counts.targetName.size(); ++l) {
    const size_t A = counts.alleleSeq[l].size();
    if (A == 0) continue;
    const auto& cm = counts.count[l];

    // frequencies within each population at this locus, and which populations are typed
    std::vector<double> p(P * A, 0.0);
    std::vector<char> typed(P, 0);
    std::vector<double> het(P, 0.0);
    for (size_t i = 0; i < P; ++i) {
      double tot = 0;
      for (size_t a = 0; a < A; ++a) tot += cm[i * A + a];
      if (!(tot > 0)) continue;
      typed[i] = 1;
      double ss = 0;
      for (size_t a = 0; a < A; ++a) {
        const double v = cm[i * A + a] / tot;
        p[i * A + a] = v;
        ss += v * v;
      }
      het[i] = 1.0 - ss;
    }
    // Python groups by locus and takes the populations PRESENT at it, so an untyped
    // population is not a pair member here rather than being a pair with zero mass
    std::vector<size_t> pops;
    for (size_t i = 0; i < P; ++i)
      if (typed[i]) pops.push_back(i);
    if (pops.size() < 2) continue;

    for (size_t x = 0; x < pops.size(); ++x) {
      for (size_t y = x + 1; y < pops.size(); ++y) {
        const size_t i = pops[x], j = pops[y];
        const double hs = 0.5 * (het[i] + het[j]);
        double ss = 0;
        for (size_t a = 0; a < A; ++a) {
          const double pooled = 0.5 * (p[i * A + a] + p[j * A + a]);
          ss += pooled * pooled;
        }
        const double ht = 1.0 - ss;
        double d = hs < 1.0 ? (ht - hs) / (1.0 - hs) * 2.0
                            : std::numeric_limits<double>::quiet_NaN();
        // np.clip of NaN is NaN, so the clamp must not turn it into a bound
        if (!std::isnan(d)) d = std::min(1.0, std::max(0.0, d));
        out.push_back({counts.targetName[l], counts.popName[i], counts.popName[j], d});
      }
    }
  }
  return out;
}

std::vector<LocusSummaryRow> locusSummary(const LevelCounts& counts,
                                          const AlleleTable& ref,
                                          const std::vector<std::string>& labelOf) {
  // mean within-population heterozygosity, from the counts matrix
  std::unordered_map<std::string, std::pair<double, uint32_t>> hetOf;
  for (size_t l = 0; l < counts.targetName.size(); ++l) {
    const size_t A = counts.alleleSeq[l].size();
    const auto& cm = counts.count[l];
    double sum = 0;
    uint32_t n = 0;
    for (size_t i = 0; i < counts.popName.size(); ++i) {
      double tot = 0;
      for (size_t a = 0; a < A; ++a) tot += cm[i * A + a];
      if (!(tot > 0)) continue;
      double ss = 0;
      for (size_t a = 0; a < A; ++a) {
        const double v = cm[i * A + a] / tot;
        ss += v * v;
      }
      sum += 1.0 - ss;
      ++n;
    }
    hetOf[counts.targetName[l]] = {n ? sum / double(n) : 0.0, n};
  }

  // richness and the typed counts come from the table, so they describe the data
  std::unordered_map<std::string, std::set<uint32_t>> allelesOf;
  std::unordered_map<std::string, std::set<uint32_t>> samplesOf;
  std::unordered_map<std::string, std::set<std::string>> popsOf;
  for (const auto& o : ref.obs) {
    const auto& t = ref.locusName[o.locus];
    allelesOf[t].insert(o.allele);
    samplesOf[t].insert(o.samp);
    if (o.samp < labelOf.size() && !labelOf[o.samp].empty())
      popsOf[t].insert(labelOf[o.samp]);
  }

  std::vector<LocusSummaryRow> out;
  out.reserve(counts.targetName.size());
  for (const auto& t : counts.targetName) {
    LocusSummaryRow r;
    r.targetName = t;
    auto h = hetOf.find(t);
    if (h != hetOf.end()) r.meanWithinPopHet = h->second.first;
    auto a = allelesOf.find(t);
    r.nAlleles = a == allelesOf.end() ? 0 : uint32_t(a->second.size());
    auto s = samplesOf.find(t);
    r.nSamplesTyped = s == samplesOf.end() ? 0 : uint32_t(s->second.size());
    auto p = popsOf.find(t);
    r.nPopsTyped = p == popsOf.end() ? 0 : uint32_t(p->second.size());
    out.push_back(std::move(r));
  }
  return out;
}

RankMode rankModeFromName(const std::string& s) {
  if (s == "mean") return RankMode::mean;
  if (s == "neighbour_topk") return RankMode::neighbourTopK;
  if (s == "min_pair") return RankMode::minPair;
  throw std::runtime_error("mode must be 'mean', 'neighbour_topk' or 'min_pair'");
}

std::string rankModeName(RankMode m) {
  switch (m) {
    case RankMode::mean: return "mean";
    case RankMode::neighbourTopK: return "neighbour_topk";
    case RankMode::minPair: return "min_pair";
  }
  return "mean";
}

std::vector<RankedLocus> rankLociByDifferentiation(
    const LevelCounts& counts, const AlleleTable& ref,
    const std::vector<std::string>& labelOf, RankMode mode,
    const std::unordered_map<std::string, Coord>& coords, uint32_t kNeighbours) {
  const auto d = jostDPerLocus(counts);
  if (d.empty())
    throw std::runtime_error(
        "could not compute differentiation; fewer than two populations at this level");

  // which pairs count, under neighbourTopK
  std::unordered_map<std::string, std::set<std::string>> nearOf;
  if (mode == RankMode::neighbourTopK) {
    if (coords.empty())
      throw std::runtime_error("mode 'neighbour_topk' needs population coordinates");
    std::set<std::string> popSet;
    for (const auto& r : d) { popSet.insert(r.popA); popSet.insert(r.popB); }
    const std::vector<std::string> pops(popSet.begin(), popSet.end());
    for (const auto& a : pops) {
      auto ca = coords.find(a);
      if (ca == coords.end()) continue;      // no coordinate: no finite distance at all
      std::vector<std::pair<double, std::string>> byDist;
      for (const auto& b : pops) {
        if (b == a) continue;                // the diagonal is infinite
        auto cb = coords.find(b);
        if (cb == coords.end()) continue;
        const double km = haversineKm(ca->second.first, ca->second.second,
                                      cb->second.first, cb->second.second);
        if (!std::isfinite(km)) continue;
        byDist.emplace_back(km, b);
      }
      // ties broken by name, so the k-nearest set is deterministic; numpy's argsort is
      // stable and its input is name-ordered, which comes to the same thing
      std::stable_sort(byDist.begin(), byDist.end(),
                       [](const auto& x, const auto& y) {
                         if (x.first != y.first) return x.first < y.first;
                         return x.second < y.second;
                       });
      for (size_t i = 0; i < byDist.size() && i < kNeighbours; ++i)
        nearOf[a].insert(byDist[i].second);
    }
  }

  // score per locus
  std::map<std::string, std::vector<double>> byLocus;
  for (const auto& r : d) {
    if (mode == RankMode::neighbourTopK) {
      const bool keep = (nearOf.count(r.popA) && nearOf[r.popA].count(r.popB))
                        || (nearOf.count(r.popB) && nearOf[r.popB].count(r.popA));
      if (!keep) continue;
    }
    byLocus[r.targetName].push_back(r.d);
  }
  if (byLocus.empty())
    throw std::runtime_error("no near-neighbour pairs found; try a larger k");

  const auto extra = locusSummary(counts, ref, labelOf);
  std::unordered_map<std::string, const LocusSummaryRow*> extraOf;
  for (const auto& e : extra) extraOf.emplace(e.targetName, &e);

  std::vector<RankedLocus> out;
  for (auto& kv : byLocus) {
    RankedLocus r;
    r.targetName = kv.first;
    r.mode = rankModeName(mode);
    // pandas' mean and min skip NaN; a locus whose every pair is NaN scores NaN
    double sum = 0, mn = std::numeric_limits<double>::infinity();
    uint32_t n = 0;
    for (double x : kv.second) {
      if (std::isnan(x)) continue;
      sum += x;
      mn = std::min(mn, x);
      ++n;
    }
    if (!n) r.score = std::numeric_limits<double>::quiet_NaN();
    else if (mode == RankMode::minPair) r.score = mn;
    else r.score = sum / double(n);
    auto e = extraOf.find(kv.first);
    if (e != extraOf.end()) {
      r.meanWithinPopHet = e->second->meanWithinPopHet;
      r.nAlleles = e->second->nAlleles;
      r.nPopsTyped = e->second->nPopsTyped;
      r.nSamplesTyped = e->second->nSamplesTyped;
    }
    out.push_back(std::move(r));
  }
  // descending by score; pandas' sort_values puts NaN last and is stable, so ties keep
  // the name order the map gave
  std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
    const bool na = std::isnan(a.score), nb = std::isnan(b.score);
    if (na != nb) return nb;
    if (na) return false;
    return a.score > b.score;
  });
  for (size_t i = 0; i < out.size(); ++i) out[i].rank = uint32_t(i + 1);
  return out;
}

std::vector<std::string> selectLoci(const std::vector<RankedLocus>& ranked,
                                    uint32_t nLoci, double minScore,
                                    const std::unordered_set<std::string>& exclude) {
  std::vector<std::string> out;
  for (const auto& r : ranked) {
    if (exclude.count(r.targetName)) continue;
    // a NaN score fails `>=` just as the Python's comparison does, so it is dropped
    if (!std::isnan(minScore) && !(r.score >= minScore)) continue;
    out.push_back(r.targetName);
    if (nLoci && out.size() >= nLoci) break;
  }
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
