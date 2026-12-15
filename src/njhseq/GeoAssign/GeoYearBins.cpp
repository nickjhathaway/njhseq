#include "njhseq/GeoAssign/GeoYearBins.hpp"
#include "njhseq/IO/InputStream.hpp"
#include "njhseq/IO/OutputStream.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace njhseq {
namespace geoassign {

namespace {

constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

/**@brief locus index -> rank in locus-NAME order
 *
 * Every per-locus mean below is taken in this order, because Python groups by the locus
 * name and pandas sorts the groups. Taking the mean in the table's own locus order would
 * agree in value and differ in the last bits for no reason a reader could trace.
 */
std::vector<uint32_t> locusRanks(const AlleleTable& t) {
  std::vector<uint32_t> idx(t.nLoci());
  std::iota(idx.begin(), idx.end(), 0u);
  std::sort(idx.begin(), idx.end(),
            [&](uint32_t a, uint32_t b) { return t.locusName[a] < t.locusName[b]; });
  std::vector<uint32_t> rank(t.nLoci());
  for (uint32_t r = 0; r < idx.size(); ++r) rank[idx[r]] = r;
  return rank;
}

/**@brief mean over the finite entries, NaN when there are none (numpy's nanmean)*/
double nanMean(const std::vector<double>& v) {
  double s = 0;
  uint32_t n = 0;
  for (double x : v) if (std::isfinite(x)) { s += x; ++n; }
  return n ? s / double(n) : NaN;
}

/**@brief numpy's median: the mean of the two middle values at even length*/
double median(std::vector<double> v) {
  if (v.empty()) return NaN;
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

/**@brief Jost's D for one locus from the two sides' squared-frequency sums
 *
 * D = (Ht - Hs) / (1 - Hs) * 2, clipped to [0, 1]; NaN where Hs reaches 1.
 */
double dFromSums(double sa, double sb, double sp) {
  const double hs = 1.0 - 0.5 * (sa + sb);
  const double ht = 1.0 - sp;
  if (!(hs < 1.0)) return NaN;
  double d = (ht - hs) / (1.0 - hs) * 2.0;
  if (!std::isfinite(d)) return NaN;
  return std::min(1.0, std::max(0.0, d));
}

}  // namespace

SepMode sepModeFromName(const std::string& s) {
  if (s == "year_matched") return SepMode::yearMatched;
  if (s == "pooled") return SepMode::pooled;
  throw std::runtime_error("unknown separation mode '" + s + "'");
}
Linkage linkageFromName(const std::string& s) {
  if (s == "complete") return Linkage::complete;
  if (s == "pooled") return Linkage::pooled;
  throw std::runtime_error("unknown linkage '" + s + "'");
}
MergeTest mergeTestFromName(const std::string& s) {
  if (s == "threshold") return MergeTest::threshold;
  if (s == "permutation") return MergeTest::permutation;
  throw std::runtime_error("unknown merge test '" + s + "'");
}
std::string sepModeName(SepMode m) {
  return m == SepMode::yearMatched ? "year_matched" : "pooled";
}
std::string linkageName(Linkage l) { return l == Linkage::complete ? "complete" : "pooled"; }
std::string mergeTestName(MergeTest m) {
  return m == MergeTest::threshold ? "threshold" : "permutation";
}

std::string binLabel(const std::string& unit, const std::vector<int32_t>& years) {
  if (years.empty()) return unit;
  const auto mm = std::minmax_element(years.begin(), years.end());
  const int32_t lo = *mm.first, hi = *mm.second;
  return lo == hi ? unit + "_" + std::to_string(lo)
                  : unit + "_" + std::to_string(lo) + "-" + std::to_string(hi);
}

std::map<int32_t, std::string> BinPlan::mapping() const {
  std::map<int32_t, std::string> out;
  for (const auto& b : bins) {
    const std::string lab = binLabel(unit, b);
    for (int32_t y : b) out[y] = lab;
  }
  return out;
}

double meanJostD(const WeightTable& a, const WeightTable& b, uint32_t minLoci) {
  // per-locus totals on both sides; a locus counts only where both carry mass, which is
  // the outer-join-then-filter the Python does
  std::map<uint32_t, double> ta, tb;
  for (size_t i = 0; i < a.size(); ++i) ta[a.locus[i]] += a.w[i];
  for (size_t i = 0; i < b.size(); ++i) tb[b.locus[i]] += b.w[i];

  // walk both, merged on (locus, allele); either side may be absent, which is a zero
  std::vector<double> d;
  size_t i = 0, j = 0;
  while (i < a.size() || j < b.size()) {
    const uint32_t loc = i < a.size() ? (j < b.size() ? std::min(a.locus[i], b.locus[j])
                                                      : a.locus[i])
                                      : b.locus[j];
    auto ia = ta.find(loc);
    auto ib = tb.find(loc);
    const bool both = ia != ta.end() && ib != tb.end() && ia->second > 0 && ib->second > 0;
    double sa = 0, sb = 0, sp = 0;
    while (i < a.size() || j < b.size()) {
      const bool haveA = i < a.size() && a.locus[i] == loc;
      const bool haveB = j < b.size() && b.locus[j] == loc;
      if (!haveA && !haveB) break;
      double pa = 0, pb = 0;
      if (haveA && haveB && a.allele[i] == b.allele[j]) {
        pa = a.w[i] / ia->second; pb = b.w[j] / ib->second; ++i; ++j;
      } else if (haveA && (!haveB || a.allele[i] < b.allele[j])) {
        if (both) pa = a.w[i] / ia->second;
        ++i;
      } else {
        if (both) pb = b.w[j] / ib->second;
        ++j;
      }
      if (!both) continue;
      sa += pa * pa;
      sb += pb * pb;
      const double m = 0.5 * (pa + pb);
      sp += m * m;
    }
    if (both) d.push_back(dFromSums(sa, sb, sp));
  }
  uint32_t finite = 0;
  for (double x : d) if (std::isfinite(x)) ++finite;
  if (finite < minLoci) return NaN;
  return nanMean(d);
}

PairwiseD pairwiseMeanD(const AlleleTable& ref, const std::vector<std::string>& unitOf) {
  // unit index, sorted by name
  std::set<std::string> names;
  for (size_t s = 0; s < ref.nSamples(); ++s)
    if (!unitOf[s].empty()) names.insert(unitOf[s]);
  PairwiseD out;
  out.unit.assign(names.begin(), names.end());
  const size_t P = out.unit.size();
  out.d.assign(P * P, NaN);
  if (P == 0) return out;
  std::unordered_map<std::string, uint32_t> uid;
  for (uint32_t i = 0; i < P; ++i) uid.emplace(out.unit[i], i);

  // weight per (locus, unit, allele)
  std::map<uint32_t, std::map<uint32_t, std::map<uint32_t, double>>> byLocus;
  for (const auto& o : ref.obs) {
    const auto& u = unitOf[o.samp];
    if (u.empty()) continue;
    byLocus[o.locus][uid[u]][o.allele] += o.wsaf;
  }

  std::vector<double> acc(P * P, 0.0), seen(P * P, 0.0);
  for (const auto& lkv : byLocus) {
    // alleles of this locus, in sequence order
    std::vector<uint32_t> alleles;
    for (const auto& ukv : lkv.second)
      for (const auto& akv : ukv.second) alleles.push_back(akv.first);
    std::sort(alleles.begin(), alleles.end());
    alleles.erase(std::unique(alleles.begin(), alleles.end()), alleles.end());
    std::sort(alleles.begin(), alleles.end(), [&](uint32_t x, uint32_t y) {
      return ref.alleleSeq[x] < ref.alleleSeq[y];
    });
    std::unordered_map<uint32_t, uint32_t> aid;
    for (uint32_t i = 0; i < alleles.size(); ++i) aid.emplace(alleles[i], i);
    const size_t A = alleles.size();

    // M: frequencies per unit
    std::vector<double> M(P * A, 0.0);
    std::vector<char> present(P, 0);
    for (const auto& ukv : lkv.second) {
      double tot = 0;
      for (const auto& akv : ukv.second) tot += akv.second;
      if (!(tot > 0)) continue;
      present[ukv.first] = 1;
      for (const auto& akv : ukv.second)
        M[ukv.first * A + aid[akv.first]] = akv.second / tot;
    }

    // G = M M^T gives every pair's cross term at once
    std::vector<double> s(P, 0.0);
    for (uint32_t p = 0; p < P; ++p) {
      if (!present[p]) continue;
      double acc2 = 0;
      for (size_t a = 0; a < A; ++a) acc2 += M[p * A + a] * M[p * A + a];
      s[p] = acc2;
    }
    for (uint32_t x = 0; x < P; ++x) {
      if (!present[x]) continue;
      for (uint32_t y = x + 1; y < P; ++y) {
        if (!present[y]) continue;
        double g = 0;
        for (size_t a = 0; a < A; ++a) g += M[x * A + a] * M[y * A + a];
        const double hs = 1.0 - 0.5 * (s[x] + s[y]);
        const double ht = 1.0 - 0.25 * (s[x] + 2.0 * g + s[y]);
        double dd = NaN;
        if (hs < 1.0) {
          dd = (ht - hs) / (1.0 - hs) * 2.0;
          dd = std::isfinite(dd) ? std::min(1.0, std::max(0.0, dd)) : NaN;
        }
        if (!std::isfinite(dd)) continue;
        acc[x * P + y] += dd; seen[x * P + y] += 1;
        acc[y * P + x] += dd; seen[y * P + x] += 1;
      }
    }
  }
  for (size_t k = 0; k < P * P; ++k)
    out.d[k] = seen[k] > 0 ? acc[k] / seen[k] : NaN;
  for (size_t p = 0; p < P; ++p) out.d[p * P + p] = NaN;
  return out;
}

std::unordered_map<std::string, double> unitSeparation(
    const AlleleTable& ref, const std::vector<std::string>& unitOf,
    const std::vector<int32_t>& yearOf, SepMode mode, uint32_t minYearN) {
  std::set<std::string> allUnits;
  for (size_t s = 0; s < ref.nSamples(); ++s)
    if (!unitOf[s].empty()) allUnits.insert(unitOf[s]);

  if (mode == SepMode::pooled) {
    const auto pw = pairwiseMeanD(ref, unitOf);
    std::unordered_map<std::string, double> out;
    for (size_t i = 0; i < pw.n(); ++i) {
      double best = NaN;
      for (size_t j = 0; j < pw.n(); ++j) {
        const double v = pw.at(i, j);
        if (std::isfinite(v) && (!std::isfinite(best) || v < best)) best = v;
      }
      out[pw.unit[i]] = std::isfinite(best) ? best : YB_FALLBACK_SEPARATION;
    }
    for (const auto& u : allUnits) out.emplace(u, YB_FALLBACK_SEPARATION);
    return out;
  }

  // year-matched: compare one year of a unit against the SAME year of its neighbours
  std::vector<std::string> keyOf(ref.nSamples());
  for (size_t s = 0; s < ref.nSamples(); ++s) {
    if (unitOf[s].empty() || yearOf[s] == INT32_MIN) continue;
    keyOf[s] = unitOf[s] + " @@ " + std::to_string(yearOf[s]);
  }
  // a unit-year needs enough samples to anchor a comparison
  std::map<std::string, uint32_t> nOfKey;
  {
    std::set<std::pair<std::string, uint32_t>> seenSamp;
    for (const auto& o : ref.obs) {
      if (keyOf[o.samp].empty()) continue;
      if (seenSamp.emplace(keyOf[o.samp], o.samp).second) ++nOfKey[keyOf[o.samp]];
    }
  }
  for (size_t s = 0; s < ref.nSamples(); ++s) {
    if (keyOf[s].empty()) continue;
    auto it = nOfKey.find(keyOf[s]);
    if (it == nOfKey.end() || it->second < minYearN) keyOf[s].clear();
  }
  bool any = false;
  for (const auto& k : keyOf) if (!k.empty()) { any = true; break; }
  std::unordered_map<std::string, double> out;
  if (!any) {
    for (const auto& u : allUnits) out.emplace(u, YB_FALLBACK_SEPARATION);
    return out;
  }

  const auto pw = pairwiseMeanD(ref, keyOf);
  std::vector<std::string> unitPart(pw.n()), yearPart(pw.n());
  for (size_t i = 0; i < pw.n(); ++i) {
    const auto at = pw.unit[i].rfind(" @@ ");
    unitPart[i] = pw.unit[i].substr(0, at);
    yearPart[i] = pw.unit[i].substr(at + 4);
  }
  std::map<std::string, std::vector<double>> byUnit;
  for (const auto& u : allUnits) byUnit[u];
  for (size_t i = 0; i < pw.n(); ++i) {
    double best = NaN;
    for (size_t j = 0; j < pw.n(); ++j) {
      if (yearPart[j] != yearPart[i] || unitPart[j] == unitPart[i]) continue;
      const double v = pw.at(i, j);
      if (std::isfinite(v) && (!std::isfinite(best) || v < best)) best = v;
    }
    if (std::isfinite(best)) byUnit[unitPart[i]].push_back(best);
  }
  for (const auto& kv : byUnit)
    out[kv.first] = kv.second.empty() ? YB_FALLBACK_SEPARATION : median(kv.second);
  return out;
}

namespace {

/**@brief one unit's samples indexed locally, with a per-allele weight list
 *
 * Built once per unit rather than once per candidate pair. Rebuilding per pair was the
 * real cost in the Python: the sparse products are cheap, the filtering around them was
 * not, and it held the GIL so threads could not help.
 */
struct UnitMatrix {
  std::vector<uint32_t> sampleOf;                       /**< local row -> table sample*/
  std::vector<std::vector<std::pair<uint32_t, double>>> row;  /**< local allele, weight*/
  std::vector<uint32_t> locusOfAllele;                  /**< local allele -> locus rank*/
  size_t nAlleles = 0;
};

UnitMatrix buildUnitMatrix(const AlleleTable& ref, const std::vector<uint32_t>& samples,
                           const std::vector<uint32_t>& lrank) {
  UnitMatrix um;
  um.sampleOf = samples;
  std::unordered_map<uint32_t, uint32_t> localRow;
  for (uint32_t i = 0; i < samples.size(); ++i) localRow.emplace(samples[i], i);
  um.row.resize(samples.size());

  // local allele index, ordered by (locus rank, sequence) so every sum in this layer is
  // taken in the same order. An allele belongs to exactly one locus, so one pass records
  // both which alleles occur here and which locus each sits at.
  std::unordered_map<uint32_t, uint32_t> locusOfGlobal;
  for (const auto& o : ref.obs) {
    if (!localRow.count(o.samp)) continue;
    locusOfGlobal.emplace(o.allele, lrank[o.locus]);
  }
  std::vector<uint32_t> globals;
  globals.reserve(locusOfGlobal.size());
  for (const auto& kv : locusOfGlobal) globals.push_back(kv.first);
  std::sort(globals.begin(), globals.end(), [&](uint32_t x, uint32_t y) {
    const uint32_t lx = locusOfGlobal[x], ly = locusOfGlobal[y];
    if (lx != ly) return lx < ly;
    return ref.alleleSeq[x] < ref.alleleSeq[y];
  });
  std::unordered_map<uint32_t, uint32_t> aid;
  for (uint32_t i = 0; i < globals.size(); ++i) aid.emplace(globals[i], i);
  um.nAlleles = globals.size();
  um.locusOfAllele.assign(um.nAlleles, 0);
  for (uint32_t i = 0; i < globals.size(); ++i)
    um.locusOfAllele[i] = locusOfGlobal[globals[i]];
  for (const auto& o : ref.obs) {
    auto it = localRow.find(o.samp);
    if (it == localRow.end()) continue;
    um.row[it->second].emplace_back(aid[o.allele], o.wsaf);
  }
  // one row may hold several entries for one allele only if the table were unprepared;
  // keep each row ordered so the per-permutation accumulation is deterministic
  for (auto& r : um.row) std::sort(r.begin(), r.end());
  return um;
}

/**@brief mean Jost's D between two count vectors over a unit's local alleles
 *
 * No minimum-loci guard, matching the Python's batch estimator: the null is drawn from
 * the same pair the observed value came from, so a guard would have to apply to both.
 */
double meanDFromVectors(const std::vector<double>& ca, const std::vector<double>& cb,
                        const UnitMatrix& um) {
  std::map<uint32_t, std::pair<double, double>> tot;
  for (size_t a = 0; a < um.nAlleles; ++a) {
    if (ca[a] == 0 && cb[a] == 0) continue;
    auto& t = tot[um.locusOfAllele[a]];
    t.first += ca[a];
    t.second += cb[a];
  }
  std::map<uint32_t, std::array<double, 3>> acc;   // sa, sb, sp
  for (size_t a = 0; a < um.nAlleles; ++a) {
    const uint32_t l = um.locusOfAllele[a];
    auto it = tot.find(l);
    if (it == tot.end() || !(it->second.first > 0) || !(it->second.second > 0)) continue;
    const double pa = ca[a] / it->second.first, pb = cb[a] / it->second.second;
    auto& s = acc[l];
    s[0] += pa * pa;
    s[1] += pb * pb;
    const double m = 0.5 * (pa + pb);
    s[2] += m * m;
  }
  std::vector<double> d;
  for (const auto& kv : acc) d.push_back(dFromSums(kv.second[0], kv.second[1], kv.second[2]));
  return nanMean(d);
}

}  // namespace

std::vector<double> permutationDNull(const AlleleTable& ref,
                                     const std::vector<uint32_t>& samples, uint32_t nA,
                                     uint32_t nB, uint32_t nPerm, uint64_t seed,
                                     const std::vector<std::vector<uint32_t>>* perms) {
  const auto lrank = locusRanks(ref);
  const auto um = buildUnitMatrix(ref, samples, lrank);
  const uint32_t n = uint32_t(um.sampleOf.size());
  if (nA + nB > n) return {};

  std::vector<uint32_t> pick(n);
  std::iota(pick.begin(), pick.end(), 0u);
  std::mt19937_64 rng(seed);
  std::vector<double> out;
  const uint32_t draws = perms ? uint32_t(perms->size()) : nPerm;
  std::vector<double> ca(um.nAlleles), cb(um.nAlleles);
  for (uint32_t k = 0; k < draws; ++k) {
    const std::vector<uint32_t>* order = nullptr;
    if (perms) order = &(*perms)[k];
    else { std::shuffle(pick.begin(), pick.end(), rng); order = &pick; }
    std::fill(ca.begin(), ca.end(), 0.0);
    std::fill(cb.begin(), cb.end(), 0.0);
    for (uint32_t i = 0; i < nA; ++i)
      for (const auto& e : um.row[(*order)[i]]) ca[e.first] += e.second;
    for (uint32_t i = nA; i < nA + nB; ++i)
      for (const auto& e : um.row[(*order)[i]]) cb[e.first] += e.second;
    const double d = meanDFromVectors(ca, cb, um);
    if (std::isfinite(d)) out.push_back(d);
  }
  return out;
}

BinPlan collapseUnitYears(const AlleleTable& ref, const std::vector<uint32_t>& unitSamples,
                          const std::vector<int32_t>& yearOf, const std::string& unit,
                          double threshold, double separation, const YearBinPars& pars) {
  const auto lrank = locusRanks(ref);
  std::vector<char> inUnit(ref.nSamples(), 0);
  for (uint32_t s : unitSamples) inUnit[s] = 1;

  // per-year weight tables and sample counts
  std::map<int32_t, std::map<uint64_t, double>> raw;
  std::map<int32_t, std::set<uint32_t>> sampsOfYear;
  for (const auto& o : ref.obs) {
    if (!inUnit[o.samp]) continue;
    const int32_t y = yearOf[o.samp];
    if (y == INT32_MIN) continue;
    raw[y][(uint64_t(lrank[o.locus]) << 32) | uint64_t(o.allele)] += o.wsaf;
    sampsOfYear[y].insert(o.samp);
  }
  std::vector<int32_t> years;
  std::vector<WeightTable> perYear;
  for (const auto& kv : raw) {
    years.push_back(kv.first);
    // the key packs (locus rank << 32 | allele index), so the map already iterates in
    // the order meanJostD's merge-join needs. Sorting by allele SEQUENCE here instead
    // made the sort order disagree with the join's comparison, which silently mismatched
    // alleles and produced a plausible but wrong D.
    WeightTable wt;
    wt.locus.reserve(kv.second.size());
    for (const auto& e : kv.second) {
      wt.locus.push_back(uint32_t(e.first >> 32));
      wt.allele.push_back(uint32_t(e.first & 0xFFFFFFFF));
      wt.w.push_back(e.second);
    }
    perYear.push_back(std::move(wt));
  }

  BinPlan plan;
  plan.unit = unit;
  plan.threshold = threshold;
  plan.separation = separation;
  const size_t K = years.size();
  if (K < 2) {
    for (int32_t y : years) plan.bins.push_back({y});
    return plan;
  }

  // year-by-year distances once; complete linkage reads them directly
  std::vector<double> pairD;
  if (pars.linkage == Linkage::complete) {
    pairD.assign(K * K, NaN);
    for (size_t x = 0; x < K; ++x)
      for (size_t y = x + 1; y < K; ++y)
        pairD[x * K + y] = pairD[y * K + x] = meanJostD(perYear[x], perYear[y]);
  }

  auto poolOf = [&](const std::vector<size_t>& g) {
    std::map<uint64_t, double> m;
    for (size_t i : g)
      for (size_t k = 0; k < perYear[i].size(); ++k)
        m[(uint64_t(perYear[i].locus[k]) << 32) | uint64_t(perYear[i].allele[k])] +=
            perYear[i].w[k];
    WeightTable wt;
    wt.locus.reserve(m.size());
    for (const auto& e : m) {
      wt.locus.push_back(uint32_t(e.first >> 32));
      wt.allele.push_back(uint32_t(e.first & 0xFFFFFFFF));
      wt.w.push_back(e.second);
    }
    return wt;
  };

  auto between = [&](const std::vector<size_t>& ga, const std::vector<size_t>& gb) {
    if (pars.linkage == Linkage::complete) {
      double best = NaN;
      for (size_t x : ga)
        for (size_t y : gb) {
          const double v = pairD[x * K + y];
          if (std::isfinite(v) && (!std::isfinite(best) || v > best)) best = v;
        }
      return best;   // complete linkage: the WORST pair decides
    }
    return meanJostD(poolOf(ga), poolOf(gb));
  };

  // the permutation test needs the unit's sample matrix, built once
  UnitMatrix um;
  std::map<int32_t, std::vector<uint32_t>> rowsOfYear;
  if (pars.mergeTest == MergeTest::permutation) {
    std::vector<uint32_t> ordered;
    for (const auto& kv : sampsOfYear)
      for (uint32_t s : kv.second) ordered.push_back(s);
    std::sort(ordered.begin(), ordered.end(), [&](uint32_t a, uint32_t b) {
      return ref.sampleName[a] < ref.sampleName[b];
    });
    um = buildUnitMatrix(ref, ordered, lrank);
    std::unordered_map<uint32_t, uint32_t> localRow;
    for (uint32_t i = 0; i < ordered.size(); ++i) localRow.emplace(ordered[i], i);
    for (const auto& kv : sampsOfYear)
      for (uint32_t s : kv.second) rowsOfYear[kv.first].push_back(localRow[s]);
  }

  std::vector<std::vector<size_t>> groups;
  for (size_t i = 0; i < K; ++i) groups.push_back({i});

  auto sizeOf = [&](const std::vector<size_t>& g) {
    uint32_t n = 0;
    for (size_t i : g) n += uint32_t(sampsOfYear[years[i]].size());
    return n;
  };
  auto yearsOf = [&](const std::vector<size_t>& g) {
    std::vector<int32_t> ys;
    for (size_t i : g) ys.push_back(years[i]);
    return ys;
  };

  while (groups.size() > 1) {
    std::vector<double> gd(groups.size() - 1);
    for (size_t k = 0; k + 1 < groups.size(); ++k) gd[k] = between(groups[k], groups[k + 1]);
    std::vector<size_t> finite;
    for (size_t k = 0; k < gd.size(); ++k) if (std::isfinite(gd[k])) finite.push_back(k);
    if (finite.empty()) break;

    size_t j = 0;
    double d = NaN;
    // undersized bins merge first, whatever their differentiation
    size_t small = groups.size();
    for (size_t k = 0; k < groups.size(); ++k)
      if (sizeOf(groups[k]) < pars.minBinN) { small = k; break; }

    if (small < groups.size()) {
      j = small + 1 == groups.size() ? small - 1 : small;
      d = j < gd.size() ? gd[j] : NaN;
    } else if (pars.mergeTest == MergeTest::permutation) {
      // merge the adjacent pair least distinguishable from one population
      bool have = false;
      double bestP = 0;
      for (size_t k : finite) {
        std::vector<uint32_t> ia, ib;
        for (int32_t y : yearsOf(groups[k]))
          ia.insert(ia.end(), rowsOfYear[y].begin(), rowsOfYear[y].end());
        for (int32_t y : yearsOf(groups[k + 1]))
          ib.insert(ib.end(), rowsOfYear[y].begin(), rowsOfYear[y].end());
        std::vector<uint32_t> pool = ia;
        pool.insert(pool.end(), ib.begin(), ib.end());
        std::vector<uint32_t> poolSamples;
        poolSamples.reserve(pool.size());
        for (uint32_t r : pool) poolSamples.push_back(um.sampleOf[r]);
        const auto nul = permutationDNull(ref, poolSamples, uint32_t(ia.size()),
                                          uint32_t(ib.size()), pars.nPerm, pars.seed,
                                          pars.suppliedPerms);
        // p = how often a random split of the pooled pair looks this different
        double pv = 0;
        if (!nul.empty()) {
          uint32_t ge = 0;
          for (double x : nul) if (x >= gd[k]) ++ge;
          pv = double(ge) / double(nul.size());
        }
        if (!have || pv > bestP) { have = true; bestP = pv; j = k; d = gd[k]; }
      }
      if (bestP <= pars.permAlpha) break;
    } else {
      j = finite.front();
      d = gd[j];
      for (size_t k : finite) if (gd[k] < d) { d = gd[k]; j = k; }
      if (d >= threshold) break;
    }

    plan.merges.emplace_back(binLabel(unit, yearsOf(groups[j])),
                             binLabel(unit, yearsOf(groups[j + 1])), d);
    groups[j].insert(groups[j].end(), groups[j + 1].begin(), groups[j + 1].end());
    groups.erase(groups.begin() + long(j) + 1);
  }

  for (const auto& g : groups) plan.bins.push_back(yearsOf(g));
  return plan;
}

std::map<std::string, BinPlan> planYearBins(const AlleleTable& ref,
                                            const std::vector<std::string>& unitOf,
                                            const std::vector<int32_t>& yearOf,
                                            const YearBinPars& pars) {
  const bool fixed = std::isfinite(pars.fixedD);
  std::unordered_map<std::string, double> sep;
  if (!fixed) sep = unitSeparation(ref, unitOf, yearOf, pars.sepMode, pars.minYearMatchN);

  std::map<std::string, std::vector<uint32_t>> samplesOf;
  for (uint32_t s = 0; s < ref.nSamples(); ++s)
    if (!unitOf[s].empty()) samplesOf[unitOf[s]].push_back(s);

  std::vector<std::string> units;
  for (const auto& kv : samplesOf) units.push_back(kv.first);
  std::vector<BinPlan> plans(units.size());

  auto one = [&](size_t i) {
    const auto& u = units[i];
    auto it = sep.find(u);
    const double s = it == sep.end() ? YB_FALLBACK_SEPARATION : it->second;
    const double thr = fixed ? pars.fixedD : std::max(pars.minD, pars.alpha * s);
    plans[i] = collapseUnitYears(ref, samplesOf[u], yearOf, u, thr, s, pars);
  };

  // units are independent, so threads need no payload at all
  const uint32_t nThreads = std::max(1u, std::min<uint32_t>(
      pars.nJobs ? pars.nJobs : std::thread::hardware_concurrency(),
      uint32_t(units.size())));
  if (nThreads <= 1) {
    for (size_t i = 0; i < units.size(); ++i) one(i);
  } else {
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (uint32_t t = 0; t < nThreads; ++t)
      pool.emplace_back([&] { for (size_t i = next++; i < units.size(); i = next++) one(i); });
    for (auto& th : pool) th.join();
  }
  std::map<std::string, BinPlan> out;
  for (size_t i = 0; i < units.size(); ++i) out.emplace(units[i], std::move(plans[i]));
  return out;
}

std::map<std::string, std::string> applyYearBinsToLabels(
    const AlleleTable& ref, std::vector<std::string>& labelOf,
    const std::vector<int32_t>& yearOf, const std::string& level,
    const std::map<std::string, BinPlan>* plans, const YearBinPars& pars,
    bool keepUnbinned) {
  // fewer than two distinct years is nothing to bin
  std::set<int32_t> years;
  for (size_t s = 0; s < labelOf.size(); ++s)
    if (!labelOf[s].empty() && yearOf[s] != INT32_MIN) years.insert(yearOf[s]);
  if (years.size() < 2) return {};

  std::map<std::string, BinPlan> made;
  if (!plans) {
    made = planYearBins(ref, labelOf, yearOf, pars);
    plans = &made;
  }
  std::map<std::pair<std::string, int32_t>, std::string> lookup;
  for (const auto& kv : *plans)
    for (const auto& m : kv.second.mapping()) lookup[{kv.first, m.first}] = m.second;

  std::map<std::string, std::string> back;
  for (size_t s = 0; s < labelOf.size(); ++s) {
    if (labelOf[s].empty()) continue;
    const std::string unit = labelOf[s];
    bool binned = false;
    std::string lab = unit;
    if (yearOf[s] != INT32_MIN) {
      auto it = lookup.find({unit, yearOf[s]});
      if (it != lookup.end()) { lab = it->second; binned = true; }
    }
    if (!binned && !keepUnbinned) {
      // Dropped, not kept under the plain unit name. A sample the binning could not place
      // -- no collection year, or a year the plan does not cover -- would otherwise form a
      // population of its own holding whatever eras happened to lack a date. That is a
      // mixed-era grab-bag with correspondingly diffuse frequencies, which is the shape
      // that attracts calls it has not earned, and it sits alongside its own place's
      // proper bins competing with them.
      labelOf[s].clear();
      continue;
    }
    labelOf[s] = lab;
    back[lab] = unit;
  }
  (void)level;
  return back;
}

std::vector<MembershipRow> binMembership(
    const std::map<std::string, BinPlan>& plans, const std::string& level,
    const std::map<std::pair<std::string, int32_t>, uint32_t>& counts) {
  std::vector<MembershipRow> rows;
  for (const auto& kv : plans) {
    for (const auto& members : kv.second.bins) {
      const std::string lab = binLabel(kv.first, members);
      std::vector<int32_t> ys = members;
      std::sort(ys.begin(), ys.end());
      for (int32_t y : ys) {
        MembershipRow r;
        r.level = level;
        r.unit = kv.first;
        r.bin = lab;
        r.year = y;
        r.yearsInBin = uint32_t(members.size());
        auto c = counts.find({kv.first, y});
        r.nSamples = c == counts.end() ? 0 : c->second;
        r.nearestUnitD = kv.second.separation;
        r.threshold = kv.second.threshold;
        rows.push_back(std::move(r));
      }
    }
  }
  return rows;
}

std::vector<SummaryRow> planSummary(const std::map<std::string, BinPlan>& plans) {
  std::vector<SummaryRow> rows;
  for (const auto& kv : plans) {
    SummaryRow r;
    r.unit = kv.first;
    for (const auto& b : kv.second.bins) r.nYears += uint32_t(b.size());
    r.nBins = uint32_t(kv.second.bins.size());
    r.nearestUnitD = kv.second.separation;
    r.threshold = kv.second.threshold;
    std::ostringstream os;
    bool first = true;
    for (const auto& b : kv.second.bins) {
      const std::string lab = binLabel(kv.first, b);
      os << (first ? "" : "; ") << lab.substr(kv.first.size() + 1);
      first = false;
    }
    r.bins = os.str();
    rows.push_back(std::move(r));
  }
  return rows;
}

void savePlans(const std::map<std::string, std::map<std::string, BinPlan>>& byLevel,
               const OutOptions& outOpts,
               const std::map<std::string, std::string>& provenance) {
  nlohmann::json doc;
  doc["provenance"] = nlohmann::json::object();
  for (const auto& kv : provenance) doc["provenance"][kv.first] = kv.second;
  doc["levels"] = nlohmann::json::object();
  for (const auto& lv : byLevel) {
    auto& l = doc["levels"][lv.first];
    l = nlohmann::json::object();
    for (const auto& uk : lv.second) {
      auto& u = l[uk.first];
      u["bins"] = nlohmann::json::array();
      for (const auto& b : uk.second.bins) u["bins"].push_back(b);
      u["threshold"] = uk.second.threshold;
      u["separation"] = uk.second.separation;
    }
  }
  OutputStream os{outOpts};
  os << doc.dump(1) << "\n";
}

std::map<std::string, std::map<std::string, BinPlan>> loadPlans(
    const std::string& fnp, std::map<std::string, std::string>* provenanceOut) {
  InputStream in{InOptions(bfs::path(fnp))};
  nlohmann::json doc;
  in >> doc;
  std::map<std::string, std::map<std::string, BinPlan>> out;
  if (provenanceOut && doc.contains("provenance"))
    for (auto it = doc["provenance"].begin(); it != doc["provenance"].end(); ++it)
      (*provenanceOut)[it.key()] = it.value().is_string()
                                       ? it.value().get<std::string>()
                                       : it.value().dump();
  if (!doc.contains("levels")) return out;
  for (auto lv = doc["levels"].begin(); lv != doc["levels"].end(); ++lv)
    for (auto u = lv.value().begin(); u != lv.value().end(); ++u) {
      BinPlan p;
      p.unit = u.key();
      for (const auto& b : u.value()["bins"])
        p.bins.push_back(b.get<std::vector<int32_t>>());
      p.threshold = u.value()["threshold"].get<double>();
      p.separation = u.value()["separation"].get<double>();
      out[lv.key()].emplace(u.key(), std::move(p));
    }
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
