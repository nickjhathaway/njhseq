#pragma once
// Applying a geographic level to an ingested reference.
//
// The population axis is not baked into the PMO walk. The walk yields a level-agnostic
// sparse per-sample store; a level is applied afterwards by supplying a
// sample -> population map and re-accumulating, which costs ~10 ms per level on a
// 30,125-sample reference. So country, sub_region, region and continent all come from one
// read, and cross-validation can re-accumulate per fold without re-reading anything.

#include "njhseq/GeoAssign/GeoFreqs.hpp"
#include "njhseq/IO/InputStream.hpp"
#include "njhseq/GeoAssign/GeoRefIngest.hpp"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace njhseq {
namespace geoassign {

/**@brief Reference weight per (population, locus, allele) at one level
 *
 * Alleles are indexed by mhap_id, as the PMO stores them. Converting to a fitted model
 * re-indexes them, because the Python model sorts allele sequences.
 */
struct GeoRefCounts {
  std::string level;
  std::vector<std::string> popName;
  std::vector<std::vector<double>> counts;   /**< per rep target, row-major (pops x haps)*/
  std::vector<uint32_t> hapsPerTarget;
  std::vector<uint32_t> samplesPerPop;
  uint64_t droppedObs = 0;

  [[nodiscard]] double totalMass() const {
    double t = 0;
    for (const auto& c : counts) for (double v : c) t += v;
    return t;
  }
  [[nodiscard]] size_t bytes() const {
    size_t b = 0;
    for (const auto& c : counts) b += c.size() * sizeof(double);
    return b;
  }
  [[nodiscard]] double at(size_t tar, uint32_t pop, uint32_t hap) const {
    return counts[tar][size_t(pop) * hapsPerTarget[tar] + hap];
  }
};

/**@brief Accumulate one level off the sparse store
 *
 * @param popOfSample library_sample_id -> population id, UINT32_MAX where unlabelled
 */
[[nodiscard]] inline GeoRefCounts accumulate(const std::string& level,
                                             const std::vector<Obs>& obs,
                                             const std::vector<uint32_t>& popOfSample,
                                             const std::vector<std::string>& popName,
                                             const std::vector<uint32_t>& hapsPerTarget) {
  GeoRefCounts g;
  g.level = level;
  g.popName = popName;
  g.hapsPerTarget = hapsPerTarget;
  const uint32_t nPops = uint32_t(popName.size());
  g.counts.resize(hapsPerTarget.size());
  for (size_t t = 0; t < hapsPerTarget.size(); ++t)
    g.counts[t].assign(size_t(nPops) * hapsPerTarget[t], 0.0);
  for (const auto& o : obs) {
    const uint32_t p = popOfSample[o.samp];
    if (p == UINT32_MAX) { ++g.droppedObs; continue; }
    g.counts[o.tar][size_t(p) * hapsPerTarget[o.tar] + o.hap] += o.wsaf;
  }
  g.samplesPerPop.assign(nPops, 0);
  std::vector<uint8_t> seen(popOfSample.size(), 0);
  for (const auto& o : obs) seen[o.samp] = 1;
  for (size_t s = 0; s < popOfSample.size(); ++s)
    if (seen[s] && popOfSample[s] != UINT32_MAX) ++g.samplesPerPop[popOfSample[s]];
  return g;
}

/**@brief country -> {level -> label}, from a geo table whose other columns are the levels
 *
 * @param countryOrderOut the countries in the table's row order, when not null. A level
 *        centroid is a plain mean over its countries, so its value depends on the order
 *        they are summed in; preserving the table's order is what lets it agree with the
 *        Python to the bit rather than to a ULP.
 */
[[nodiscard]] inline std::unordered_map<std::string, std::unordered_map<std::string, std::string>>
readGeoMeta(const std::string& path, std::vector<std::string>& levelsOut,
            std::vector<std::string>* countryOrderOut = nullptr) {
  InputStream in{InOptions(bfs::path(path))};
  std::string line;
  std::getline(in, line);
  std::vector<std::string> hdr;
  { std::stringstream ss(line); std::string c;
    while (std::getline(ss, c, '\t')) hdr.push_back(c); }
  for (const auto& h : hdr) if (h != "country") levelsOut.push_back(h);
  std::unordered_map<std::string, std::unordered_map<std::string, std::string>> out;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::vector<std::string> f;
    std::stringstream ss(line); std::string c;
    while (std::getline(ss, c, '\t')) f.push_back(c);
    f.resize(hdr.size());
    std::string country;
    for (size_t i = 0; i < hdr.size(); ++i) if (hdr[i] == "country") country = f[i];
    if (country.empty()) continue;
    if (countryOrderOut) countryOrderOut->push_back(country);
    for (size_t i = 0; i < hdr.size(); ++i)
      if (hdr[i] != "country") out[country][hdr[i]] = f[i];
  }
  return out;
}

/**@brief Map every sample to a population at one level
 *
 * Populations are named in sorted order, which is what the Python model's
 * `sorted(ref[level].unique())` fixes; the scorer and every dump therefore agree on the
 * population index without a name lookup.
 */
inline void buildPopOfSample(
    const RefIngest& h, const std::string& level,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    std::vector<uint32_t>& popOfSample, std::vector<std::string>& popName) {
  std::vector<std::string> labelOf(h.sampleName.size());
  for (size_t s = 0; s < h.sampleName.size(); ++s) {
    const uint32_t sp = h.sampleSpecimen[s];
    if (sp >= h.specimenCountry.size()) continue;
    const std::string& country = h.specimenCountry[sp];
    if (country.empty()) continue;
    if (level == "country") { labelOf[s] = country; continue; }
    auto git = geo.find(country);
    if (git == geo.end()) continue;
    auto lit = git->second.find(level);
    if (lit == git->second.end() || lit->second.empty()) continue;
    labelOf[s] = lit->second;
  }
  popName.clear();
  for (const auto& l : labelOf) if (!l.empty()) popName.push_back(l);
  std::sort(popName.begin(), popName.end());
  popName.erase(std::unique(popName.begin(), popName.end()), popName.end());
  std::unordered_map<std::string, uint32_t> popIds;
  for (size_t i = 0; i < popName.size(); ++i) popIds.emplace(popName[i], uint32_t(i));
  popOfSample.assign(h.sampleName.size(), UINT32_MAX);
  for (size_t s = 0; s < labelOf.size(); ++s)
    if (!labelOf[s].empty()) popOfSample[s] = popIds.at(labelOf[s]);
}

/**@brief Re-index counts into the fitting layer's layout
 *
 * Three things change, each to match the Python model exactly:
 *   - alleles are keyed by sequence and sorted, not kept in mhap_id order
 *   - an allele that survived filtering in no sample is dropped, since the Python counts
 *     frame has no row for it and so it is not in that locus's allele set
 *   - a locus with no data at all, and a population with no data at all, are dropped
 */
[[nodiscard]] inline LevelCounts toLevelCounts(const GeoRefCounts& g, const RefIngest& h) {
  const auto off = h.repTargetOffsets();

  std::vector<uint32_t> keepPop;
  for (uint32_t p = 0; p < g.popName.size(); ++p) {
    double s = 0;
    for (size_t t = 0; t < g.hapsPerTarget.size(); ++t)
      for (uint32_t a = 0; a < g.hapsPerTarget[t]; ++a) s += g.at(t, p, a);
    if (s > 0) keepPop.push_back(p);
  }

  LevelCounts lc;
  lc.level = g.level;
  for (uint32_t p : keepPop) lc.popName.push_back(g.popName[p]);
  const size_t P = keepPop.size();

  for (size_t t = 0; t < g.hapsPerTarget.size(); ++t) {
    std::vector<uint32_t> keepHap;
    for (uint32_t a = 0; a < g.hapsPerTarget[t]; ++a) {
      double s = 0;
      for (uint32_t p : keepPop) s += g.at(t, p, a);
      if (s > 0) keepHap.push_back(a);
    }
    if (keepHap.empty()) continue;
    // sorted by sequence, as the Python model's sorted(unique) allele list is
    std::sort(keepHap.begin(), keepHap.end(), [&](uint32_t x, uint32_t y) {
      return h.repHapSeqs[off[t] + x] < h.repHapSeqs[off[t] + y];
    });

    const uint32_t tid = h.repTargetId[t];
    lc.targetName.push_back(tid < h.targetName.size() ? h.targetName[tid] : "?");
    std::vector<std::string> seqs;
    seqs.reserve(keepHap.size());
    for (uint32_t a : keepHap) seqs.push_back(h.repHapSeqs[off[t] + a]);
    lc.alleleSeq.push_back(std::move(seqs));

    std::vector<double> m(P * keepHap.size(), 0.0);
    for (size_t pi = 0; pi < P; ++pi)
      for (size_t ai = 0; ai < keepHap.size(); ++ai)
        m[pi * keepHap.size() + ai] = g.at(t, keepPop[pi], keepHap[ai]);
    lc.count.push_back(std::move(m));
  }
  return lc;
}

}  // namespace geoassign
}  // namespace njhseq
