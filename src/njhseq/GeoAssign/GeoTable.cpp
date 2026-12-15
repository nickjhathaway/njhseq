#include "njhseq/GeoAssign/GeoTable.hpp"

#include "njhseq/IO/InputStream.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <stdexcept>

namespace njhseq {
namespace geoassign {

namespace {

/**@brief intern a string, returning its index
 */
uint32_t intern(std::vector<std::string>& v,
                std::unordered_map<std::string, uint32_t>& ids, const std::string& s) {
  auto it = ids.find(s);
  if (it != ids.end()) return it->second;
  const uint32_t id = uint32_t(v.size());
  v.push_back(s);
  ids.emplace(s, id);
  return id;
}

std::vector<std::string> splitTab(const std::string& line) {
  std::vector<std::string> f;
  size_t start = 0;
  while (true) {
    const size_t tab = line.find('\t', start);
    if (tab == std::string::npos) { f.push_back(line.substr(start)); break; }
    f.push_back(line.substr(start, tab - start));
    start = tab + 1;
  }
  if (!f.empty() && !f.back().empty() && f.back().back() == '\r') f.back().pop_back();
  return f;
}

size_t colIndex(const std::vector<std::string>& hdr, const std::string& want,
                const std::string& fnp) {
  for (size_t i = 0; i < hdr.size(); ++i) if (hdr[i] == want) return i;
  std::string have;
  for (const auto& h : hdr) { if (!have.empty()) have += ", "; have += h; }
  throw std::runtime_error(fnp + " has no column '" + want + "'; it has: " + have);
}

}  // namespace

AlleleTable readAlleleTable(const std::string& fnp, const AlleleTableCols& cols) {
  // njhseq's reader decides gzip from the .gz suffix, where the raw zlib reader this
  // replaced sniffed the magic bytes: a gzipped table under a name that does not end
  // .gz used to be read and now is not. Every other reader in the tree behaves this
  // way, and in exchange a missing file and "" for stdin are handled here too.
  InputStream in{InOptions(bfs::path(fnp))};
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error(fnp + " is empty");
  const auto hdr = splitTab(line);
  const size_t si = colIndex(hdr, cols.sample, fnp);
  const size_t li = colIndex(hdr, cols.locus, fnp);
  const size_t ai = colIndex(hdr, cols.allele, fnp);
  const size_t ri = colIndex(hdr, cols.reads, fnp);
  const size_t need = std::max(std::max(si, li), std::max(ai, ri));

  AlleleTable t;
  t.hasReads = true;
  std::unordered_map<std::string, uint32_t> sampIds, locusIds, alleleIds;
  std::string key;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    const auto f = splitTab(line);
    if (f.size() <= need) continue;
    const uint32_t s = intern(t.sampleName, sampIds, f[si]);
    const uint32_t l = intern(t.locusName, locusIds, f[li]);
    // an allele is interned per locus: the same sequence at two loci is two alleles
    key.assign(f[li]).append(1, '\t').append(f[ai]);
    auto ait = alleleIds.find(key);
    uint32_t a;
    if (ait == alleleIds.end()) {
      a = uint32_t(t.alleleSeq.size());
      t.alleleSeq.push_back(f[ai]);
      alleleIds.emplace(key, a);
    } else {
      a = ait->second;
    }
    t.obs.push_back(AlleleObs{s, l, a, std::strtod(f[ri].c_str(), nullptr), 0.0});
  }
  return t;
}

AlleleTable loadAlleleTableOrPmo(const std::string& fnp, std::string* kindOut,
                                 SampleMeta* metaOut, const AlleleTableCols& cols,
                                 uint32_t minReads, double minWsaf) {
  if (njh::endsWith(fnp, ".json") || njh::endsWith(fnp, ".json.gz")) {
    RefIngest h;
    h.minReads = minReads;
    h.minWsaf = minWsaf;
    h.walk(bfs::path(fnp));
    if (nullptr != kindOut) *kindOut = "PMO";
    if (nullptr != metaOut) *metaOut = sampleMetaFromPmo(h);
    return alleleTableFromPmo(h);
  }
  if (nullptr != kindOut) *kindOut = "allele table";
  // a flat table carries no metadata at all; left empty rather than part-filled, so the
  // caller can tell "this file says nothing" from "this file says nothing about sample X"
  if (nullptr != metaOut) *metaOut = SampleMeta{};
  auto t = readAlleleTable(fnp, cols);
  prepare(t, minReads, minWsaf);
  return t;
}

SampleMeta readSampleMeta(const std::string& fnp) {
  InputStream in{InOptions(bfs::path(fnp))};
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error(fnp + " is empty");
  const auto hdr = splitTab(line);
  const size_t si = colIndex(hdr, "library_sample_name", fnp);
  const size_t ci = colIndex(hdr, "country", fnp);
  size_t yi = hdr.size();
  for (size_t i = 0; i < hdr.size(); ++i) if (hdr[i] == "collection_year") yi = i;

  SampleMeta out;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    auto f = splitTab(line);
    f.resize(hdr.size());
    if (f[si].empty()) continue;
    out.country[f[si]] = f[ci];
    if (yi < hdr.size() && !f[yi].empty()) {
      // a year that will not parse is left out rather than fatal: the sample simply
      // cannot take part in year binning
      try { out.year[f[si]] = int32_t(std::stod(f[yi])); } catch (...) {}
    }
  }
  return out;
}

SampleMeta sampleMetaFromPmo(const RefIngest& h) {
  SampleMeta out;
  for (size_t i = 0; i < h.sampleName.size(); ++i) {
    const uint32_t spec = i < h.sampleSpecimen.size() ? h.sampleSpecimen[i] : 0;
    if (spec >= h.specimenCountry.size()) continue;   // a sample pointing at no specimen
    const std::string& country = h.specimenCountry[spec];
    if (!country.empty()) out.country[h.sampleName[i]] = country;
    if (spec < h.specimenYear.size() && !h.specimenYear[spec].empty()) {
      // same rule as the TSV path: an unparseable year is simply not a year
      try { out.year[h.sampleName[i]] = int32_t(std::stod(h.specimenYear[spec])); }
      catch (...) {}
    }
  }
  return out;
}

AlleleTable alleleTableFromPmo(const RefIngest& h) {
  const auto off = h.repTargetOffsets();
  AlleleTable t;
  t.hasReads = false;          // the ingest keeps wsaf, not reads
  t.sampleName = h.sampleName;
  std::unordered_map<std::string, uint32_t> locusIds, alleleIds;
  std::string key;
  t.obs.reserve(h.obs.size());
  for (const auto& o : h.obs) {
    const uint32_t tid = h.repTargetId[o.tar];
    const std::string& ln = tid < h.targetName.size() ? h.targetName[tid] : "?";
    const std::string& sq = h.repHapSeqs[off[o.tar] + o.hap];
    const uint32_t l = intern(t.locusName, locusIds, ln);
    key.assign(ln).append(1, '\t').append(sq);
    auto ait = alleleIds.find(key);
    uint32_t a;
    if (ait == alleleIds.end()) {
      a = uint32_t(t.alleleSeq.size());
      t.alleleSeq.push_back(sq);
      alleleIds.emplace(key, a);
    } else {
      a = ait->second;
    }
    // the ingest already filtered and renormalised; reads are not carried through it,
    // so wsaf is the quantity of record here
    t.obs.push_back(AlleleObs{o.samp, l, a, 0.0, o.wsaf});
  }
  return t;
}

void prepare(AlleleTable& t, uint32_t minReads, double minWsaf,
             const std::vector<std::string>& dropLoci) {
  // sum duplicate (sample, locus, allele) rows
  std::unordered_map<uint64_t, size_t> at;
  std::vector<AlleleObs> merged;
  merged.reserve(t.obs.size());
  for (const auto& o : t.obs) {
    const uint64_t k = (uint64_t(o.samp) << 32) | uint64_t(o.allele);
    auto it = at.find(k);
    if (it == at.end()) {
      at.emplace(k, merged.size());
      merged.push_back(o);
    } else {
      merged[it->second].reads += o.reads;
    }
  }

  // total reads per (sample, locus)
  std::unordered_map<uint64_t, double> total;
  for (const auto& o : merged)
    total[(uint64_t(o.samp) << 32) | uint64_t(o.locus)] += o.reads;

  std::vector<char> drop(t.nLoci(), 0);
  for (const auto& d : dropLoci)
    for (size_t l = 0; l < t.locusName.size(); ++l)
      if (t.locusName[l] == d) drop[l] = 1;

  // wsaf, then drop weak alleles
  std::vector<AlleleObs> kept;
  kept.reserve(merged.size());
  for (auto o : merged) {
    if (drop[o.locus]) continue;
    const double tot = total[(uint64_t(o.samp) << 32) | uint64_t(o.locus)];
    if (tot <= 0.0) continue;
    o.wsaf = o.reads / tot;
    if (o.reads < double(minReads) || o.wsaf < minWsaf) continue;
    kept.push_back(o);
  }

  // renormalise what survived, so wsaf sums to 1 per (sample, locus) again
  std::unordered_map<uint64_t, double> keptMass;
  for (const auto& o : kept)
    keptMass[(uint64_t(o.samp) << 32) | uint64_t(o.locus)] += o.wsaf;
  for (auto& o : kept) {
    const double m = keptMass[(uint64_t(o.samp) << 32) | uint64_t(o.locus)];
    if (m > 0.0) o.wsaf /= m;
  }
  t.obs = std::move(kept);
}

void restrictPanel(AlleleTable& ref, AlleleTable& test,
                   const std::vector<std::string>& keepLoci) {
  std::unordered_map<std::string, bool> keep;
  for (const auto& k : keepLoci) keep.emplace(k, true);

  std::unordered_map<std::string, bool> inRef, inTest;
  for (const auto& o : ref.obs)  inRef.emplace(ref.locusName[o.locus], true);
  for (const auto& o : test.obs) inTest.emplace(test.locusName[o.locus], true);

  std::unordered_map<std::string, bool> shared;
  for (const auto& kv : inTest) {
    if (!inRef.count(kv.first)) continue;
    if (!keepLoci.empty() && !keep.count(kv.first)) continue;
    shared.emplace(kv.first, true);
  }
  if (shared.empty())
    throw std::runtime_error("no target_name overlap between reference and test panels");

  auto cut = [&shared](AlleleTable& t) {
    std::vector<AlleleObs> kept;
    kept.reserve(t.obs.size());
    for (const auto& o : t.obs)
      if (shared.count(t.locusName[o.locus])) kept.push_back(o);
    t.obs = std::move(kept);
  };
  cut(ref);
  cut(test);
}

Overlap alleleOverlap(const AlleleTable& ref, const AlleleTable& test) {
  std::unordered_map<std::string, bool> refLoci, testLoci;
  for (const auto& o : ref.obs)  refLoci.emplace(ref.locusName[o.locus], true);
  for (const auto& o : test.obs) testLoci.emplace(test.locusName[o.locus], true);

  std::unordered_map<std::string, bool> refPairs;
  std::string key;
  for (const auto& o : ref.obs) {
    key.assign(ref.locusName[o.locus]).append(1, '\t').append(ref.seqOf(o));
    refPairs.emplace(key, true);
  }

  Overlap ov;
  ov.refLoci = refLoci.size();
  ov.testLoci = testLoci.size();
  for (const auto& kv : testLoci) if (refLoci.count(kv.first)) ++ov.sharedLoci;

  // distinct (locus, allele) pairs of the test, on shared loci only
  std::unordered_map<std::string, bool> seen;
  double wsafTot = 0.0, wsafHit = 0.0;
  for (const auto& o : test.obs) {
    const std::string& ln = test.locusName[o.locus];
    if (!refLoci.count(ln)) continue;
    key.assign(ln).append(1, '\t').append(test.seqOf(o));
    const bool hit = refPairs.count(key) > 0;
    wsafTot += o.wsaf;
    if (hit) wsafHit += o.wsaf;
    if (seen.emplace(key, true).second) {
      ++ov.testAlleles;
      if (hit) ++ov.matchedAlleles;
    }
  }
  ov.matchedFrac = ov.testAlleles ? double(ov.matchedAlleles) / double(ov.testAlleles) : 0.0;
  ov.matchedWsafFrac = wsafTot > 0.0 ? wsafHit / wsafTot : 0.0;
  return ov;
}

uint64_t applyTrim(AlleleTable& t, uint32_t front, uint32_t back, uint32_t minReads,
                   double minWsaf) {
  if (front == 0 && back == 0) return 0;
  const size_t before = t.alleleSeq.size();

  // re-intern the trimmed sequences; a sequence with nothing left becomes the empty
  // allele rather than vanishing, so a sample's wsaf still sums to 1
  std::vector<std::string> newSeq;
  std::unordered_map<std::string, uint32_t> newIds;
  std::vector<uint32_t> remap(t.alleleSeq.size(), UINT32_MAX);
  std::string key;
  for (const auto& o : t.obs) {
    if (remap[o.allele] != UINT32_MAX) continue;
    const std::string& s = t.alleleSeq[o.allele];
    const std::string cut = s.size() > size_t(front) + size_t(back)
                                ? s.substr(front, s.size() - front - back)
                                : std::string();
    key.assign(t.locusName[o.locus]).append(1, '\t').append(cut);
    auto it = newIds.find(key);
    if (it == newIds.end()) {
      remap[o.allele] = uint32_t(newSeq.size());
      newIds.emplace(key, remap[o.allele]);
      newSeq.push_back(cut);
    } else {
      remap[o.allele] = it->second;
    }
  }

  // merge the observations the trim collapsed together
  std::unordered_map<uint64_t, size_t> at;
  std::vector<AlleleObs> merged;
  merged.reserve(t.obs.size());
  for (auto o : t.obs) {
    o.allele = remap[o.allele];
    const uint64_t k = (uint64_t(o.samp) << 32) | uint64_t(o.allele);
    auto it = at.find(k);
    if (it == at.end()) {
      at.emplace(k, merged.size());
      merged.push_back(o);
    } else {
      merged[it->second].reads += o.reads;
      merged[it->second].wsaf  += o.wsaf;
    }
  }
  t.alleleSeq = std::move(newSeq);
  t.obs = std::move(merged);

  // with reads, recompute wsaf and re-filter from them; without, the summed wsaf above
  // is already exactly right (see the header)
  if (t.hasReads) prepare(t, minReads, minWsaf);
  return before > t.alleleSeq.size() ? before - t.alleleSeq.size() : 0;
}

TrimResult detectTrim(AlleleTable& ref, AlleleTable& test, const TrimPars& pars,
                      uint32_t minReads, double minWsaf) {
  TrimResult r;
  r.baselineRate = alleleOverlap(ref, test).matchedFrac;
  r.bestRate = r.baselineRate;

  // median length difference across shared loci: a direction hint, nothing more. With
  // variable-length haplotypes its magnitude says nothing, but its sign is informative.
  {
    std::unordered_map<std::string, std::vector<double>> rl, tl;
    for (const auto& o : ref.obs)  rl[ref.locusName[o.locus]].push_back(double(ref.seqOf(o).size()));
    for (const auto& o : test.obs) tl[test.locusName[o.locus]].push_back(double(test.seqOf(o).size()));
    std::vector<double> diffs;
    auto med = [](std::vector<double>& v) {
      std::sort(v.begin(), v.end());
      return v.empty() ? 0.0 : v[v.size() / 2];
    };
    for (auto& kv : rl) {
      auto it = tl.find(kv.first);
      if (it == tl.end()) continue;
      diffs.push_back(med(kv.second) - med(it->second));
    }
    r.medianLenDiff = med(diffs);
  }

  if (r.baselineRate >= pars.goodEnough) {
    r.note = "untrimmed match rate is already good; no trim searched";
    return r;
  }
  r.searched = true;

  // (1,1) first: elucidatornf trims one base off each end of the insert by default
  std::vector<std::pair<uint32_t, uint32_t>> cands{{1, 1}, {1, 0}, {0, 1}};
  if (pars.maxOffset >= 2) cands.insert(cands.end(), {{2, 2}, {2, 0}, {0, 2}, {2, 1}, {1, 2}});

  double bestRate = r.baselineRate;
  uint32_t bestF = 0, bestB = 0;
  bool bestToRef = true;
  for (const auto& c : cands) {
    if (c.first + c.second > pars.maxOffset * 2) continue;
    for (bool toRef : {true, false}) {
      AlleleTable trial = toRef ? ref : test;
      applyTrim(trial, c.first, c.second, minReads, minWsaf);
      const double rate = toRef ? alleleOverlap(trial, test).matchedFrac
                                : alleleOverlap(ref, trial).matchedFrac;
      if (rate > bestRate) {
        bestRate = rate;
        bestF = c.first; bestB = c.second; bestToRef = toRef;
      }
    }
  }

  r.bestRate = bestRate;
  r.front = bestF; r.back = bestB; r.toRef = bestToRef;
  const double gain = bestRate - r.baselineRate;
  if (bestF == 0 && bestB == 0) {
    r.note = "no candidate offset improved the match rate";
    return r;
  }
  if (gain < pars.minGain) {
    r.note = "best offset (" + std::to_string(bestF) + "," + std::to_string(bestB) +
             ") gained only " + std::to_string(gain) + "; left untrimmed";
    r.front = r.back = 0;
    return r;
  }
  if (bestRate < pars.acceptRate) {
    r.note = "best offset reached only " + std::to_string(bestRate) +
             ", under the acceptance rate; this is not a trim problem";
    r.front = r.back = 0;
    return r;
  }
  r.mergedAlleles = applyTrim(bestToRef ? ref : test, bestF, bestB, minReads, minWsaf);
  r.applied = true;
  r.note = "trimmed the " + std::string(bestToRef ? "reference" : "test") + " by (" +
           std::to_string(bestF) + "," + std::to_string(bestB) + ")";
  return r;
}

MatchReport matchPanels(AlleleTable& ref, AlleleTable& test, const TrimPars& pars,
                        uint32_t minReads, double minWsaf) {
  MatchReport rep;
  rep.before = alleleOverlap(ref, test);
  rep.trim = detectTrim(ref, test, pars, minReads, minWsaf);
  rep.after = rep.trim.applied ? alleleOverlap(ref, test) : rep.before;

  std::unordered_map<std::string, bool> inRef, inTest;
  for (const auto& o : ref.obs)  inRef.emplace(ref.locusName[o.locus], true);
  for (const auto& o : test.obs) inTest.emplace(test.locusName[o.locus], true);
  for (const auto& kv : inTest) if (!inRef.count(kv.first)) rep.testOnlyLoci.push_back(kv.first);
  for (const auto& kv : inRef) if (!inTest.count(kv.first)) rep.refOnlyLoci.push_back(kv.first);
  std::sort(rep.testOnlyLoci.begin(), rep.testOnlyLoci.end());
  std::sort(rep.refOnlyLoci.begin(), rep.refOnlyLoci.end());

  if (rep.after.sharedLoci == 0) {
    rep.refuse = true;
    rep.refusal = "no shared loci between reference and test panels";
  } else if (rep.after.matchedFrac < pars.acceptRate) {
    rep.refuse = true;
    rep.refusal =
        "only " + std::to_string(rep.after.matchedFrac * 100) +
        "% of test alleles are present in the reference, after trim detection. The usual "
        "cause is a panel or genome-build mismatch, not real novelty. Refusing to assign "
        "rather than report a ranking built mostly on the novel-allele floor.";
  }
  return rep;
}

std::string MatchReport::text() const {
  std::ostringstream os;
  os << "panel match\n"
     << "  reference loci   " << before.refLoci << "\n"
     << "  test loci        " << before.testLoci << "\n"
     << "  shared loci      " << before.sharedLoci << "\n";
  if (!testOnlyLoci.empty()) {
    os << "  test-only loci   " << testOnlyLoci.size() << " (";
    for (size_t i = 0; i < testOnlyLoci.size() && i < 4; ++i)
      os << (i ? ", " : "") << testOnlyLoci[i];
    if (testOnlyLoci.size() > 4) os << ", ...";
    os << ")\n";
  }
  if (!refOnlyLoci.empty()) os << "  reference-only   " << refOnlyLoci.size() << "\n";
  os << "  test alleles     " << before.matchedAlleles << "/" << before.testAlleles
     << " present in the reference (" << before.matchedFrac * 100 << "%), "
     << before.matchedWsafFrac * 100 << "% of observations by wsaf\n";
  os << "  trim             ";
  if (trim.applied)
    os << "(" << trim.front << "," << trim.back << ") applied to the "
       << (trim.toRef ? "reference" : "test") << ": match rate "
       << trim.baselineRate * 100 << "% -> " << trim.bestRate * 100 << "%, "
       << trim.mergedAlleles << " alleles merged\n";
  else
    os << "none (" << trim.note << ")\n";
  os << "  median length    ref minus test " << trim.medianLenDiff
     << " bases (direction hint only; haplotypes vary in length within a target)\n";
  if (trim.applied)
    os << "  after trim       " << after.matchedAlleles << "/" << after.testAlleles
       << " (" << after.matchedFrac * 100 << "%), "
       << after.matchedWsafFrac * 100 << "% by wsaf\n";
  if (refuse) os << "  REFUSED          " << refusal << "\n";
  return os.str();
}

AlleleTable subsetSamples(const AlleleTable& t, const std::vector<char>& keepSample) {
  AlleleTable out;
  out.hasReads = t.hasReads;
  std::vector<uint32_t> sMap(t.nSamples(), UINT32_MAX);
  for (size_t s = 0; s < t.nSamples(); ++s) {
    if (s < keepSample.size() && keepSample[s]) {
      sMap[s] = uint32_t(out.sampleName.size());
      out.sampleName.push_back(t.sampleName[s]);
    }
  }
  std::vector<uint32_t> lMap(t.nLoci(), UINT32_MAX), aMap(t.alleleSeq.size(), UINT32_MAX);
  for (const auto& o : t.obs) {
    if (sMap[o.samp] == UINT32_MAX) continue;
    if (lMap[o.locus] == UINT32_MAX) {
      lMap[o.locus] = uint32_t(out.locusName.size());
      out.locusName.push_back(t.locusName[o.locus]);
    }
    if (aMap[o.allele] == UINT32_MAX) {
      aMap[o.allele] = uint32_t(out.alleleSeq.size());
      out.alleleSeq.push_back(t.alleleSeq[o.allele]);
    }
    out.obs.push_back({sMap[o.samp], lMap[o.locus], aMap[o.allele], o.reads, o.wsaf});
  }
  return out;
}

AlleleTable concatTables(const AlleleTable& a, const AlleleTable& b) {
  // A mixed pair has no consistent reading. Taking `a.hasReads && b.hasReads` looks
  // conservative and is not: it marks the whole table reads-less, so the caller skips
  // prepare, and the side that DID carry reads never gets its wsaf computed at all --
  // its populations then look untyped at every locus and the panel empties out. Refusing
  // forces the caller to prepare each side under its own semantics first.
  if (a.hasReads != b.hasReads)
    throw std::runtime_error(
        "cannot concatenate a table that carries read counts with one that does not; "
        "prepare each side first, then concatenate the prepared tables");
  AlleleTable out;
  out.hasReads = a.hasReads;
  std::unordered_map<std::string, uint32_t> sIdx, lIdx, aIdx;
  auto take = [&](const AlleleTable& t) {
    std::vector<uint32_t> sMap(t.nSamples()), lMap(t.nLoci()),
        aMap(t.alleleSeq.size(), UINT32_MAX);
    for (size_t s = 0; s < t.nSamples(); ++s) {
      auto it = sIdx.find(t.sampleName[s]);
      if (it == sIdx.end()) {
        sMap[s] = uint32_t(out.sampleName.size());
        sIdx.emplace(t.sampleName[s], sMap[s]);
        out.sampleName.push_back(t.sampleName[s]);
      } else {
        sMap[s] = it->second;
      }
    }
    for (size_t l = 0; l < t.nLoci(); ++l) {
      auto it = lIdx.find(t.locusName[l]);
      if (it == lIdx.end()) {
        lMap[l] = uint32_t(out.locusName.size());
        lIdx.emplace(t.locusName[l], lMap[l]);
        out.locusName.push_back(t.locusName[l]);
      } else {
        lMap[l] = it->second;
      }
    }
    for (const auto& o : t.obs) {
      if (aMap[o.allele] == UINT32_MAX) {
        // keyed by (locus, sequence): keying on the sequence alone would fuse the same
        // sequence seen at two different loci into one allele
        std::string key = t.locusName[o.locus];
        key.push_back('\x01');
        key += t.alleleSeq[o.allele];
        auto it = aIdx.find(key);
        if (it == aIdx.end()) {
          aMap[o.allele] = uint32_t(out.alleleSeq.size());
          aIdx.emplace(std::move(key), aMap[o.allele]);
          out.alleleSeq.push_back(t.alleleSeq[o.allele]);
        } else {
          aMap[o.allele] = it->second;
        }
      }
      out.obs.push_back({sMap[o.samp], lMap[o.locus], aMap[o.allele], o.reads, o.wsaf});
    }
  };
  take(a);
  take(b);
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
