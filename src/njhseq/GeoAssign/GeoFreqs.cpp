#include "njhseq/GeoAssign/GeoFreqs.hpp"

#include "njhseq/GeoAssign/GeoCentroids.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace njhseq {
namespace geoassign {

Prior priorFromName(const std::string& name) {
  if (name == "spatial") return Prior::spatial;
  if (name == "global")  return Prior::global_;
  if (name == "flat")    return Prior::flat;
  throw std::runtime_error("prior must be spatial, global or flat, got '" + name + "'");
}

std::string priorName(Prior p) {
  switch (p) {
    case Prior::spatial: return "spatial";
    case Prior::global_: return "global";
    case Prior::flat:    return "flat";
  }
  return "?";
}

size_t GeoRefModel::bytes() const {
  size_t b = 0;
  for (const auto& v : logFreq) b += v.size() * sizeof(double);
  for (const auto& v : freq)    b += v.size() * sizeof(double);
  for (const auto& v : typed)   b += v.size();
  return b;
}

std::vector<double> neighbourWeights(
    const std::vector<std::string>& pops,
    const std::unordered_map<std::string, std::pair<double, double>>& coords,
    double rhoKm) {
  const size_t P = pops.size();
  std::vector<double> W(P * P, 1.0);
  for (size_t i = 0; i < P; ++i) {
    auto ci = coords.find(pops[i]);
    for (size_t k = 0; k < P; ++k) {
      auto ck = coords.find(pops[k]);
      // a pair missing either coordinate keeps weight 1, so an uncoordinated population
      // degrades to a uniform average over the others
      if (ci != coords.end() && ck != coords.end()) {
        const double d = haversineKm(ci->second.first, ci->second.second,
                                     ck->second.first, ck->second.second);
        W[i * P + k] = std::exp(-d / rhoKm);
      }
    }
  }
  for (size_t i = 0; i < P; ++i) W[i * P + i] = 0.0;
  for (size_t i = 0; i < P; ++i) {
    double rs = 0.0;
    for (size_t k = 0; k < P; ++k) rs += W[i * P + k];
    if (rs == 0.0) rs = 1.0;
    for (size_t k = 0; k < P; ++k) W[i * P + k] /= rs;
  }
  return W;
}

void applyEffectiveNCap(LevelCounts& counts, double maxEffectiveN) {
  if (maxEffectiveN <= 0.0) return;
  const size_t P = counts.popName.size();
  for (size_t t = 0; t < counts.targetName.size(); ++t) {
    const size_t A = counts.alleleSeq[t].size();
    for (size_t p = 0; p < P; ++p) {
      double s = 0.0;
      for (size_t a = 0; a < A; ++a) s += counts.count[t][p * A + a];
      if (s <= maxEffectiveN) continue;
      const double f = maxEffectiveN / s;
      for (size_t a = 0; a < A; ++a) counts.count[t][p * A + a] *= f;
    }
  }
}

GeoRefModel estimateFreqs(
    const LevelCounts& counts,
    const std::unordered_map<std::string, std::pair<double, double>>& coords,
    const FreqPars& parsIn) {
  FreqPars pars = parsIn;
  if (pars.prior == Prior::spatial && coords.empty()) pars.prior = Prior::global_;

  const size_t P = counts.popName.size();
  const size_t L = counts.targetName.size();

  GeoRefModel m;
  m.level = counts.level;
  m.popName = counts.popName;
  m.targetName = counts.targetName;
  m.alleleSeq = counts.alleleSeq;
  m.logFreq.resize(L);
  m.freq.resize(L);
  m.typed.resize(L);

  std::vector<double> W;
  if (pars.prior == Prior::spatial) {
    W = neighbourWeights(counts.popName, coords, pars.rhoKm);
  } else if (pars.prior == Prior::global_) {
    W.assign(P * P, 1.0 / double(P));
  }

  std::vector<double> nTyped(P), Wl(P * P), priorMat, M;
  for (size_t t = 0; t < L; ++t) {
    const size_t A = counts.alleleSeq[t].size();
    const auto& C = counts.count[t];

    // n_typed is the summed weight a population has at this locus, and M its observed
    // frequencies, each row summing to 1 where there is data and 0 where there is not
    for (size_t p = 0; p < P; ++p) {
      double s = 0.0;
      for (size_t a = 0; a < A; ++a) s += C[p * A + a];
      nTyped[p] = s;
    }
    M.assign(P * A, 0.0);
    for (size_t p = 0; p < P; ++p) {
      double s = 0.0;
      for (size_t a = 0; a < A; ++a) s += C[p * A + a];
      if (s <= 0.0) continue;
      for (size_t a = 0; a < A; ++a) M[p * A + a] = C[p * A + a] / s;
    }

    m.typed[t].assign(P, 0);
    for (size_t p = 0; p < P; ++p) m.typed[t][p] = nTyped[p] > 0.0 ? 1 : 0;

    priorMat.assign(P * A, 0.0);
    if (pars.prior == Prior::flat) {
      for (double& v : priorMat) v = 1.0 / double(A);
    } else {
      // borrow only from populations that have data at this locus, renormalising the
      // row over those; a row left with nothing to borrow from falls back to uniform
      for (size_t i = 0; i < P; ++i)
        for (size_t k = 0; k < P; ++k)
          Wl[i * P + k] = m.typed[t][k] ? W[i * P + k] : 0.0;
      for (size_t i = 0; i < P; ++i) {
        double rs = 0.0;
        for (size_t k = 0; k < P; ++k) rs += Wl[i * P + k];
        if (rs == 0.0) {
          for (size_t a = 0; a < A; ++a) priorMat[i * A + a] = 1.0 / double(A);
          continue;
        }
        for (size_t a = 0; a < A; ++a) {
          double acc = 0.0;
          for (size_t k = 0; k < P; ++k) acc += (Wl[i * P + k] / rs) * M[k * A + a];
          priorMat[i * A + a] = acc;
        }
      }
    }

    m.freq[t].assign(P * A, 0.0);
    m.logFreq[t].assign(P * A, 0.0);
    const double keep = 1.0 - pars.novelMass;
    for (size_t p = 0; p < P; ++p) {
      const double n = nTyped[p];
      for (size_t a = 0; a < A; ++a) {
        const double post =
            (M[p * A + a] * n + pars.kappa * priorMat[p * A + a]) / (n + pars.kappa);
        const double v = post * keep;
        m.freq[t][p * A + a] = v;
        m.logFreq[t][p * A + a] = v > 0.0 ? std::log(v) : -std::numeric_limits<double>::infinity();
      }
    }
  }
  return m;
}

}  // namespace geoassign
}  // namespace njhseq
