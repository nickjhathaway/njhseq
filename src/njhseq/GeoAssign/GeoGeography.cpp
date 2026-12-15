#include "njhseq/GeoAssign/GeoGeography.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace njhseq {
namespace geoassign {

namespace {
constexpr double PI = 3.14159265358979323846;
constexpr double D2R = PI / 180.0;
constexpr double R2D = 180.0 / PI;
}  // namespace

std::unordered_map<std::string, Coord> levelCentroids(
    const std::vector<std::string>& countryOrder,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& byCountry,
    const CentroidLookup& lookup, const std::string& level) {
  std::unordered_map<std::string, Coord> out;

  if (level == "country") {
    for (const auto& c : countryOrder)
      if (auto ll = lookup.get(c)) out.emplace(c, *ll);
    return out;
  }

  // accumulate in the geo table's row order, so the mean sums in the same order the
  // Python does and the two agree to the bit rather than to a ULP
  std::vector<std::string> groupOrder;
  std::unordered_map<std::string, std::pair<Coord, int>> acc;
  std::unordered_map<std::string, bool> seenCountry;
  for (const auto& c : countryOrder) {
    if (seenCountry.count(c)) continue;          // country.unique()
    seenCountry.emplace(c, true);
    auto git = byCountry.find(c);
    if (git == byCountry.end()) continue;
    auto lit = git->second.find(level);
    if (lit == git->second.end() || lit->second.empty()) continue;
    auto ll = lookup.get(c);
    if (!ll) continue;
    auto ait = acc.find(lit->second);
    if (ait == acc.end()) {
      groupOrder.push_back(lit->second);
      ait = acc.emplace(lit->second, std::make_pair(Coord{0.0, 0.0}, 0)).first;
    }
    ait->second.first.first  += ll->first;
    ait->second.first.second += ll->second;
    ++ait->second.second;
  }
  for (const auto& g : groupOrder) {
    const auto& a = acc.at(g);
    if (a.second == 0) continue;
    out.emplace(g, Coord{a.first.first / a.second, a.first.second / a.second});
  }
  return out;
}

std::unordered_map<std::string, Coord> popCoords(
    const std::vector<std::string>& popName,
    const std::unordered_map<std::string, Coord>& levelCoords,
    const std::map<std::string, std::string>* parentOf) {
  std::unordered_map<std::string, Coord> coords;
  for (const auto& p : popName) {
    auto it = levelCoords.find(p);
    if (it != levelCoords.end()) { coords.emplace(p, it->second); continue; }
    if (nullptr == parentOf || parentOf->empty()) continue;
    auto bit = parentOf->find(p);
    if (bit == parentOf->end()) continue;
    auto cit = levelCoords.find(bit->second);
    if (cit != levelCoords.end()) coords.emplace(p, cit->second);
  }
  return coords;
}

std::vector<LocationEstimate> posteriorLocation(
    const std::vector<std::string>& sampleName,
    const std::vector<std::string>& popName,
    const std::vector<double>& posterior,
    const std::unordered_map<std::string, std::string>& topCall,
    const std::unordered_map<std::string, Coord>& coords) {
  struct Acc { double x = 0, y = 0, z = 0, w = 0; };
  std::vector<std::string> order;
  std::unordered_map<std::string, size_t> slot;
  std::vector<Acc> acc;

  // rows whose population has no coordinate are dropped, so w need not reach 1
  std::vector<size_t> kept;
  for (size_t i = 0; i < popName.size(); ++i) {
    auto cit = coords.find(popName[i]);
    if (cit == coords.end()) continue;
    kept.push_back(i);
    auto it = slot.find(sampleName[i]);
    if (it == slot.end()) {
      it = slot.emplace(sampleName[i], acc.size()).first;
      order.push_back(sampleName[i]);
      acc.emplace_back();
    }
    const double latR = cit->second.first * D2R, lonR = cit->second.second * D2R;
    const double w = posterior[i];
    auto& a = acc[it->second];
    a.x += std::cos(latR) * std::cos(lonR) * w;
    a.y += std::cos(latR) * std::sin(lonR) * w;
    a.z += std::sin(latR) * w;
    a.w += w;
  }

  std::vector<LocationEstimate> out(order.size());
  for (size_t s = 0; s < order.size(); ++s) {
    const auto& a = acc[s];
    const double norm = std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
    out[s].sample = order[s];
    // written as (z/w)/(norm/w) rather than z/norm to match the Python operation for
    // operation; algebraically the same, not bitwise
    out[s].estLat = norm == 0.0 ? std::numeric_limits<double>::quiet_NaN()
                                : R2D * std::asin((a.z / a.w) / (norm / a.w));
    out[s].estLon = R2D * std::atan2(a.y, a.x);
  }

  // posterior-weighted mean distance from the estimate
  std::vector<double> wd(order.size(), 0.0);
  for (size_t i : kept) {
    const auto& c = coords.at(popName[i]);
    const size_t s = slot.at(sampleName[i]);
    wd[s] += haversineKm(c.first, c.second, out[s].estLat, out[s].estLon) * posterior[i];
  }
  for (size_t s = 0; s < order.size(); ++s)
    out[s].spreadKm = wd[s] / std::max(acc[s].w, 1e-12);

  for (size_t s = 0; s < order.size(); ++s) {
    out[s].topCallDistKm = std::numeric_limits<double>::quiet_NaN();
    auto tit = topCall.find(out[s].sample);
    if (tit == topCall.end()) continue;
    auto cit = coords.find(tit->second);
    if (cit == coords.end()) continue;           // rank-1 population has no coordinate
    out[s].topCallDistKm =
        haversineKm(out[s].estLat, out[s].estLon, cit->second.first, cit->second.second);
  }

  std::sort(out.begin(), out.end(), [](const LocationEstimate& a, const LocationEstimate& b) {
    return a.sample < b.sample;
  });
  return out;
}

}  // namespace geoassign
}  // namespace njhseq
