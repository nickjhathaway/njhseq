#include "njhseq/GeoAssign/GeoCentroids.hpp"
#include "njhseq/IO/InputStream.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace njhseq {
namespace geoassign {

namespace {

// codepoint -> ASCII, built once from the generated table
const std::unordered_map<unsigned, std::string>& foldMap() {
  static const std::unordered_map<unsigned, std::string> m = [] {
    std::unordered_map<unsigned, std::string> out;
    out.reserve(BUILTIN_ASCII_FOLD_N * 2);
    for (size_t i = 0; i < BUILTIN_ASCII_FOLD_N; ++i)
      out.emplace(BUILTIN_ASCII_FOLD[i].cp, BUILTIN_ASCII_FOLD[i].ascii);
    return out;
  }();
  return m;
}

// minimal UTF-8 decode; invalid bytes are skipped, which matches dropping anything that
// does not fold to ASCII
void decodeUtf8(const std::string& s, std::vector<unsigned>& out) {
  out.clear();
  for (size_t i = 0; i < s.size();) {
    unsigned char c = static_cast<unsigned char>(s[i]);
    unsigned cp = 0;
    int extra = 0;
    if (c < 0x80)              { cp = c;        extra = 0; }
    else if ((c & 0xE0) == 0xC0) { cp = c & 0x1F; extra = 1; }
    else if ((c & 0xF0) == 0xE0) { cp = c & 0x0F; extra = 2; }
    else if ((c & 0xF8) == 0xF0) { cp = c & 0x07; extra = 3; }
    else { ++i; continue; }                       // stray continuation byte
    bool ok = true;                               // the loop below does the bounds check
    for (int k = 1; k <= extra; ++k) {
      if (i + size_t(k) >= s.size()) { ok = false; break; }
      unsigned char cc = static_cast<unsigned char>(s[i + size_t(k)]);
      if ((cc & 0xC0) != 0x80) { ok = false; break; }
      cp = (cp << 6) | (cc & 0x3F);
    }
    if (!ok) { ++i; continue; }
    out.push_back(cp);
    i += size_t(extra) + 1;
  }
}

std::vector<std::string> splitTab(const std::string& line) {
  std::vector<std::string> f;
  std::stringstream ss(line);
  std::string c;
  while (std::getline(ss, c, '\t')) f.push_back(c);
  if (!f.empty() && !f.back().empty() && f.back().back() == '\r') f.back().pop_back();
  return f;
}

}  // namespace

std::string normalizeName(const std::string& name) {
  static thread_local std::vector<unsigned> cps;
  decodeUtf8(name, cps);
  const auto& fm = foldMap();
  std::string out;
  out.reserve(name.size());
  for (unsigned cp : cps) {
    if (cp < 0x80) {
      char c = char(cp);
      if (c >= 'A' && c <= 'Z') out.push_back(char(c - 'A' + 'a'));
      else if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) out.push_back(c);
      continue;                                   // punctuation and spaces dropped
    }
    auto it = fm.find(cp);
    if (it == fm.end()) continue;                 // no ASCII form: dropped, as NFKD+ignore does
    for (char c : it->second) {
      if (c >= 'A' && c <= 'Z') out.push_back(char(c - 'A' + 'a'));
      else if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) out.push_back(c);
    }
  }
  return out;
}

void CentroidLookup::add(const std::string& name, Coord c) {
  exact_.emplace(name, c);                        // first wins
  norm_.emplace(normalizeName(name), c);          // first wins: countries before aliases
}

CentroidLookup CentroidLookup::builtin() {
  CentroidLookup L;
  for (size_t i = 0; i < BUILTIN_CENTROIDS_N; ++i)
    L.add(BUILTIN_CENTROIDS[i].name, {BUILTIN_CENTROIDS[i].lat, BUILTIN_CENTROIDS[i].lon});
  for (size_t i = 0; i < BUILTIN_ALIASES_N; ++i) {
    auto canon = L.exact_.find(BUILTIN_ALIASES[i].country);
    if (canon == L.exact_.end()) continue;        // alias of a country we have no centroid for
    if (L.exact_.count(BUILTIN_ALIASES[i].alias)) continue;  // a real country name wins
    L.add(BUILTIN_ALIASES[i].alias, canon->second);
  }
  return L;
}

CentroidLookup CentroidLookup::fromFile(const std::string& centroidsFnp,
                                        const std::string& aliasFnp) {
  InputStream in{InOptions(bfs::path(centroidsFnp))};
  if (!in) throw std::runtime_error("could not open centroid table " + centroidsFnp);
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error(centroidsFnp + " is empty");
  auto hdr = splitTab(line);
  size_t ci = hdr.size(), li = hdr.size(), oi = hdr.size();
  for (size_t i = 0; i < hdr.size(); ++i) {
    if (hdr[i] == "country") ci = i;
    else if (hdr[i] == "lat") li = i;
    else if (hdr[i] == "lon") oi = i;
  }
  if (ci == hdr.size() || li == hdr.size() || oi == hdr.size())
    throw std::runtime_error(centroidsFnp + " needs country, lat and lon columns");

  CentroidLookup L;
  std::vector<std::pair<std::string, Coord>> rows;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    auto f = splitTab(line);
    if (f.size() <= std::max(ci, std::max(li, oi))) continue;
    rows.emplace_back(f[ci], Coord{std::stod(f[li]), std::stod(f[oi])});
  }
  for (const auto& r : rows) L.add(r.first, r.second);

  if (aliasFnp == "none") return L;
  if (aliasFnp.empty()) {                         // built-in aliases over a custom table
    for (size_t i = 0; i < BUILTIN_ALIASES_N; ++i) {
      auto canon = L.exact_.find(BUILTIN_ALIASES[i].country);
      if (canon == L.exact_.end()) continue;
      if (L.exact_.count(BUILTIN_ALIASES[i].alias)) continue;
      L.add(BUILTIN_ALIASES[i].alias, canon->second);
    }
    return L;
  }
  InputStream ain{InOptions(bfs::path(aliasFnp))};
  if (!ain) throw std::runtime_error("could not open alias table " + aliasFnp);
  if (!std::getline(ain, line)) return L;
  auto ahdr = splitTab(line);
  size_t ai = ahdr.size(), aci = ahdr.size();
  for (size_t i = 0; i < ahdr.size(); ++i) {
    if (ahdr[i] == "alias") ai = i;
    else if (ahdr[i] == "country") aci = i;
  }
  if (ai == ahdr.size() || aci == ahdr.size())
    throw std::runtime_error(aliasFnp + " needs alias and country columns");
  while (std::getline(ain, line)) {
    if (line.empty()) continue;
    auto f = splitTab(line);
    if (f.size() <= std::max(ai, aci)) continue;
    auto canon = L.exact_.find(f[aci]);
    if (canon == L.exact_.end()) continue;
    if (L.exact_.count(f[ai])) continue;
    L.add(f[ai], canon->second);
  }
  return L;
}

std::optional<CentroidLookup::Coord> CentroidLookup::get(const std::string& name) const {
  auto e = exact_.find(name);
  if (e != exact_.end()) return e->second;
  auto n = norm_.find(normalizeName(name));
  if (n != norm_.end()) return n->second;
  return std::nullopt;
}

std::vector<std::string> CentroidLookup::missing(const std::vector<std::string>& names) const {
  std::vector<std::string> out;
  for (const auto& n : names) if (!contains(n)) out.push_back(n);
  return out;
}

double haversineKm(double lat1, double lon1, double lat2, double lon2) {
  constexpr double D2R = 3.14159265358979323846 / 180.0;
  const double p1 = lat1 * D2R, p2 = lat2 * D2R;
  const double dphi = p2 - p1;
  const double dlam = (lon2 - lon1) * D2R;
  double a = std::sin(dphi / 2) * std::sin(dphi / 2) +
             std::cos(p1) * std::cos(p2) * std::sin(dlam / 2) * std::sin(dlam / 2);
  a = a < 0.0 ? 0.0 : (a > 1.0 ? 1.0 : a);
  return 2.0 * EARTH_RADIUS_KM * std::asin(std::sqrt(a));
}

}  // namespace geoassign
}  // namespace njhseq
