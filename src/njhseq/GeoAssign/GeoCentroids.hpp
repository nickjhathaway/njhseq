#pragma once
// Country centroids with soft name matching, compiled in.
//
// Replicates microhapgeo.lib.geography: read_centroids / read_aliases / CentroidLookup /
// _normalize. A lookup tries the exact name first, then an accent-, case- and
// punctuation-insensitive form, then the alias table folded in at construction.
//
// The built-in tables are the default. A caller may supply its own centroid table (and
// optionally its own alias table) instead; PMO SpecimenInfo.lat_lon_ is a third source,
// but it is optional in the schema, so a built-in fallback is what makes the spatial
// prior work on an arbitrary reference.

#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace njhseq {
namespace geoassign {

struct CentroidEntry { const char* name; double lat; double lon; };
struct AliasEntry    { const char* alias; const char* country; };
struct FoldEntry     { unsigned cp; const char* ascii; };

extern const CentroidEntry BUILTIN_CENTROIDS[];
extern const size_t        BUILTIN_CENTROIDS_N;
extern const AliasEntry    BUILTIN_ALIASES[];
extern const size_t        BUILTIN_ALIASES_N;
extern const FoldEntry     BUILTIN_ASCII_FOLD[];
extern const size_t        BUILTIN_ASCII_FOLD_N;

/**@brief Fold a name to its comparison form: NFKD-style ASCII, lowercased, alphanumerics only
 *
 * "Cote d'Ivoire", "Côte d'Ivoire" and "COTE D IVOIRE" all give "cotedivoire".
 * Semantic aliases ("Ivory Coast", "DRC") are not orthographic variants and are resolved
 * by the alias table instead.
 */
[[nodiscard]] std::string normalizeName(const std::string& name);

/**@brief {name -> (lat, lon)} with alias and orthographic fallback
 */
class CentroidLookup {
public:
  using Coord = std::pair<double, double>;   // (lat, lon)

  /**@brief the compiled-in country centroids, with the compiled-in aliases folded in
   */
  [[nodiscard]] static CentroidLookup builtin();

  /**@brief a centroid table read from a country/lat/lon TSV
   *
   * @param centroidsFnp the table
   * @param aliasFnp an alias/country TSV, empty for the built-in aliases, "none" for no aliases
   */
  [[nodiscard]] static CentroidLookup fromFile(const std::string& centroidsFnp,
                                               const std::string& aliasFnp = "");

  /**@brief add a name, keeping an existing exact entry and an existing normalized entry
   *
   * Insertion order decides which name owns a normalized form, so countries are added
   * before aliases.
   */
  void add(const std::string& name, Coord c);

  [[nodiscard]] std::optional<Coord> get(const std::string& name) const;
  [[nodiscard]] bool contains(const std::string& name) const { return get(name).has_value(); }
  [[nodiscard]] size_t size() const { return exact_.size(); }

  /**@brief names that resolved to nothing, for the panel/metadata match report
   */
  [[nodiscard]] std::vector<std::string> missing(const std::vector<std::string>& names) const;

private:
  std::unordered_map<std::string, Coord> exact_;
  std::unordered_map<std::string, Coord> norm_;
};

/**@brief great-circle distance in km, decimal degrees
 */
[[nodiscard]] double haversineKm(double lat1, double lon1, double lat2, double lon2);

constexpr double EARTH_RADIUS_KM = 6371.0;

}  // namespace geoassign
}  // namespace njhseq
