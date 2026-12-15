#pragma once
// Geography: per-level centroids, and a continuous location estimate from a posterior.
//
// Ports the rest of microhapgeo.lib.geography (haversine and the centroid lookup with
// soft name matching are in geo_centroids.hpp).
//
// posteriorLocation is the "continuous assignment" half of what SCAT reports. Rather
// than binning a sample into one country, the posterior weights each country's centroid,
// so a sample whose mass splits between two neighbours lands between them. Infections
// collected near a border genuinely share ancestry across it, and this places them where
// the evidence points instead of forcing a side.

#include "njhseq/GeoAssign/GeoCentroids.hpp"

#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace njhseq {
namespace geoassign {

using Coord = std::pair<double, double>;   // (lat, lon) in decimal degrees

/**@brief Centroid per population at one geographic level
 *
 * Country centroids are the only coordinates shipped, so a region's centroid is the mean
 * of the countries mapped to it. A group whose countries all lack a coordinate is absent
 * from the result, and the caller falls back to an unweighted prior for it.
 *
 * Note that this mean is taken on raw degrees, component by component, NOT on the sphere
 * — unlike posteriorLocation. That is what the Python does, and the levels it is used
 * for (region, sub_region, continent) are compact enough that it does not matter; it
 * would matter for a group spanning the antimeridian.
 *
 * @param countryOrder the geo table's countries in row order, which fixes the summation
 *                     order of the mean
 * @param byCountry country -> {level -> label}
 * @param lookup country centroids, consulted with soft name matching
 * @param level the level to build centroids for; "country" passes them through
 */
[[nodiscard]] std::unordered_map<std::string, Coord> levelCentroids(
    const std::vector<std::string>& countryOrder,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& byCountry,
    const CentroidLookup& lookup, const std::string& level);

/**@brief Centroid per model population, a year bin inheriting its parent unit's
 *
 * levelCentroids knows places, not bins: "Uganda_2019" is not a country and has no
 * centroid of its own, so a binned model would be built with no coordinates at all and
 * the spatial prior would silently fall back to flat for it -- a different model, not a
 * different label. Each bin therefore takes the coordinate of the unit it was cut from.
 *
 * Note what that means: sibling bins of one place sit at distance 0 from each other and
 * so borrow from each other at the kernel's maximum, whatever rho is set to.
 *
 * This is one function because it was two. assign() and the cross-validation fold each
 * carried their own copy, they drifted, and the copy that lost the inheritance cost 4.8
 * points of cross-validated accuracy -- a silent model change that read as a worse
 * method. Call it from anywhere a model is built over possibly-binned populations.
 *
 * @param popName the model's populations, bins and plain units alike
 * @param levelCoords centroids for the plain units at this level, from levelCentroids
 * @param parentOf bin -> parent unit; null or empty when nothing is binned, in which
 *                 case a population with no centroid is simply left out
 */
[[nodiscard]] std::unordered_map<std::string, Coord> popCoords(
    const std::vector<std::string>& popName,
    const std::unordered_map<std::string, Coord>& levelCoords,
    const std::map<std::string, std::string>* parentOf);

/**@brief A sample's location estimate
 */
struct LocationEstimate {
  std::string sample;
  double estLat = 0.0;
  double estLon = 0.0;
  /**@brief posterior-weighted mean distance from the estimate
   *
   * The honest measure of how localised a call is: low means the mass sits in one place,
   * high means the sample is being pulled between distant candidates and the point
   * estimate should not be trusted on its own.
   */
  double spreadKm = 0.0;
  /**@brief distance from the estimate to the rank-1 population's centroid, NaN if that
   *        population has no coordinate
   */
  double topCallDistKm = 0.0;
};

/**@brief Posterior-weighted location estimate per sample
 *
 * Averaging is done on the sphere, not on raw degrees, so longitudes either side of the
 * antimeridian do not average into the wrong hemisphere.
 *
 * Populations without a coordinate are dropped, so the weights need not sum to 1; the
 * spread divides by the weight that remains. A sample whose whole posterior sits on
 * uncoordinated populations is absent from the result.
 *
 * @param sampleName sample label per row
 * @param popName population label per row
 * @param posterior posterior mass per row
 * @param topCall rank-1 population per sample, for topCallDistKm
 * @param coords centroid per population at this level
 */
[[nodiscard]] std::vector<LocationEstimate> posteriorLocation(
    const std::vector<std::string>& sampleName,
    const std::vector<std::string>& popName,
    const std::vector<double>& posterior,
    const std::unordered_map<std::string, std::string>& topCall,
    const std::unordered_map<std::string, Coord>& coords);

}  // namespace geoassign
}  // namespace njhseq
