#pragma once
/*
 * Choosing which loci to assign on -- a port of loci.py.
 *
 * Not every locus in a panel carries geographic signal, and a few carry signal that
 * actively misleads. Three ideas live here.
 *
 * Drug-resistance loci
 *   A locus inside crt, dhfr, dhps, kelch13 and friends tracks which drug a country
 *   deploys, not where the parasite came from. Two countries on the same first-line
 *   therapy converge; one that switches drugs moves through allele space over time.
 *   `flagDrugResistanceLoci` marks these by coordinate overlap with the Pf3D7 gene
 *   bodies, so no hand curation is needed.
 *
 * Differentiation ranking
 *   `rankLociByDifferentiation` scores each locus by how well it separates populations,
 *   using per-pair Jost's D. `neighbourTopK` is the mode worth reaching for: it scores a
 *   locus by its D against each population's NEAREST neighbours rather than against all
 *   populations, because separating Ghana from Cambodia is easy and worthless while
 *   separating Ghana from Cote d'Ivoire is the whole task.
 *
 * Noisiness
 *   A locus can look differentiated simply by being hypervariable, where every sample
 *   carries a private allele. `locusSummary` reports allele richness and mean
 *   within-population heterozygosity alongside D so that can be seen and excluded.
 */

#include "njhseq/GeoAssign/GeoFreqs.hpp"
#include "njhseq/GeoAssign/GeoTable.hpp"
#include "njhseq/GeoAssign/GeoGeography.hpp"

#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>

namespace njhseq {
namespace geoassign {

struct BedRegion {
  std::string chrom;
  int64_t start = 0;
  int64_t end = 0;
  std::string name;
};

/**@brief The eighteen Pf3D7 drug-resistance gene bodies, compiled in
 *
 * Same choice as the country centroids: the data is small, so a run needs no asset path
 * and cannot silently use a stale copy. Supply a BED to override.
 */
[[nodiscard]] const std::vector<BedRegion>& builtinDrugResistanceRegions();

/**@brief Read a BED into regions, taking the first four columns*/
[[nodiscard]] std::vector<BedRegion> readRegionsBed(const std::string& fnp);

struct TargetCoord {
  std::string targetName;
  std::string chrom;          /**< empty when the name does not encode coordinates*/
  int64_t start = 0;
  int64_t end = 0;
  bool parsed = false;
  bool isDrugResistance = false;
  /**@brief comma-joined gene-name suffixes, sorted and de-duplicated*/
  std::string overlappingGenes;
};

/**@brief Pull chrom/start/end out of target names that encode coordinates
 *
 * Target names look like `Pf3D7_01_v3-0145420-0145630`. The chromosome match is
 * non-greedy, so the LAST two dash-separated integers are the coordinates -- a
 * chromosome name containing a dash still parses.
 *
 * A target that does not match comes back unparsed rather than raising, so a panel with
 * free-form names still works, just without the coordinate-based features.
 */
[[nodiscard]] std::vector<TargetCoord> parseTargetCoords(
    const std::vector<std::string>& targets);

/**@brief Mark which targets overlap a drug-resistance gene body
 *
 * `padding` widens each gene by that many bases on both sides, for panels whose
 * amplicons sit just outside the coding sequence. Overlap is half-open on both sides, as
 * the Python's `start - padding < end && end + padding > start` is.
 */
[[nodiscard]] std::vector<TargetCoord> flagDrugResistanceLoci(
    const std::vector<std::string>& targets,
    const std::vector<BedRegion>& regions, int64_t padding = 0,
    uint32_t* unparsedOut = nullptr);

/**@brief Per-locus Jost's D between one pair of populations
 *
 * D = (Ht - Hs) / (1 - Hs) * 2, clipped to [0, 1], NaN when Hs is 1.
 */
struct PairD {
  std::string targetName;
  std::string popA;
  std::string popB;
  double d = 0;
};

/**@brief Per-locus Jost's D between every pair of populations
 *
 * Pairs are emitted in (locus, pop index i < j) order with populations sorted by name,
 * which is the order the Python's nested loop produces.
 */
[[nodiscard]] std::vector<PairD> jostDPerLocus(const LevelCounts& counts);

struct LocusSummaryRow {
  std::string targetName;
  double meanWithinPopHet = 0;
  uint32_t nAlleles = 0;
  uint32_t nPopsTyped = 0;
  uint32_t nSamplesTyped = 0;
};

/**@brief Per-locus diversity: allele richness and mean within-population heterozygosity
 *
 * A locus with very high richness and heterozygosity everywhere is diverse but not
 * necessarily informative about geography; pair this with the differentiation ranking
 * rather than reading either alone.
 *
 * Richness and the typed counts are taken from the TABLE, not from the counts matrix, so
 * they describe the data rather than the candidate set.
 */
[[nodiscard]] std::vector<LocusSummaryRow> locusSummary(
    const LevelCounts& counts, const AlleleTable& ref,
    const std::vector<std::string>& labelOf);

enum class RankMode {
  mean,            /**< mean D over all pairs; dominated by easy long-distance contrasts*/
  neighbourTopK,   /**< mean D against each population's k nearest; matches the real task*/
  minPair,         /**< the worst pair's D; demanding and rarely satisfied*/
};

[[nodiscard]] RankMode rankModeFromName(const std::string& s);
[[nodiscard]] std::string rankModeName(RankMode m);

struct RankedLocus {
  std::string targetName;
  double score = 0;
  std::string mode;
  double meanWithinPopHet = 0;
  uint32_t nAlleles = 0;
  uint32_t nPopsTyped = 0;
  uint32_t nSamplesTyped = 0;
  uint32_t rank = 0;           /**< 1 is best*/
};

/**@brief Rank loci by how well they separate populations, best first
 *
 * `neighbourTopK` needs coordinates and keeps a pair when EITHER side counts the other
 * among its k nearest, so a locus is scored on the contrasts that actually cause
 * confusion.
 */
[[nodiscard]] std::vector<RankedLocus> rankLociByDifferentiation(
    const LevelCounts& counts, const AlleleTable& ref,
    const std::vector<std::string>& labelOf, RankMode mode,
    const std::unordered_map<std::string, Coord>& coords, uint32_t kNeighbours = 5);

/**@brief Take the top loci from a ranking, after removing any excluded ones*/
[[nodiscard]] std::vector<std::string> selectLoci(
    const std::vector<RankedLocus>& ranked, uint32_t nLoci = 0,
    double minScore = std::numeric_limits<double>::quiet_NaN(),
    const std::unordered_set<std::string>& exclude = {});

}  // namespace geoassign
}  // namespace njhseq
