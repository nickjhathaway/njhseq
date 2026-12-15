#pragma once
// Year binning: grouping each place's collection years into populations that are
// genuinely coherent, instead of assuming a place is one population across decades.
//
// Ports microhapgeo.lib.yearbins, the largest single module in the package.
//
// The shape of the problem. A place sampled over 25 years is not one population, but
// splitting it into 25 is worse: Jost's D from a handful of samples is mostly noise, and
// a population of 30 samples actively attracts calls. So each unit's years are
// agglomerated -- adjacent years only, since the sequence is temporal -- while the pair
// being merged is less differentiated than the unit is from its nearest neighbour.
//
// Three decisions in here are load-bearing and each was forced by a measurement recorded
// in the Python. They are reproduced, not improved on:
//
//   * `separation` is measured YEAR-MATCHED by default. Pooling a unit across years
//     inflates its own within-population diversity, which raises Hs and pushes D down;
//     pooled neighbour distances run about half the year-matched ones. Judging a
//     between-year difference against a deflated yardstick makes the threshold far too
//     strict.
//   * The threshold has a FLOOR, `max(minD, alpha * separation)`. Without it a place
//     whose neighbours are all close gets a threshold so tight that no two of its years
//     ever pool -- Kenya is the case that forced it.
//   * Linkage is COMPLETE, not pooled. Pooling re-measures from the merged bin's
//     combined counts, which chains: pooling two years raises the bin's diversity, which
//     lowers its D to the next year, which licenses another merge. That cascade swallowed
//     all 25 of Kenya's years into one bin.

#include "njhseq/GeoAssign/GeoPipeline.hpp"
#include "njhseq/IO/OutputStream.hpp"
#include "njhseq/GeoAssign/GeoYearBinsFwd.hpp"

#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace njhseq {
namespace geoassign {

/**@brief Merge two bins when their differentiation is below this multiple of the unit's
 * distance to its nearest neighbouring unit. 1.0 means "closer to each other than to the
 * nearest other place".*/
inline constexpr double YB_DEFAULT_ALPHA = 1.0;
/**@brief Bins smaller than this merge into a neighbour whatever their differentiation*/
inline constexpr uint32_t YB_DEFAULT_MIN_BIN_N = 10;
/**@brief Floor on the merge threshold; see the header note on Kenya*/
inline constexpr double YB_DEFAULT_MIN_D = 0.03;
/**@brief Separation used when a unit has no neighbour to be compared against*/
inline constexpr double YB_FALLBACK_SEPARATION = 0.05;
/**@brief A unit-year needs this many samples to anchor a year-matched comparison*/
inline constexpr uint32_t YB_MIN_YEAR_MATCH_N = 25;
/**@brief Loci a pair must share before its mean D is trusted*/
inline constexpr uint32_t YB_MIN_LOCI = 5;

/**@brief Allele weights for one group, sorted by (locus rank, allele index)
 *
 * `locus` is a rank in locus-NAME order, not the table's own locus index, so the
 * per-locus mean is taken in the same order Python's `groupby(locus)` produces.
 *
 * The sort order must be exactly what meanJostD's merge-join compares on, which is the
 * allele INDEX. Sorting by allele sequence instead leaves the join comparing indices
 * against a sequence-ordered table, which mismatches alleles and yields a plausible but
 * wrong D -- and one the plan comparison can easily miss, because a merge forced by the
 * minimum-bin-size rule does not consult D at all.
 */
struct WeightTable {
  std::vector<uint32_t> locus;
  std::vector<uint32_t> allele;
  std::vector<double> w;
  [[nodiscard]] size_t size() const { return w.size(); }
};

/**@brief Name a year bin: `Uganda_2019`, or `Uganda_2019-2022` for several
 *
 * The label spans first to last year, so a bin holding 2007 and 2010 reads `2007-2010`
 * even though 2008 and 2009 contributed nothing.
 */
[[nodiscard]] std::string binLabel(const std::string& unit,
                                   const std::vector<int32_t>& years);

/**@brief Mean Jost's D across the loci two allele-weight tables share
 *
 * NaN when fewer than `minLoci` loci yield a finite value, which is a refusal to measure
 * rather than a zero.
 */
[[nodiscard]] double meanJostD(const WeightTable& a, const WeightTable& b,
                               uint32_t minLoci = YB_MIN_LOCI);

/**@brief Mean Jost's D between every pair of units, NaN on the diagonal
 *
 * Vectorised per locus: with M the units-by-alleles frequency matrix and G = M M^T, a
 * pair's pooled homozygosity is (G_ii + 2 G_ij + G_jj) / 4, so one matrix product gives
 * every pair. The per-pair loop this replaces is quadratic in units and unusable at site
 * level, where there are hundreds.
 */
struct PairwiseD {
  std::vector<std::string> unit;
  std::vector<double> d;              /**< row-major unit x unit, NaN diagonal*/
  [[nodiscard]] size_t n() const { return unit.size(); }
  [[nodiscard]] double at(size_t i, size_t j) const { return d[i * unit.size() + j]; }
};
[[nodiscard]] PairwiseD pairwiseMeanD(const AlleleTable& ref,
                                      const std::vector<std::string>& unitOf);

[[nodiscard]] SepMode sepModeFromName(const std::string& s);
[[nodiscard]] Linkage linkageFromName(const std::string& s);
[[nodiscard]] MergeTest mergeTestFromName(const std::string& s);
[[nodiscard]] std::string sepModeName(SepMode m);
[[nodiscard]] std::string linkageName(Linkage l);
[[nodiscard]] std::string mergeTestName(MergeTest m);

/**@brief For each unit, Jost's D to its nearest other unit at the same level
 *
 * `yearMatched` compares one year of a unit against the same year of its neighbours and
 * takes the median across the unit's years; see the header note on why that matters.
 *
 * @param yearOf per sample, the collection year, or INT32_MIN where unknown
 */
[[nodiscard]] std::unordered_map<std::string, double> unitSeparation(
    const AlleleTable& ref, const std::vector<std::string>& unitOf,
    const std::vector<int32_t>& yearOf, SepMode mode = SepMode::yearMatched,
    uint32_t minYearN = YB_MIN_YEAR_MATCH_N);

/**@brief Agglomerate one unit's years, merging only neighbours in the year sequence
 *
 * Undersized bins merge first whatever their differentiation, since D from a handful of
 * samples is noise.
 */
[[nodiscard]] BinPlan collapseUnitYears(const AlleleTable& ref,
                                        const std::vector<uint32_t>& unitSamples,
                                        const std::vector<int32_t>& yearOf,
                                        const std::string& unit, double threshold,
                                        double separation, const YearBinPars& pars);

/**@brief Plan year bins for every unit at one level
 *
 * Threshold is `fixedD` when set, else `max(minD, alpha * separation)`. The alpha term
 * lets a distinctive place pool years freely; the floor stops a place whose neighbours
 * are all close from fragmenting into one population per year.
 */
[[nodiscard]] std::map<std::string, BinPlan> planYearBins(
    const AlleleTable& ref, const std::vector<std::string>& unitOf,
    const std::vector<int32_t>& yearOf, const YearBinPars& pars);

/**@brief Jost's D between two random splits of one pooled sample set
 *
 * D is badly biased upward at small sample sizes, and the bias depends on the
 * population's own diversity as well as on n, so no fixed threshold can be right across
 * that range. This draws the null from the data being tested, so it carries both the
 * size and the diversity of the pair in question.
 *
 * @param perms when non-null, the permutations to use instead of drawing them
 */
[[nodiscard]] std::vector<double> permutationDNull(
    const AlleleTable& ref, const std::vector<uint32_t>& samples, uint32_t nA,
    uint32_t nB, uint32_t nPerm, uint64_t seed,
    const std::vector<std::vector<uint32_t>>* perms = nullptr);

/**@brief One row per year, saying which bin it went in*/
struct MembershipRow {
  std::string level, unit, bin;
  int32_t year = 0;
  uint32_t yearsInBin = 0, nSamples = 0;
  double nearestUnitD = 0, threshold = 0;
};
[[nodiscard]] std::vector<MembershipRow> binMembership(
    const std::map<std::string, BinPlan>& plans, const std::string& level,
    const std::map<std::pair<std::string, int32_t>, uint32_t>& counts);

/**@brief One row per unit: years in, bins out, and the cut*/
struct SummaryRow {
  std::string unit;
  uint32_t nYears = 0, nBins = 0;
  double nearestUnitD = 0, threshold = 0;
  std::string bins;
};
[[nodiscard]] std::vector<SummaryRow> planSummary(
    const std::map<std::string, BinPlan>& plans);

/**@brief Write plans as JSON so they can be reused rather than recomputed
 *
 * Planning is the expensive part and depends only on the reference, so a reference that
 * is not changing should be planned once. `provenance` records how the plan was made, so
 * a plan built under one rule is not silently reused under another.
 *
 * Takes OutOptions rather than a path so that overwriting is the caller's decision and
 * reaches the command line, which is the njhseq convention; the raw ofstream this
 * replaced truncated an existing plan without asking.
 */
void savePlans(const std::map<std::string, std::map<std::string, BinPlan>>& byLevel,
               const OutOptions& outOpts,
               const std::map<std::string, std::string>& provenance);

/**@brief Read plans written by savePlans*/
[[nodiscard]] std::map<std::string, std::map<std::string, BinPlan>> loadPlans(
    const std::string& fnp, std::map<std::string, std::string>* provenanceOut = nullptr);

}  // namespace geoassign
}  // namespace njhseq
