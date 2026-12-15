#pragma once
// The assignment pipeline: reference plus test in, per-level results out.
//
// Ports microhapgeo.lib.pipeline.assign. Preparation happens here rather than in the
// caller, so a caller cannot accidentally score unfiltered data against filtered.
//
// Test data may be a PMO or a flat allele table; both become an AlleleTable and nothing
// below this point can tell which was supplied.

#include "njhseq/GeoAssign/GeoFreqs.hpp"
#include "njhseq/GeoAssign/GeoYearBinsFwd.hpp"
#include "njhseq/GeoAssign/GeoGeography.hpp"
#include "njhseq/GeoAssign/GeoLevels.hpp"
#include "njhseq/GeoAssign/GeoScore.hpp"
#include "njhseq/GeoAssign/GeoTable.hpp"

#include <string>
#include <unordered_map>
#include <vector>

namespace njhseq {
namespace geoassign {

struct AssignPars {
  std::vector<std::string> levels{"country", "sub_region", "region", "continent"};
  uint32_t minReads = DEFAULT_MIN_READS;
  double   minWsaf  = DEFAULT_MIN_WSAF;
  std::vector<std::string> dropLoci;
  std::vector<std::string> keepLoci;
  /**@brief populations with fewer reference samples than this are not candidates
   *
   * A small reference population is not merely noisy, it actively attracts calls, so
   * this is a correctness guard rather than a tidiness one.
   */
  uint32_t minSamplesPerPop = 10;
  /**@brief a level with fewer candidates than this is skipped, not reported*/
  uint32_t minCandidatePops = 2;
  bool checkOverlap = true;
  bool detectTrimming = true;
  /**@brief relabel each level's populations as place-and-year bins
   *
   * Off here, unlike the Python, where it defaults on. See the note on AssignResult's
   * `parentOf`: a binned label is a different population from its parent unit, and any
   * caller comparing a prediction against a plain geographic truth must roll it back.
   */
  bool yearBins = false;
  /**@brief note nPerm: the Python has two different defaults for it
   *
   * yearbins.plan_year_bins itself defaults to 50, which is what YearBinPars carries, but
   * AssignParams.year_bin_n_perm -- the one the pipeline actually uses -- is 40. The
   * pipeline default is the one that matters here, so it is set rather than inherited.
   */
  YearBinPars yearBin = [] { YearBinPars p; p.nPerm = 40; return p; }();
  /**@brief plans to reuse instead of planning; planning is the expensive part*/
  const std::map<std::string, std::map<std::string, BinPlan>>* yearBinPlans = nullptr;
  /**@brief compute every level above the first by marginalising it, not by refitting
   *
   * Off by default, which keeps the Python's behaviour: each level refits the model on
   * reference samples relabelled to that level. That is what makes a coarse level
   * unreliable. Pooling many countries into one population gives it the union of their
   * allele spectra, and a broad spectrum is a plausible fit for anything, so it
   * out-competes the narrow population the sample actually came from. Marginalising
   * instead -- P(region) as the sum of P(country) over that region's countries -- asks
   * the coarse question of the fine model, which is the question that was meant.
   */
  bool rollUp = false;
  /**@brief under yearBins, keep reference samples the binning could not place
   *
   * Off, which is a deliberate departure from the Python. A sample with no collection
   * year, or with a year no bin covers, used to keep its plain unit name and so became a
   * population of its own: every undated era of that place, pooled. Diffuse frequencies
   * from a mixed-era pool attract calls, and the pool competes with the same place's
   * proper bins. A real reference carries enough undated samples to make several such
   * pools, and a place whose samples are mostly undated can end up represented only by
   * one -- a confident call on a bare place name is the symptom.
   *
   * Turn it on only to reproduce the old behaviour or to keep a place that would
   * otherwise vanish, and check what the pool actually holds before trusting a call to it.
   */
  bool keepUndatedRefSamples = false;
  FreqPars freq;
  ScorePars score;
  TrimPars trim;
};

/**@brief Population label per reference sample at one level, empty where unlabelled
 */
[[nodiscard]] std::vector<std::string> labelRefSamples(
    const AlleleTable& ref,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::string& level);

/**@brief Reference counts for one level, over the candidate populations only
 *
 * Alleles are keyed by sequence and sorted, which is the layout the fitting layer wants
 * and the order Python's sorted-unique allele list imposes.
 *
 * The masks are what lets cross-validation run without copying the reference. A fold is
 * a subset of samples and loci, so it passes masks over the shared table rather than
 * building its own: a per-fold copy would duplicate the observations once per fold, and
 * folds run concurrently.
 *
 * @param sampleMask if non-null, only samples whose entry is non-zero contribute
 * @param locusMask if non-null, only loci whose entry is non-zero contribute
 */
[[nodiscard]] LevelCounts countsFor(const AlleleTable& ref,
                                    const std::vector<std::string>& labelOf,
                                    const std::vector<std::string>& candidates,
                                    const std::string& level,
                                    const std::vector<char>* sampleMask = nullptr,
                                    const std::vector<char>* locusMask = nullptr);

/**@brief Resolve part of an AlleleTable against a model without materialising strings
 *
 * Same result as resolveTestSet on parallel name/sequence vectors, but it maps the
 * table's own locus and allele indices onto the model's once and then makes a single pass
 * over the observations. The string form allocates a name and a sequence string for every
 * observation it touches, so a fold's working set dwarfs the shared table it was taken
 * from, once per thread; this costs one small index map instead. Cross-validation is the
 * caller that makes that matter.
 *
 * @param sampleMask if non-null, only samples whose entry is non-zero are included
 * @param locusMask if non-null, only loci whose entry is non-zero are included
 */
[[nodiscard]] TestSet resolveTestSetFromTable(const GeoRefModel& model,
                                              const AlleleTable& t,
                                              const std::vector<char>* sampleMask = nullptr,
                                              const std::vector<char>* locusMask = nullptr);

/**@brief What one geographic level produced
 */
struct LevelResult {
  std::string level;
  GeoRefModel model;
  std::vector<SampleScore> scores;
  std::vector<LocationEstimate> locations;
  /**@brief reference samples behind each population, aligned to model.popName
   *
   * Reported because a population's size is the first thing to check about a call made to
   * it, and the caller cannot recover it from the model: the frequency tables are
   * weighted and smoothed, so nothing in them counts samples.
   */
  std::vector<uint32_t> popN;
  std::vector<std::string> droppedPops;    /**< below minSamplesPerPop*/
  std::vector<uint32_t> droppedPopN;
  std::string skipped;                     /**< non-empty if the level produced nothing*/
  /**@brief the level this was marginalised from, empty when the model was fitted here
   *
   * Set only by rollUpLevel. It is worth reporting because the two kinds of row answer
   * different questions and a reader cannot tell them apart from the numbers alone.
   */
  std::string rolledFrom;
  /**@brief populations of the base level that carried no label at this level
   *
   * They keep their own name as a group of their own rather than being discarded,
   * because discarding them would renormalise their posterior mass onto the groups that
   * remain -- silently, and in the direction that makes every surviving call look more
   * confident than the model said.
   */
  std::vector<std::string> ungrouped;
};

struct AssignResult {
  MatchReport match;
  std::vector<LevelResult> levels;
  /**@brief per level, bin label -> the plain unit it came from
   *
   * Empty unless year binning ran. This is what lets a caller report either, and what
   * cross-validation must use: comparing a binned prediction against an unbinned truth
   * marks every binned population unevaluable, which is the defect this port does not
   * reproduce.
   */
  std::map<std::string, std::map<std::string, std::string>> parentOf;
  [[nodiscard]] const LevelResult* find(const std::string& level) const;
};

/**@brief Marginalise one level's posteriors onto a coarser labelling
 *
 * P(group) is the sum of P(population) over the populations in that group, and the
 * group's log-likelihood is the logsumexp of theirs -- the marginal likelihood, not the
 * best member's. Ranking and the margin to the runner-up use the log-likelihood and the
 * posterior carries whatever prior the base level used, which is how a fitted level
 * already behaves.
 *
 * This exists because refitting at a coarse level measures the wrong thing. Measured on
 * a Honduras clone (HB3) against a 44-locus PfPHAST panel and a 45-country reference:
 * fitted at country level it is Honduras at posterior 0.93, refitted at region level it
 * is Central West Africa at 0.86 -- the wrong continent -- because pooled
 * "South America - North" is dominated by Guyana and Colombia and Honduras's 30 samples
 * are swamped. The same shape appears wherever the true origin is a small country inside
 * a well-sampled region.
 *
 * @param base the fitted level to marginalise, which must carry scores
 * @param newLevel the name the result reports
 * @param groupOf base population name -> group name; a population absent from this
 *        becomes a group of its own, and is named in the result's `ungrouped`
 * @param groupCoords group name -> centroid, for the location estimate
 */
[[nodiscard]] LevelResult rollUpLevel(
    const LevelResult& base, const std::string& newLevel,
    const std::unordered_map<std::string, std::string>& groupOf,
    const std::unordered_map<std::string, Coord>& groupCoords);

/**@brief Assign test samples at every requested level
 *
 * @param ref prepared or raw reference allele table; prepared here either way
 * @param test the test set, from a PMO or a flat table
 * @param countryOfSample reference sample name -> country
 * @param geo country -> {level -> label}
 * @param countryOrder the geo table's row order, for level centroids
 * @param pars everything tunable
 *
 * Refuses, by throwing, when the panels do not overlap well enough to assign on. That is
 * deliberate: a ranking built mostly on the novel-allele floor looks like an answer.
 */
/**@brief Relabel one level's populations as place-and-year bins
 *
 * Declared here and defined in geo_yearbins.cpp, so the pipeline can call into the
 * binning layer without including it.
 *
 * @param labelOf in/out: per reference sample, the population label
 * @param yearOf per reference sample, collection year or INT32_MIN
 * @param plans plans to use, or null to plan from this reference
 * @return bin label -> the plain unit it came from
 */
[[nodiscard]] std::map<std::string, std::string> applyYearBinsToLabels(
    const AlleleTable& ref, std::vector<std::string>& labelOf,
    const std::vector<int32_t>& yearOf, const std::string& level,
    const std::map<std::string, BinPlan>* plans, const YearBinPars& pars,
    bool keepUnbinned);

[[nodiscard]] AssignResult assign(
    AlleleTable ref, AlleleTable test,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder,
    const CentroidLookup& centroids, const AssignPars& pars,
    const std::vector<int32_t>& yearOfRefSample = {});

}  // namespace geoassign
}  // namespace njhseq
