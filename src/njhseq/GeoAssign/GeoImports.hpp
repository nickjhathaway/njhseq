#pragma once
/*
 * Scanning a dataset for infections that do not look local -- a port of imports.py.
 *
 * The other half of Liu et al.: not "where did this traveller come from?" but "which of
 * these locally-collected infections was actually imported?".
 *
 * The dataset supplies its own reference. Partition it into folds; for each fold build
 * the local population's frequencies from THE OTHER FOLDS and score the held-out fold
 * against those plus a background of other countries. Every sample is scored exactly
 * once, never against a reference containing itself.
 *
 * Two cautions that belong next to every number this produces:
 *
 * An import is only detectable if its true origin is in the background reference, or at
 * least if some background population resembles it more than the local one does. A
 * sample from a country with no reference data will usually still be called local, so the
 * ABSENCE of a flag is weak evidence.
 *
 * And a border is not a border. Parasite populations do not stop at national lines, so
 * infections collected near one genuinely share ancestry with the neighbour. Those show
 * up as split posteriors rather than confident foreign calls, which is why the scan
 * reports the whole posterior vector and a continuous location, not a yes/no verdict.
 */

#include "njhseq/GeoAssign/GeoGeography.hpp"
#include "njhseq/GeoAssign/GeoPipeline.hpp"
#include "njhseq/GeoAssign/GeoYearBins.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>

namespace njhseq {
namespace geoassign {

/**@brief Below this many reference samples a population is an unreliable donor label
 *
 * Calibrated by spike-in on the 48-locus PfPHAST reference: how often a population was
 * named as the donor, relative to its share of the reference, correlated with its size at
 * Spearman rho -0.94. Populations holding 1.6% of the reference collectively took 57% of
 * the donor calls. Raising the floor from 10 to 60 took donor accuracy from 24% to 43%
 * and cost 6 points of sensitivity.
 */
inline constexpr uint32_t IMP_SMALL_REF_N = 60;

/**@brief Standardise with the median and MAD, so outliers cannot inflate their own scale
 *
 * Falls back to the standard deviation (ddof=0) when the MAD is zero or undefined, which
 * happens once more than half the values are identical.
 */
[[nodiscard]] std::vector<double> robustZ(const std::vector<double>& v);

/**@brief Assign every sample to exactly one fold
 *
 * Deterministic given the seed, so a scan can be repeated and compared -- but NOT
 * bit-comparable with the Python, which shuffles with numpy's PCG64. Supply folds instead
 * when an exact comparison is wanted; see `ScanPars::suppliedFolds`.
 */
[[nodiscard]] std::vector<uint32_t> makeFolds(
    const std::vector<std::string>& sampleNames, uint32_t nFolds, uint64_t seed);

/**@brief Candidate populations whose reference is too small to trust as a donor label
 *
 * They are NOT excluded. A small population can still be the right answer, and dropping
 * it silently would hide a real import from a country with little data.
 */
[[nodiscard]] std::vector<std::pair<std::string, uint32_t>> smallDonorPopulations(
    const std::unordered_map<std::string, std::string>& countryOfSample,
    uint32_t minSamplesPerPop, uint32_t floor = IMP_SMALL_REF_N);

struct ScanPars {
  uint32_t nFolds = 5;
  uint64_t seed = 0;
  std::string level = "country";
  AssignPars assign;
  /**@brief per test sample index, its fold; empty to generate them*/
  std::vector<uint32_t> suppliedFolds;
  /**@brief score only these samples, keeping every sample eligible as a peer
   *
   * Stage two of the de novo flow: having flagged a handful of samples with no reference,
   * only those need a foreign call. Folds are still built over the WHOLE dataset, so each
   * fold's peers -- and therefore its reference model and its usable panel -- are exactly
   * what a full scan would build. The per-sample scores are then the full scan's scores,
   * because a sample's likelihood depends on the model and on its own observations, and
   * neither moves when another held-out sample is left unscored.
   *
   * It does NOT make the standardised statistics available: `foreignAffinity`'s z and
   * `groupAffinity`'s are taken across the dataset, so a restricted scan has nothing to
   * standardise against. Use it for attribution, not for the affinity ranking.
   */
  std::unordered_set<std::string> restrictTo;
};

/**@brief One (sample, population) row of the long-form scan result
 *
 * This is the whole posterior vector, not a verdict, because a border is not a border.
 */
struct ScanRow {
  std::string sampleName;
  std::string population;
  double loglik = 0;
  double meanLoglik = 0;
  double posterior = 0;
  uint32_t rank = 0;          /**< 1 is the top call*/
  uint32_t nLoci = 0;
  double novelAlleleFrac = 0;
};

/**@brief One row per sample: how well it fits home, and what the alternative is*/
struct ScanSummaryRow {
  std::string sampleName;
  std::string topCall;
  double topPosterior = 0;
  double topLoglik = 0;
  double meanLoglik = 0;
  uint32_t nLoci = 0;
  double novelAlleleFrac = 0;
  double assumedPosterior = std::numeric_limits<double>::quiet_NaN();
  double assumedLoglik = std::numeric_limits<double>::quiet_NaN();
  uint32_t assumedRank = 0;   /**< 0 when the assumed population was not a candidate*/
  std::string topForeign;
  double foreignPosterior = std::numeric_limits<double>::quiet_NaN();
  double foreignLoglik = std::numeric_limits<double>::quiet_NaN();
  double foreignMargin = std::numeric_limits<double>::quiet_NaN();
  bool looksImported = false;
  LocationEstimate location;
};

struct ScanResult {
  std::vector<ScanRow> full;
  std::vector<ScanSummaryRow> summary;
  std::vector<std::string> warnings;
  uint32_t nDroppedBackground = 0;   /**< background samples also in the scanned set*/
  /**@brief the fold each scanned sample fell in, parallel to the PREPARED test table
   *
   * Carried out so a second stage can be handed exactly these folds. The assignment is
   * deterministic in (sample names, nFolds, seed) and so would be reproduced anyway, but
   * reproducing it depends on the two stages preparing the table identically; passing it
   * back makes the two stages agree on who is a peer by construction.
   */
  std::vector<uint32_t> foldOf;
  bool hasBackground = false;
};

/**@brief Score every sample against a reference built from its own peers
 *
 * `backgroundRef` supplies the other candidate populations and is OPTIONAL. Without one
 * the only candidate is the sample's own peers, which still answers "does this sample fit
 * where it was collected?" -- see `localFit`. What it cannot answer is where ELSE a
 * sample might be from: with nothing to compare against there is no margin, no affinity
 * and no donor label, and those fields stay NaN.
 *
 * Any background sample that also appears in `test` is dropped, because a sample must
 * never help build the reference it is scored against.
 */
[[nodiscard]] ScanResult scanDataset(
    const AlleleTable& test, const std::string& assumedCountry,
    const AlleleTable* backgroundRef,
    const std::unordered_map<std::string, std::string>& backgroundCountry,
    const std::unordered_map<std::string, int32_t>& backgroundYear,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder,
    const CentroidLookup& centroids, const ScanPars& pars);

/**@brief Condense the long form into one row per sample, strongest margin first*/
[[nodiscard]] std::vector<ScanSummaryRow> summarizeScan(
    const std::vector<ScanRow>& full, const std::string& assumedCountry,
    const std::unordered_map<std::string, Coord>& coords);

/**@brief Candidate imports, strongest evidence first
 *
 * `minMargin` is in log-likelihood units summed over loci, so it scales with panel size.
 * Compare it against the spread of `foreignMargin` in your own data, never to a threshold
 * carried over from another panel.
 */
[[nodiscard]] std::vector<ScanSummaryRow> rankCandidates(
    const std::vector<ScanSummaryRow>& summary, double minMargin = 0.0,
    uint32_t minLoci = 0);

struct LocalFitRow {
  std::string sampleName;
  double assumedMeanLoglik = 0;
  double assumedLoglik = 0;
  uint32_t nLoci = 0;
  double novelAlleleFrac = 0;
  double lociFrac = 0;
  double localZ = 0;
  double novelZ = 0;
};

/**@brief How well does each sample fit its own local population? No foreign reference needed
 *
 * The reference-free half of import detection. It answers what the posterior cannot: the
 * posterior says which candidate fits BEST, never whether any fits WELL.
 *
 * `localZ` is the robust z of mean_loglik under the sample's own peers, so NEGATIVE means
 * a worse fit than its peers -- rank ascending. `novelZ` is the robust z of the share of
 * alleles seen nowhere in the reference; the novel-allele penalty is population
 * independent, so it cannot move a ranking between populations and carries information no
 * margin or affinity score can.
 *
 * `minLociFrac` drops thin samples BEFORE the z-scores are computed, so they neither top
 * the ranking nor define the scale everything else is measured against. A fraction rather
 * than a count, so the threshold transfers between panels.
 *
 * A poor local fit is NOT by itself an import. Low coverage, contamination and a trimming
 * mismatch all produce the same signature, and a trimming mismatch in particular drives
 * the novel fraction to nearly 1 for every sample at once. Check the overlap report first.
 */
[[nodiscard]] std::vector<LocalFitRow> localFit(
    const std::vector<ScanRow>& full, const std::string& assumedCountry,
    double minLociFrac = 0.0, std::vector<std::string>* notes = nullptr);

/**@brief How a sample is called an outlier, with no foreign reference consulted
 *
 * This is the de novo stage. It asks only "does this sample fit where it was collected?",
 * which `localFit` answers from the sample's own peers, so it runs on a dataset with no
 * background reference at all.
 *
 * Both thresholds are in robust-z units, so they are relative to the dataset's OWN
 * spread, not to an absolute null. A sample at localZ -4 is unusual among its peers; it
 * is not thereby shown to be imported, and the number is not a p-value. Two consequences
 * worth holding on to:
 *
 *  - The scale is set by the dataset. If a large share of it is imported, the median and
 *    MAD move with them and the flags under-call. Robust standardisation buys tolerance
 *    up to roughly half the data, not immunity.
 *  - A poor local fit is not the same event as preferring a foreign population, and it
 *    barely predicts one; `attributeOutliers` carries the measurement. Treat this as a
 *    detector that works without a reference, not as a cheap first pass before one.
 *  - A poor local fit is not specific to import. Low coverage, contamination and a
 *    trimming mismatch between test and reference all produce it, and a trimming mismatch
 *    drives the novel fraction to nearly 1 for every sample at once. `minLociFrac` is
 *    here for the first of those; the match report covers the third.
 */
struct OutlierPars {
  /**@brief drop samples typed at under this fraction of the panel BEFORE standardising*/
  double minLociFrac = 0.5;
  /**@brief flag at or below this robust z of the per-locus local log-likelihood*/
  double localZMax = -3.0;
  /**@brief flag at or above this robust z of the novel-allele fraction; NaN disables*/
  double novelZMin = 3.0;
  /**@brief require BOTH signals rather than either*/
  bool requireBoth = false;
};

struct OutlierRow {
  std::string sampleName;
  double localZ = 0;
  double novelZ = 0;
  double lociFrac = 0;
  uint32_t nLoci = 0;
  double assumedMeanLoglik = 0;
  bool flagged = false;
  /**@brief which signals fired: "local_fit", "novel_alleles", or both comma-joined*/
  std::string reason;
};

/**@brief Stage one: flag outliers in a population without consulting any reference
 *
 * Returns every sample that survived the coverage filter, flagged or not, ordered worst
 * local fit first, so the ranking is readable even when nothing crosses the threshold.
 */
[[nodiscard]] std::vector<OutlierRow> flagOutliers(
    const std::vector<ScanRow>& full, const std::string& assumedCountry,
    const OutlierPars& pars, std::vector<std::string>* notes = nullptr);

struct AffinityRow {
  std::string sampleName;
  std::string foreignPopulation;
  double loglik = 0;
  double margin = 0;
  double z = 0;
};

/**@brief How unusual is each sample's affinity to each foreign population, versus its peers?
 *
 * The statistic for PARTIAL foreign ancestry rather than a wholly imported infection. A
 * sample carrying a quarter of its genome from an Ethiopian lineage is still called
 * Uganda, because three quarters of its loci say Uganda; the top call cannot see it. What
 * moves is its likelihood under Ethiopia specifically, relative to every other sample.
 *
 * The z is taken WITHIN each foreign population, which is also why a population's
 * reference size does not bias it.
 */
[[nodiscard]] std::vector<AffinityRow> foreignAffinity(
    const std::vector<ScanRow>& full, const std::string& assumedCountry);

/**@brief Per sample, the foreign population it is most unusually close to
 *
 * A high z with a still-negative margin is the recombinant signature: nowhere near being
 * called foreign, but a clear outlier in its affinity to one particular population.
 */
[[nodiscard]] std::vector<AffinityRow> topAffinity(
    const std::vector<AffinityRow>& affinity);

struct GroupAffinityRow {
  std::string sampleName;
  std::string group;
  double z = 0;
};

/**@brief Roll per-population affinities up to a coarser grouping, without a size bias
 *
 * Taking the highest z over the populations in each group is biased, and badly: a group
 * holding 17 populations gets 17 draws at the maximum while one holding 2 gets two, so
 * the wider group wins for no reason but its width. On this reference a group's share of
 * top hits correlates with its population count at Spearman 0.774, p = 0.002.
 *
 * The fix is to give every group the same number of draws: sample `k` populations from
 * each, take the maximum over those, repeat, and average. `k` defaults to the smallest
 * number of populations any group has.
 *
 * Draws come from `mt19937_64` and so are NOT bit-comparable with the Python's numpy
 * draws; supply them for an exact comparison.
 */
[[nodiscard]] std::vector<GroupAffinityRow> groupAffinity(
    const std::vector<AffinityRow>& affinity,
    const std::map<std::string, std::string>& groups, uint32_t k = 0,
    uint32_t nDraws = 200, uint64_t seed = 0,
    const std::vector<std::vector<std::string>>* suppliedDraws = nullptr);

/**@brief Stage two, optional: give each flagged sample a foreign country
 *
 * Attribution is a PER-SAMPLE quantity -- `foreignMargin` is one sample's likelihood under
 * a foreign population minus its likelihood under home -- so restricting it to the flagged
 * samples gives exactly the numbers a full scan would, and costs a fraction of the work.
 *
 * `foreignAffinity`'s z is NOT per-sample: it is standardised across the dataset, so it
 * must be computed from the whole scan and cannot be restricted this way. That is the
 * difference between asking "where else might THIS sample be from" and "which samples are
 * unusually close to Ethiopia"; only the first is available here.
 *
 * Donor identity is the weakest part of the answer. A thinly-referenced population
 * attracts calls out of proportion to its size, which is what `smallDonorPopulations`
 * warns about; and a neighbour sharing ancestry across a border looks like a donor without
 * being one. Read the margin as evidence that the sample does not fit home, and the name
 * as a hypothesis.
 */
struct AttributionRow {
  std::string sampleName;
  double localZ = 0;
  double novelZ = 0;
  bool flagged = false;            /**< whether stage one flagged it at all*/
  std::string reason;              /**< why stage one flagged it; empty if it did not*/
  std::string topForeign;
  double foreignMargin = std::numeric_limits<double>::quiet_NaN();
  double foreignPosterior = std::numeric_limits<double>::quiet_NaN();
  uint32_t assumedRank = 0;
  double assumedPosterior = std::numeric_limits<double>::quiet_NaN();
  bool prefersForeign = false;     /**< the margin is positive, not merely large*/
  bool donorThinlyReferenced = false;
  uint32_t donorRefSamples = 0;
  LocationEstimate location;
};

/**@brief Join the de novo flags to the foreign call, from an already-run scan
 *
 * Takes the scan's own summary, so it adds no scoring work; the background reference was
 * consulted when the scan ran. With no background there is nothing to attribute and the
 * foreign fields stay NaN.
 *
 * DO NOT use stage one to decide which samples stage two looks at. The two stages are
 * nearly independent, measured on 561 Uganda infections against a 44-country reference:
 * Spearman between localZ and foreignMargin is -0.23, the worst six local fits hold three
 * of the 39 samples that prefer a foreign population, and reaching half of them takes the
 * worst 100. The one infection in that dataset with independent evidence of import ranks
 * 92nd by local fit and 1st by foreign margin -- a z threshold tight enough to flag six
 * samples discards it before any country is named.
 *
 * So when a reference is available, scan everything and read the margin; `includeAll`
 * gives that joined table. Stage one earns its place where there is no reference to scan
 * against at all, and `ScanPars::restrictTo` where the caller already knows which samples
 * it cares about -- not as a screen.
 */
[[nodiscard]] std::vector<AttributionRow> attributeOutliers(
    const std::vector<OutlierRow>& outliers,
    const std::vector<ScanSummaryRow>& summary,
    const std::unordered_map<std::string, std::string>& backgroundCountry,
    uint32_t smallRefFloor = IMP_SMALL_REF_N, bool includeAll = false);

/**@brief Per sample, the group it is most unusually close to after balancing*/
[[nodiscard]] std::vector<GroupAffinityRow> topGroup(
    const std::vector<GroupAffinityRow>& table);

struct PerLocusRow {
  std::string sampleName;
  std::string locusName;
  std::string foreignPopulation;
  double deltaLoglik = 0;
};

/**@brief Per-locus log-likelihood difference between foreign populations and the local one
 *
 * For a shortlist, not a whole dataset. It answers what the summary scores cannot: is the
 * foreign signal spread thinly across every locus, or concentrated in a subset?
 *
 * Evenly spread favours a wholly imported infection, or a mis-specified reference.
 * Concentrated in a minority of loci is what recombination looks like: most of the genome
 * local, a segment not. With IBD between 0.125 and 0.25 you would expect roughly an
 * eighth to a quarter of loci carrying the foreign signal.
 *
 * Positive `deltaLoglik` means that locus prefers the foreign population.
 */
[[nodiscard]] std::vector<PerLocusRow> perLocusSupport(
    const AlleleTable& test, const GeoRefModel& model,
    const std::string& assumedCountry,
    const std::vector<std::string>* populations = nullptr,
    const std::vector<std::string>* samples = nullptr);

struct SupportProfileRow {
  std::string sampleName;
  std::string foreignPopulation;
  uint32_t nLoci = 0;
  double fracLociFavouring = 0;
  double sumPositiveDelta = 0;
  double topDecileShare = std::numeric_limits<double>::quiet_NaN();
  double meanDelta = 0;
};

/**@brief Summarise per-locus support into a mosaic-versus-uniform picture
 *
 * A high top-decile share with a modest locus fraction is the concentrated,
 * recombinant-like pattern; a locus fraction near or above a half with an even spread
 * points at a wholly foreign infection instead.
 */
[[nodiscard]] std::vector<SupportProfileRow> supportProfile(
    const std::vector<PerLocusRow>& perLocus);

}  // namespace geoassign
}  // namespace njhseq
