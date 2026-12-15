#pragma once
// Cross-validation of a labelled reference, and the metrics that matter for it.
//
// Ports microhapgeo.lib.evaluate. Repeated stratified splits rather than leave-one-out,
// which estimates the same quantity with far fewer fits.
//
// Read balanced accuracy, not accuracy. Reference panels are wildly unbalanced -- a
// country may hold 2000 samples or 27 -- so a model that sends everything to the large
// countries scores well on plain accuracy while being useless for the small ones.
// Balanced accuracy (mean per-group recall) and the count of groups with zero recall are
// the honest summaries, and they are what the hierarchical prior exists to improve.
//
// Two things about this port are deliberate and are not incidental details:
//
// 1. A fold copies nothing. Python slices the reference frame per fold; here a fold is a
//    pair of masks over one shared read-only AlleleTable. Copying the observations
//    instead would cost that much again per fold, and folds run concurrently, so the
//    cost is multiplied by the pool. This is also what makes threads usable --
//    the three _init_worker / _init_worker_pickled / _run_worker functions in the Python
//    exist only to get a large frame past pickling and the GIL, and they have no analogue
//    here.
// 2. Splits can be supplied from outside. numpy's PCG64 and shuffle are not reproducible
//    from C++ without reimplementing both, so the fold machinery and the metrics are
//    verified against the oracle on identical supplied splits, and the splitter is
//    checked separately on its own properties. Mixing those two would mean a harness that
//    can only compare distributions, which is much weaker than this layer can manage.

#include "njhseq/GeoAssign/GeoPipeline.hpp"
#include "njhseq/GeoAssign/GeoYearBinsFwd.hpp"

#include <cstdint>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace njhseq {
namespace geoassign {

/**@brief One train/test split, as masks over the reference's samples*/
struct Split {
  std::vector<char> inTrain;
  std::vector<char> inTest;
  [[nodiscard]] uint32_t nTrain() const;
  [[nodiscard]] uint32_t nTest() const;
};

/**@brief Hold out `propTest` of each group
 *
 * Groups with a single sample go entirely to training: they cannot be evaluated, and
 * removing them from the reference would only shrink it.
 *
 * `clusterOf`, when non-empty, holds out whole *collections* rather than individual
 * samples. Use it whenever a group's samples come from a few field collections, because
 * infections sampled from one clinic in one season share haplotypes: a plain random split
 * then puts close relatives on both sides and each held-out sample finds its own cousins
 * in the training half. On a real panel that lifted one country's recall from 0.77 to
 * 0.90, which in turn made an ordinary test set look anomalous.
 *
 * @param groupOf per sample, the group to stratify on; empty entries are left out
 * @param clusterOf per sample, the collection id, or empty for a plain random split
 */
[[nodiscard]] Split stratifiedSplit(const std::vector<std::string>& groupOf,
                                    const std::vector<std::string>& clusterOf,
                                    double propTest, std::mt19937_64& rng);

/**@brief One-vs-rest statistics for a single true class*/
struct ClassStats {
  std::string group;
  double recall = std::numeric_limits<double>::quiet_NaN();
  double precision = std::numeric_limits<double>::quiet_NaN();
  double specificity = std::numeric_limits<double>::quiet_NaN();
  double npv = std::numeric_limits<double>::quiet_NaN();
  double f1 = std::numeric_limits<double>::quiet_NaN();
  uint32_t nTrue = 0;
};

/**@brief Gorodkin's multiclass Matthews correlation coefficient*/
[[nodiscard]] double multiclassMcc(const std::vector<std::string>& yTrue,
                                   const std::vector<std::string>& yPred);

/**@brief One-vs-rest recall, precision, specificity, NPV and F1 per true class
 *
 * Over the sorted distinct values of `yTrue` only, which is what numpy's unique gives.
 */
[[nodiscard]] std::vector<ClassStats> perClassStats(const std::vector<std::string>& yTrue,
                                                    const std::vector<std::string>& yPred);

/**@brief What one fold measured at one level*/
struct FoldLevel {
  uint32_t boot = 0;
  std::string level;
  double accuracy = 0;
  double balancedAccuracy = 0;
  double mcc = 0;
  uint32_t nZeroRecall = 0;
  uint32_t nGroups = 0;
  uint32_t nTest = 0;
  std::vector<ClassStats> perGroup;
  std::map<std::string, double> trueAvail;
  std::map<std::pair<std::string, std::string>, uint32_t> confusion;
};

/**@brief What cross-validation compares a prediction against
 *
 * The Python has a defect here that this port does not reproduce. With year binning on --
 * which is the shipping default -- `_one_split` takes its candidate set from the BINNED
 * prediction frame and its truth from the UNBINNED geographic labels, so every binned
 * population fails the `evaluable` test and `exclude_unevaluable` drops it. On the
 * measured reference that left 1 of 12 groups and an MCC of exactly 0.000, which reads
 * as "no better than chance" when it means "nothing was measured".
 *
 * `rollUpToParent`, the default, maps a binned prediction back to its plain unit before
 * comparing. That is the question cross-validation actually answers: is the COUNTRY
 * right. Mapping the truth forward into bins instead would make recall depend on how many
 * bins a place happens to have, which is sampling depth rather than geography.
 */
enum class BinTruth {
  rollUpToParent,   /**< compare units: roll a binned prediction back to its parent*/
  asBinned,         /**< compare bins: reproduces the Python's behaviour, for contrast*/
};

struct CvPars {
  uint32_t nBoot = 10;
  uint64_t seed = 0;
  uint32_t nJobs = 1;
  double propTest = 0.5;
  /**@brief drop held-out samples whose true group was never a candidate
   *
   * On by default, so the metrics describe only groups the model was given a chance to
   * get right rather than mixing in ones it could not have named.
   */
  bool excludeUnevaluable = true;
  AssignPars assign;
  /**@brief per reference sample, collection year or INT32_MIN; needed for year binning*/
  std::vector<int32_t> yearOfSample;
  /**@brief test-sample names per fold; when set, the splitter is not used*/
  std::vector<std::vector<std::string>> suppliedSplits;
  /**@brief how a binned prediction is compared to a geographic truth*/
  BinTruth binTruth = BinTruth::rollUpToParent;
};

struct LevelSummary {
  std::string level;
  double meanAccuracy = 0, sdAccuracy = 0;
  double meanBalancedAccuracy = 0, sdBalancedAccuracy = 0;
  double meanNZeroRecall = 0, meanNGroups = 0;
  double meanMcc = 0, sdMcc = 0;
  double meanNTest = 0;
  uint32_t nBoot = 0;
};

struct GroupSummary {
  std::string level, group;
  double meanRecall = 0, sdRecall = 0;
  double meanPrecision = 0, meanF1 = 0, meanSpecificity = 0, meanNpv = 0;
  double meanNTest = 0, meanTrueAvail = 0;
  uint32_t nBoot = 0;
  uint32_t totalNSamples = 0;
};

/**@brief Where a group's samples went when they went wrong*/
struct MisRow {
  std::string level, trueGroup, assignedTo;
  uint32_t rank = 0, nMisassigned = 0;
  double fracOfTrueGroup = 0;
};

struct CvResult {
  std::vector<LevelSummary> perLevel;
  std::vector<GroupSummary> perGroup;
  std::vector<MisRow> mis;
  std::vector<FoldLevel> folds;      /**< the raw per-fold rows, for a dump*/
  uint32_t foldsRun = 0;
  uint32_t foldsSkipped = 0;
  std::vector<std::string> warnings;
};

/**@brief Run one fold and measure it
 *
 * Exposed because the harness drives it directly on a supplied split.
 */
[[nodiscard]] std::vector<FoldLevel> runFold(
    uint32_t boot, const AlleleTable& ref, const Split& split,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder, const CentroidLookup& centroids,
    const CvPars& pars);

/**@brief Repeated stratified-split cross-validation of a labelled reference
 *
 * @param clusterOf per reference sample, the collection id, or empty for a random split
 */
[[nodiscard]] CvResult crossValidate(
    const AlleleTable& ref,
    const std::unordered_map<std::string, std::string>& countryOfSample,
    const std::unordered_map<std::string, std::unordered_map<std::string, std::string>>& geo,
    const std::vector<std::string>& countryOrder, const CentroidLookup& centroids,
    const std::unordered_map<std::string, std::string>& clusterOfSample,
    const CvPars& pars);

}  // namespace geoassign
}  // namespace njhseq
