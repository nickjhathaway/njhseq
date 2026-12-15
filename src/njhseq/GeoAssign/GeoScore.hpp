#pragma once
// Scoring samples against the population frequency model.
//
// Ports microhapgeo.lib.score. A sample's log-likelihood under population p is the
// WSAF-weighted sum of allele log-frequencies over loci:
//
//     LL(s, p) = sum_loci sum_alleles  wsaf(s, l, a) * log p_pop(l, a)
//
// Weighting by within-sample allele frequency is what lets polyclonal infections be
// scored directly, rather than restricting the analysis to monoclonal samples.
//
// locus_mode decides which loci enter that sum, and it matters far more than it looks.
// Under "union" a population with no data at a locus is charged a fixed floor for every
// allele there -- about 13.8 log units per missing locus, having nothing to do with the
// genotype in hand. On a two-country test that artefact alone manufactured a 582
// log-unit lead and reversed 400 of 400 calls. "intersect", the default, restricts to
// loci every candidate population was typed at, so the sum runs over an identical panel
// for every population and the comparison is fair.

#include "njhseq/GeoAssign/GeoFreqs.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace njhseq {
namespace geoassign {

enum class LocusMode { intersect, union_ };

[[nodiscard]] LocusMode locusModeFromName(const std::string& name);
[[nodiscard]] std::string locusModeName(LocusMode m);

/**@brief log-probability charged for an allele seen nowhere in the reference at a locus
 *
 * Identical across populations, so it cannot change a ranking; it flags novelty and
 * keeps the likelihood finite.
 */
inline const double DEFAULT_NOVEL_LOGP = -13.815510557964274;  // log(1e-6)

struct ScorePars {
  LocusMode locusMode = LocusMode::intersect;
  /**@brief fraction of candidate populations that must be typed at a locus, under intersect
   *
   * 1.0 is the strict reading. Relaxing it trades a little fairness for a larger panel
   * when one small population lacks a locus everything else has.
   */
  double minPopsTyped = 1.0;
  double novelLogP = DEFAULT_NOVEL_LOGP;
};

/**@brief One test observation, already keyed against the model
 */
struct TestObs {
  uint32_t samp;
  uint32_t locus;    /**< index into GeoRefModel.targetName*/
  uint32_t allele;   /**< index into GeoRefModel.alleleSeq[locus], or NOVEL*/
  double   wsaf;
  static constexpr uint32_t NOVEL = UINT32_MAX;
};

/**@brief A test set resolved against a model, with what did not resolve
 *
 * The unmatched counts are the raw material for the test-versus-reference report: a
 * caller needs to know that a panel barely overlaps before it reads any assignment.
 */
struct TestSet {
  std::vector<std::string> sampleName;
  std::vector<TestObs> obs;
  std::vector<std::string> unmatchedLocus;  /**< test loci absent from the model*/
  uint64_t obsInUnmatchedLocus = 0;
  uint64_t obsNovelAllele = 0;              /**< locus matched, allele did not*/
  uint64_t obsMatched = 0;
};

/**@brief Scores for one sample against every candidate population
 */
struct SampleScore {
  uint32_t samp = 0;
  /**@brief filled in by the pipeline, so a caller holding only this can name the sample*/
  std::string sampleName;
  std::vector<double> loglik;        /**< by population index*/
  std::vector<double> posterior;
  std::vector<uint32_t> ranked;      /**< population indices, best first*/
  uint32_t nLoci = 0;                /**< distinct usable loci the sample carries*/
  uint32_t nRows = 0;                /**< allele observations on those loci*/
  uint32_t nNovel = 0;
  [[nodiscard]] double novelAlleleFrac() const {
    return double(nNovel) / double(nRows > 0 ? nRows : 1);
  }
  [[nodiscard]] double meanLoglik(size_t pop) const {
    return loglik[pop] / double(nLoci);
  }
  /**@brief lead of the best population over the runner-up, NaN with fewer than two
   */
  [[nodiscard]] double marginToNext() const;
};

/**@brief Which loci the scorer may use
 *
 * @return one flag per locus of the model
 */
[[nodiscard]] std::vector<char> usableLoci(const GeoRefModel& model, const ScorePars& pars);

/**@brief Resolve a test set against a model by locus name and allele sequence
 *
 * Name and sequence, never index: a test PMO numbers its own targets and haplotypes, and
 * nothing makes those agree with the reference's numbering.
 */
[[nodiscard]] TestSet resolveTestSet(const GeoRefModel& model,
                                     const std::vector<std::string>& sampleName,
                                     const std::vector<std::string>& locusOf,
                                     const std::vector<std::string>& seqOf,
                                     const std::vector<uint32_t>& sampOf,
                                     const std::vector<double>& wsafOf);

/**@brief Score every test sample against every candidate population
 *
 * @param priors optional population prior for the posterior; uniform when empty
 *
 * The posterior is over the candidate list only, so it says which of these populations
 * fits best and never whether any of them fits well. meanLoglik and novelAlleleFrac are
 * what answer that.
 */
[[nodiscard]] std::vector<SampleScore> scoreSamples(
    const GeoRefModel& model, const TestSet& test, const ScorePars& pars,
    const std::unordered_map<std::string, double>& priors = {});

}  // namespace geoassign
}  // namespace njhseq
