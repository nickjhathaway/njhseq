#pragma once
// The hierarchical population allele-frequency model.
//
// Ports microhapgeo.lib.freqs.estimate_freqs. Frequencies are a Dirichlet posterior with
// an informative shared prior:
//
//     p_pop(a) = (count_pop(a) + kappa * p_prior_pop(a)) / (N_pop + kappa)
//
// with p_prior_pop one of
//   flat     uniform over the alleles seen at that locus
//   global   every population weighted equally, so a large reference does not define
//            the prior
//   spatial  a distance-weighted average over the OTHER populations, the one-step
//            analogue of SCAT's Gaussian-process smoothing
//
// A flat Dirichlet is not an option here: its smoothing mass shrinks as N grows, so an
// unseen allele is priced more cheaply in a small reference than a large one, which
// rewards small populations for their ignorance.

#include <cstddef>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace njhseq {
namespace geoassign {

enum class Prior { spatial, global_, flat };

[[nodiscard]] Prior priorFromName(const std::string& name);
[[nodiscard]] std::string priorName(Prior p);

struct FreqPars {
  double kappa = 10.0;        /**< prior strength in pseudo-samples; higher shrinks harder*/
  Prior  prior = Prior::spatial;
  double rhoKm = 1000.0;      /**< spatial length scale*/
  double novelMass = 1e-6;    /**< mass held back for alleles seen nowhere at all*/
};


/**@brief Row-normalised exp(-d/rho) neighbour weights, diagonal zeroed
 *
 * A population with no coordinate gets uniform weights over the others, degrading that
 * row to the global prior rather than failing. The diagonal is zero because the
 * population's own data already enters through the likelihood.
 *
 * @param pops population labels, in the order used throughout
 * @param coords lat/lon by population, missing entries allowed
 * @param rhoKm the length scale
 * @return row-major (pops x pops)
 */
[[nodiscard]] std::vector<double> neighbourWeights(
    const std::vector<std::string>& pops,
    const std::unordered_map<std::string, std::pair<double, double>>& coords,
    double rhoKm);

/**@brief Smoothed frequencies for every population at one level
 *
 * Built from the reference counts of GeoRefCounts. Carries a row for every
 * (population, locus, allele) with positive probability, which is every allele seen at
 * the locus for every population, since the prior is positive wherever any population
 * has data. That is what lets the scorer treat "this population has not seen this
 * allele" as an ordinary low probability rather than a special floor.
 */
struct GeoRefModel {
  std::string level;
  std::vector<std::string> popName;
  std::vector<std::string> targetName;             /**< by locus index*/
  /**@brief allele sequences per locus, sorted, which fixes the allele index*/
  std::vector<std::vector<std::string>> alleleSeq;
  /**@brief log frequency, row-major (pops x alleles) per locus*/
  std::vector<std::vector<double>> logFreq;
  /**@brief frequency, row-major (pops x alleles) per locus*/
  std::vector<std::vector<double>> freq;
  /**@brief whether a population had any data at a locus, (pops) per locus*/
  std::vector<std::vector<char>> typed;

  [[nodiscard]] size_t nLoci() const { return targetName.size(); }
  [[nodiscard]] size_t nPops() const { return popName.size(); }
  [[nodiscard]] double logFreqAt(size_t locus, size_t pop, size_t allele) const {
    return logFreq[locus][pop * alleleSeq[locus].size() + allele];
  }
  [[nodiscard]] size_t bytes() const;
};

/**@brief Counts for one level: weight per (population, locus, allele)
 *
 * Deliberately separate from the model so a level can be re-accumulated without
 * re-reading the reference, and so cross-validation can re-fit per fold.
 */
struct LevelCounts {
  std::string level;
  std::vector<std::string> popName;
  std::vector<std::string> targetName;
  std::vector<std::vector<std::string>> alleleSeq;  /**< per locus*/
  std::vector<std::vector<double>> count;           /**< row-major (pops x alleles) per locus*/
};

/**@brief Cap each population's summed weight at a locus, 0 for no cap
 *
 * Limits how sharp any single population's estimate may become, which is the other half
 * of making a 2000-sample country comparable to a 30-sample one. Scaling a
 * (population, locus) row leaves the observed frequencies untouched and only lowers the
 * weight the likelihood gives them, so this is a cap on confidence, not on data.
 *
 * It belongs to the counts stage, not the fit, because that is where raw_counts applies
 * it: a dump of the counts has to show the capped values to mean anything.
 */
void applyEffectiveNCap(LevelCounts& counts, double maxEffectiveN);

/**@brief Fit the model from counts
 *
 * @param counts per (population, locus, allele) weights
 * @param coords population coordinates, only read for the spatial prior
 * @param pars kappa, prior, rho, novel mass, effective-n cap
 */
[[nodiscard]] GeoRefModel estimateFreqs(
    const LevelCounts& counts,
    const std::unordered_map<std::string, std::pair<double, double>>& coords,
    const FreqPars& pars);

}  // namespace geoassign
}  // namespace njhseq
