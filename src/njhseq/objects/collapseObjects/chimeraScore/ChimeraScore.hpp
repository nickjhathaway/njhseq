#pragma once
/*
 * ChimeraScore.hpp
 *
 *  Created on: Dec 3, 2026
 *
 * A density-free chimera score from how PCR template switching forms chimeras.
 *
 * For a candidate haplotype h that is a single crossover of a front parent F and an end parent E (both other
 * haplotypes of the same sample x target), the expected number of chimera reads is
 *   mu = sum over (F, E) pairs of N exp(mu0 + alpha_sample + lw log w + lfA log fF + lfB log fE + bpMid |bp - 0.5| + lsnps log snps)
 *     N      total reads in the sample x target
 *     w      number of possible breakpoints (the identical stretch between the last F/E difference before the switch and
 *            the first after it)
 *     fF, fE parent read fractions
 *     bp     breakpoint midpoint as a fraction of the length
 *     snps   number of differences between the parents
 * The shape constants were fitted once (Karamoja field targets; the lab controls give the same values) and are fixed.
 * Only mu0, one level per sample (alpha) and the negative binomial dispersion k are calibrated, per run, from the run's
 * own data: every single crossover of each sample x target's top two haplotypes, seen or not (ChimeraScoreCalibrator).
 *
 * Outputs per candidate:
 *   S   = log10(reads / mu)  how many times more reads than a chimera there would be expected to have
 *   LLR = log10[ (1 / (y log(N / cut))) / P_NB(y | mu, k, Y >= cut) ]  real (log-uniform reads) vs chimera
 *
 * Reference implementation and validation: Amplicon_Freq_COI_Benchmarking_Manuscript analyses/chimera_score
 * (score.py, simple_calibration.py, README.md sections 5-6, NJHSEQ_DESIGN.md).
 */

#include "njhseq/common.h"
#include "njhseq/objects/dataContainers/tables/table.hpp"

namespace njhseq {

/**@brief The fixed formation shape (exponents on the log covariates), see score.py SHAPE */
struct ChimeraScoreShape {
	double lw_ = 0.8897;     ///< log window (number of possible breakpoints)
	double lfA_ = 0.6733;    ///< log front parent fraction
	double lfB_ = 0.6537;    ///< log end parent fraction
	double bpMid_ = 0.8721;  ///< |breakpoint midpoint / length - 0.5|
	double lsnps_ = -0.3071; ///< log number of differences between the parents

	double term(double w, double fA, double fB, double bpMid, double snps) const;
};

/**@brief A run's calibration: mu0, NB dispersion k, real share pi, the read cut and the per-sample levels */
struct ChimeraScoreCalibration {
	double mu0_ = -8.0;
	double k_ = 0.3;
	double pi_ = 0.01;
	/**@brief the minimum reads a haplotype needs to be seen (the cluster cut-off of the calls being scored); processClusters
	 * keeps clusters with more than --clusterCutOff (default 10) reads, so the matching cut is --clusterCutOff + 1 */
	uint32_t cut_ = 11;
	std::unordered_map<std::string, double> sampleLevels_;

	/**@brief the level of the sample, 0 (the run average) for a sample not in the calibration */
	double sampleLevel(const std::string & sample) const;

	/**@brief write a two-section table: run-level terms (mu0, k, pi, cut) as rows "#term\tvalue", then sample\talpha */
	void writeTable(const bfs::path & fnp, bool overWrite) const;
	static ChimeraScoreCalibration readTable(const bfs::path & fnp);
};

namespace chimeraScore {

/**@brief log pmf of the negative binomial with mean mu and size k */
double nbLogPmf(double y, double mu, double k);

/**@brief P(Y < cut) for NB(mean mu, size k) by the pmf recursion p_{j+1} = p_j (k + j) / (j + 1) * mu / (k + mu),
 * clipped to [1e-300, 1 - 1e-15] like simple_calibration.py p_below (used in calibration) */
double nbProbBelow(double mu, double k, uint32_t cut);

/**@brief P(Y >= cut) for NB(mean mu, size k), computed with the regularized incomplete beta so it stays accurate when tiny */
double nbProbAtLeast(double mu, double k, uint32_t cut);

/**@brief log10 likelihood ratio real (log-uniform reads between cut and N) vs chimera (NB(mu, k) censored below cut) */
double llr(double reads, double mu, double totalReads, double k, uint32_t cut);

/**@brief log10(reads / mu) */
double sScore(double reads, double mu);

/**@brief one crossover of a sample x target's top two haplotypes (a calibration row), seen when reads >= cut */
struct CalibrationRow {
	std::string sample_;
	std::string target_;
	std::string seq_;      ///< the crossover sequence (used for the dominant-elsewhere cleaning)
	double reads_ = 0;     ///< reads of the crossover in this sample x target, 0 if absent
	double totalReads_ = 0;
	double w_ = 0;
	double fA_ = 0;
	double fB_ = 0;
	double bpMid_ = 0;
	double snps_ = 0;
};

/**@brief a haplotype and its reads in one sample x target */
struct HapReads {
	HapReads(std::string seq, double reads) : seq_(std::move(seq)), reads_(reads) {}
	std::string seq_;
	double reads_;
};

/**@brief every single crossover of the top two haplotypes (both >= minReads and >= minFrac, equal length) of one sample x
 * target, in both directions, with the crossover's reads looked up in haps (0 if absent), see score.py calibration_rows
 *
 * @param haps all haplotypes of the sample x target (any order, duplicates summed by the caller)
 */
std::vector<CalibrationRow> calibrationRows(const std::string & sample, const std::string & target,
		const std::vector<HapReads> & haps, double minReads = 10, double minFrac = 0.005);

/**@brief per target, the sequences that are a dominant haplotype (rank 1-2, >= minReads, >= minFrac) of some sample */
std::unordered_map<std::string, std::unordered_set<std::string>> dominantHaplotypes(
		const std::map<std::string, std::map<std::string, std::vector<HapReads>>> & hapsByTargetBySample,
		double minReads = 10, double minFrac = 0.1);

}  // namespace chimeraScore

/**@brief Grid-search calibration of mu0, per-sample levels and k (port of simple_calibration.py simple_calibrate)
 *
 * mu0 and the sample levels come from whether each calibration row was seen (reads >= cut):
 *   P(seen) = 1 - P(NB(mu, k) < cut),  maximise sum log-likelihood - alpha^2 / (2 tau^2)
 * k and pi (the share of calibration crossovers that are real haplotypes) come from the reads, as a mixture of the
 * censored NB (chimera) and a log-uniform (real). The two are alternated 3 times.
 */
class ChimeraScoreCalibrator {
public:
	struct Pars {
		uint32_t cut_ = 11; ///< see ChimeraScoreCalibration::cut_
		double tau_ = 1.2;      ///< prior sd of the sample levels (natural log)
		bool estimateK_ = true; ///< false: keep fixedK_
		double fixedK_ = 0.3;
		uint32_t rounds_ = 3;
		ChimeraScoreShape shape_;
	};

	explicit ChimeraScoreCalibrator(Pars pars);
	Pars pars_;

	ChimeraScoreCalibration calibrate(const std::vector<chimeraScore::CalibrationRow> & rows) const;

	/**@brief k and pi given each row's log mean (eta), by the 2-D grid of simple_calibration.py fit_k_pi */
	std::pair<double, double> fitKPi(const std::vector<chimeraScore::CalibrationRow> & rows,
			const std::vector<double> & eta) const;
};

/**@brief Options for collapser::scoreChimeras */
struct ChimeraScoreOpts {
	/**@brief use the score instead of the parent-frequency rule */
	bool use_ = false;
	ChimeraScoreShape shape_;
	std::shared_ptr<const ChimeraScoreCalibration> calibration_;
	/**@brief mark as chimeric when LLR < llrCutOff_ (or, with useS_, when S < sCutOff_)
	 *
	 * 1.5 with a calibration that drops crossovers dominant elsewhere: against the parent-fold 5x rule it flags fewer real
	 * haplotypes in field data (MOZ2018 WGS below 5%: 6.5% vs 29%; Karamoja: 27% vs 42%) for as many chimeras caught,
	 * and catches fewer lab-control chimeras (73% vs 94%, jackpots well above the model). Values 1-2 behave alike.
	 * See Amplicon_Freq_COI_Benchmarking_Manuscript analyses/chimera_score README section 8.
	 */
	double llrCutOff_ = 1.5;
	bool useS_ = false;
	double sCutOff_ = 0;
	/**@brief haplotypes that can be parents: >= minParentReads_ reads and >= minParentFrac_ of the sample x target */
	double minParentReads_ = 10;
	double minParentFrac_ = 0.005;
	/**@brief a (front, end) parent pair counts only when its switch window w (number of possible breakpoints) is at least
	 * this; a candidate with no such pair is not scored and not marked
	 *
	 * 4 is the parent-fold rule's spacing (ChimeraOpts::posSpacing_ 3: endPos + 3 < frontPos). Parents that differ at
	 * adjacent or near-adjacent bases are often real recombinant haplotypes (e.g. nanopore Dd2 mdr1 second copy, w 1),
	 * which the score otherwise flags. 1 turns the guard off. The calibration rows are not filtered.
	 */
	uint32_t minWindow_ = 4;
	/**@brief only clusters with more than this many reads are kept downstream (processClusters --clusterCutOff); the read cut
	 * used for a sample is the calibration's cut lowered to the smallest of these, so that a kept cluster below the
	 * calibration's cut (e.g. after a relative cluster cut-off) is still scored and the LLR is censored where the calls
	 * actually were. 0: every input cluster counts
	 */
	double keptAbove_ = 0;
};

}  // namespace njhseq
