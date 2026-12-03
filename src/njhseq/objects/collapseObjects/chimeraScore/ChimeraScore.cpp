/*
 * ChimeraScore.cpp
 *
 *  Created on: Dec 3, 2026
 */

#include "ChimeraScore.hpp"
#include "njhseq/IO/InputStream.hpp"
#include "njhseq/IO/OutputStream.hpp"

#include <boost/math/special_functions/beta.hpp>

namespace njhseq {

double ChimeraScoreShape::term(double w, double fA, double fB, double bpMid,
		double snps) const {
	return lw_ * std::log(w) + lfA_ * std::log(fA) + lfB_ * std::log(fB)
			+ bpMid_ * bpMid + lsnps_ * std::log(std::max(snps, 1.0));
}

double ChimeraScoreCalibration::sampleLevel(const std::string & sample) const {
	auto search = sampleLevels_.find(sample);
	return sampleLevels_.end() == search ? 0.0 : search->second;
}

void ChimeraScoreCalibration::writeTable(const bfs::path & fnp, bool overWrite) const {
	OutOptions outOpts(fnp);
	outOpts.overWriteFile_ = overWrite;
	OutputStream out(outOpts);
	out << std::setprecision(10);
	out << "#mu0\t" << mu0_ << "\n";
	out << "#k\t" << k_ << "\n";
	out << "#pi\t" << pi_ << "\n";
	out << "#cut\t" << cut_ << "\n";
	out << "sample\talpha" << "\n";
	std::map<std::string, double> sorted(sampleLevels_.begin(), sampleLevels_.end());
	for (const auto & lev : sorted) {
		out << lev.first << "\t" << lev.second << "\n";
	}
}

ChimeraScoreCalibration ChimeraScoreCalibration::readTable(const bfs::path & fnp) {
	ChimeraScoreCalibration ret;
	InputStream in(fnp);
	std::string line;
	std::set<std::string> found;
	bool header = false;
	while (njh::files::crossPlatGetline(in, line)) {
		if (line.empty()) {
			continue;
		}
		auto toks = njh::tokenizeString(line, "\t");
		if (2 != toks.size()) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in " << fnp
					<< ", expected two tab-separated columns, found " << toks.size()
					<< " in line: " << line << "\n";
			throw std::runtime_error { ss.str() };
		}
		if ('#' == line.front()) {
			auto key = toks[0].substr(1);
			if ("mu0" == key) {
				ret.mu0_ = njh::StrToNumConverter::stoToNum<double>(toks[1]);
			} else if ("k" == key) {
				ret.k_ = njh::StrToNumConverter::stoToNum<double>(toks[1]);
			} else if ("pi" == key) {
				ret.pi_ = njh::StrToNumConverter::stoToNum<double>(toks[1]);
			} else if ("cut" == key) {
				ret.cut_ = njh::StrToNumConverter::stoToNum<uint32_t>(toks[1]);
			}
			found.emplace(key);
		} else if (!header) {
			header = true;
		} else {
			ret.sampleLevels_[toks[0]] = njh::StrToNumConverter::stoToNum<double>(toks[1]);
		}
	}
	for (const auto & needed : VecStr { "mu0", "k", "cut" }) {
		if (!njh::in(needed, found)) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << fnp << " has no #" << needed << " line\n";
			throw std::runtime_error { ss.str() };
		}
	}
	return ret;
}

namespace chimeraScore {

double nbLogPmf(double y, double mu, double k) {
	return std::lgamma(y + k) - std::lgamma(k) - std::lgamma(y + 1)
			+ k * std::log(k / (k + mu)) + (0 == y ? 0.0 : y * std::log(mu / (k + mu)));
}

double nbProbBelow(double mu, double k, uint32_t cut) {
	const double q = mu / (k + mu);
	double p = std::exp(k * std::log1p(-q));
	double tot = p;
	for (uint32_t j = 0; j + 1 < cut; ++j) {
		p = p * (k + j) / (j + 1) * q;
		tot += p;
	}
	return std::min(std::max(tot, 1e-300), 1 - 1e-15);
}

double nbProbAtLeast(double mu, double k, uint32_t cut) {
	if (0 == cut) {
		return 1;
	}
	const double p = k / (k + mu);
	if (p >= 1) {
		return 0;
	}
	//P(Y <= m) = I_p(k, m + 1), so P(Y >= cut) = 1 - I_p(k, cut)
	return boost::math::ibetac(k, static_cast<double>(cut), p);
}

double llr(double reads, double mu, double totalReads, double k, uint32_t cut) {
	mu = std::max(mu, 1e-300);
	const double lreal = -std::log(reads) - std::log(std::log(totalReads / cut));
	const double condPmf = std::exp(nbLogPmf(reads, mu, k))
			/ std::max(nbProbAtLeast(mu, k, cut), 1e-300);
	return (lreal - std::log(std::max(condPmf, 1e-300))) / std::log(10.0);
}

double sScore(double reads, double mu) {
	return std::log10(reads / mu);
}

std::vector<CalibrationRow> calibrationRows(const std::string & sample,
		const std::string & target, const std::vector<HapReads> & haps,
		double minReads, double minFrac) {
	std::vector<CalibrationRow> ret;
	if (haps.size() < 2) {
		return ret;
	}
	double total = 0;
	std::unordered_map<std::string, double> readsBySeq;
	for (const auto & hap : haps) {
		total += hap.reads_;
		readsBySeq[hap.seq_] += hap.reads_;
	}
	std::vector<uint32_t> order(haps.size());
	std::iota(order.begin(), order.end(), 0);
	std::stable_sort(order.begin(), order.end(), [&haps](uint32_t a, uint32_t b) {
		return haps[a].reads_ > haps[b].reads_;
	});
	const auto & first = haps[order[0]];
	const auto & second = haps[order[1]];
	for (const auto & top : { first, second }) {
		if (top.reads_ < minReads || top.reads_ / total < minFrac) {
			return ret;
		}
	}
	if (first.seq_.size() != second.seq_.size()) {
		return ret;
	}
	std::vector<uint32_t> diffPos;
	for (uint32_t pos = 0; pos < first.seq_.size(); ++pos) {
		if (first.seq_[pos] != second.seq_[pos]) {
			diffPos.emplace_back(pos);
		}
	}
	if (diffPos.size() < 2) {
		return ret;
	}
	const double len = first.seq_.size();
	for (const auto & parents : { std::make_pair(first, second), std::make_pair(second, first) }) {
		const auto & front = parents.first;
		const auto & end = parents.second;
		for (uint32_t m = 0; m + 1 < diffPos.size(); ++m) {
			const uint32_t lo = diffPos[m];
			const uint32_t hi = diffPos[m + 1];
			CalibrationRow row;
			row.sample_ = sample;
			row.target_ = target;
			row.seq_ = front.seq_.substr(0, hi) + end.seq_.substr(hi);
			auto search = readsBySeq.find(row.seq_);
			row.reads_ = readsBySeq.end() == search ? 0.0 : search->second;
			row.totalReads_ = total;
			row.w_ = hi - lo;
			row.fA_ = front.reads_ / total;
			row.fB_ = end.reads_ / total;
			//calibration_rows uses (lo + hi) / 2, score() uses (lo + 1 + hi) / 2; kept as in the reference
			row.bpMid_ = std::abs((lo + hi) / 2.0 / len - 0.5);
			row.snps_ = diffPos.size();
			ret.emplace_back(row);
		}
	}
	return ret;
}

std::unordered_map<std::string, std::unordered_set<std::string>> dominantHaplotypes(
		const std::map<std::string, std::map<std::string, std::vector<HapReads>>> & hapsByTargetBySample,
		double minReads, double minFrac) {
	std::unordered_map<std::string, std::unordered_set<std::string>> ret;
	for (const auto & target : hapsByTargetBySample) {
		for (const auto & sample : target.second) {
			const auto & haps = sample.second;
			double total = 0;
			for (const auto & hap : haps) {
				total += hap.reads_;
			}
			std::vector<uint32_t> order(haps.size());
			std::iota(order.begin(), order.end(), 0);
			std::stable_sort(order.begin(), order.end(), [&haps](uint32_t a, uint32_t b) {
				return haps[a].reads_ > haps[b].reads_;
			});
			for (uint32_t rank = 0; rank < std::min<uint32_t>(2, order.size()); ++rank) {
				const auto & hap = haps[order[rank]];
				if (hap.reads_ >= minReads && hap.reads_ / total >= minFrac) {
					ret[target.first].emplace(hap.seq_);
				}
			}
		}
	}
	return ret;
}

}  // namespace chimeraScore

ChimeraScoreCalibrator::ChimeraScoreCalibrator(Pars pars) :
		pars_(std::move(pars)) {
}

std::pair<double, double> ChimeraScoreCalibrator::fitKPi(
		const std::vector<chimeraScore::CalibrationRow> & rows,
		const std::vector<double> & eta) const {
	const std::vector<double> pis { 0.001, 0.002, 0.005, 0.01, 0.02, 0.05 };
	const uint32_t cut = pars_.cut_;
	std::vector<double> mu(rows.size());
	std::vector<double> lreal(rows.size());
	std::vector<bool> seen(rows.size());
	for (uint32_t r = 0; r < rows.size(); ++r) {
		mu[r] = std::exp(eta[r]);
		seen[r] = rows[r].reads_ >= cut;
		lreal[r] = -std::log(std::max(rows[r].reads_, 1.0))
				- std::log(std::log(rows[r].totalReads_ / cut));
	}
	double bestLL = -std::numeric_limits<double>::infinity();
	double bestK = pars_.fixedK_;
	double bestPi = pis.front();
	//k over exp(arange(log 0.03, log 3, 0.1)), 47 values
	const double lkStart = std::log(0.03);
	const auto nK = static_cast<uint32_t>(std::ceil((std::log(3.0) - lkStart) / 0.1));
	std::vector<double> lpb(rows.size());
	std::vector<double> lnb(rows.size());
	for (uint32_t ki = 0; ki < nK; ++ki) {
		const double k = std::exp(lkStart + ki * 0.1);
		for (uint32_t r = 0; r < rows.size(); ++r) {
			if (seen[r]) {
				lnb[r] = chimeraScore::nbLogPmf(rows[r].reads_, mu[r], k);
			} else {
				lpb[r] = std::log(chimeraScore::nbProbBelow(mu[r], k, cut));
			}
		}
		for (const auto pi : pis) {
			const double lChim = std::log1p(-pi);
			const double lReal = std::log(pi);
			double ll = 0;
			for (uint32_t r = 0; r < rows.size(); ++r) {
				if (seen[r]) {
					const double a = lChim + lnb[r];
					const double b = lReal + lreal[r];
					const double mx = std::max(a, b);
					ll += mx + std::log1p(std::exp(std::min(a, b) - mx));
				} else {
					ll += lChim + lpb[r];
				}
			}
			if (ll > bestLL) {
				bestLL = ll;
				bestK = k;
				bestPi = pi;
			}
		}
	}
	return {bestK, bestPi};
}

ChimeraScoreCalibration ChimeraScoreCalibrator::calibrate(
		const std::vector<chimeraScore::CalibrationRow> & rows) const {
	ChimeraScoreCalibration ret;
	ret.cut_ = pars_.cut_;
	if (rows.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "no calibration rows (no sample x target with two passing top haplotypes)\n";
		throw std::runtime_error { ss.str() };
	}
	const uint32_t cut = pars_.cut_;
	double k = pars_.estimateK_ ? 0.3 : pars_.fixedK_;
	double pi = 0.01;
	std::vector<double> base(rows.size());
	std::vector<bool> seen(rows.size());
	std::vector<uint32_t> sampleIdx(rows.size());
	std::vector<std::string> sampleNames;
	std::unordered_map<std::string, uint32_t> sampleKey;
	for (uint32_t r = 0; r < rows.size(); ++r) {
		const auto & row = rows[r];
		base[r] = std::log(row.totalReads_)
				+ pars_.shape_.term(row.w_, row.fA_, row.fB_, row.bpMid_, row.snps_);
		seen[r] = row.reads_ >= cut;
		auto search = sampleKey.find(row.sample_);
		if (sampleKey.end() == search) {
			sampleIdx[r] = sampleNames.size();
			sampleKey.emplace(row.sample_, sampleNames.size());
			sampleNames.emplace_back(row.sample_);
		} else {
			sampleIdx[r] = search->second;
		}
	}
	std::vector<double> alpha(sampleNames.size(), 0.0);
	auto llRow = [&](double eta, bool isSeen) {
		const double pb = chimeraScore::nbProbBelow(std::exp(eta), k, cut);
		return isSeen ? std::log1p(-pb) : std::log(pb);
	};
	//grids as numpy arange(-20, 0, 0.02) (1000 values) and arange(-6, 6.001, 0.05) (241 values)
	const uint32_t nMu0 = 1000;
	const uint32_t nAlpha = 241;
	double mu0 = -8.0;
	const double tau2 = 2 * pars_.tau_ * pars_.tau_;
	for (uint32_t round = 0; round < pars_.rounds_; ++round) {
		double bestLL = -std::numeric_limits<double>::infinity();
		for (uint32_t gi = 0; gi < nMu0; ++gi) {
			const double m = -20.0 + gi * 0.02;
			double ll = 0;
			for (uint32_t r = 0; r < rows.size(); ++r) {
				ll += llRow(base[r] + alpha[sampleIdx[r]] + m, seen[r]);
			}
			if (ll > bestLL) {
				bestLL = ll;
				mu0 = m;
			}
		}
		std::vector<double> bestSampleLL(sampleNames.size(), -std::numeric_limits<double>::infinity());
		std::vector<double> newAlpha(sampleNames.size(), 0.0);
		std::vector<double> sampleLL(sampleNames.size());
		for (uint32_t gi = 0; gi < nAlpha; ++gi) {
			const double a = -6.0 + gi * 0.05;
			std::fill(sampleLL.begin(), sampleLL.end(), -a * a / tau2);
			for (uint32_t r = 0; r < rows.size(); ++r) {
				sampleLL[sampleIdx[r]] += llRow(base[r] + mu0 + a, seen[r]);
			}
			for (uint32_t s = 0; s < sampleNames.size(); ++s) {
				if (sampleLL[s] > bestSampleLL[s]) {
					bestSampleLL[s] = sampleLL[s];
					newAlpha[s] = a;
				}
			}
		}
		alpha = newAlpha;
		if (pars_.estimateK_) {
			std::vector<double> eta(rows.size());
			for (uint32_t r = 0; r < rows.size(); ++r) {
				eta[r] = base[r] + mu0 + alpha[sampleIdx[r]];
			}
			std::tie(k, pi) = fitKPi(rows, eta);
		}
	}
	ret.mu0_ = mu0;
	ret.k_ = k;
	ret.pi_ = pi;
	for (uint32_t s = 0; s < sampleNames.size(); ++s) {
		ret.sampleLevels_[sampleNames[s]] = alpha[s];
	}
	return ret;
}

}  // namespace njhseq
