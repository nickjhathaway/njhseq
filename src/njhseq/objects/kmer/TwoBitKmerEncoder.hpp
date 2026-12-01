#pragma once

/*
 * TwoBitKmerEncoder.hpp
 *
 *  Created on: Nov 30, 2026
 *      Author: nick
 */


#include <array>

#include "njhseq/common.h"


namespace njhseq {

/**
 * @brief Encodes DNA k-mers of up to 32 bases as 2 bits per base in a uint64_t (A=0, C=1, G=2, T=3, first base in the
 * highest bits)
 *
 * The encoding is collision-free and reversible for a fixed k, and numeric order is lexicographic order of the k-mers.
 * Codes are only comparable between k-mers of the same length (A, AA and AAA are all 0), so a stored set must carry
 * its k. Upper and lower case encode the same; any other character (N, IUPAC codes) can't be encoded and ends any
 * k-mer that would contain it.
 */
class TwoBitKmerEncoder {
public:
	static constexpr uint32_t maxKlen = 32;
	static constexpr uint8_t notEncodable = 4; /**< baseCode() for anything other than ACGTacgt */

	/**
	 * @param klen the k-mer length, 1 to 32
	 */
	explicit TwoBitKmerEncoder(uint32_t klen);

	[[nodiscard]] uint32_t klen() const {
		return klen_;
	}

	/**@brief the bits a code of this klen can use, the lowest 2 * klen */
	[[nodiscard]] uint64_t mask() const {
		return mask_;
	}

	/**
	 * @return 0-3 for A/C/G/T (either case), notEncodable for anything else
	 */
	[[nodiscard]] static uint8_t baseCode(char base) {
		return baseCodes_[static_cast<unsigned char>(base)];
	}

	/**
	 * @brief encode the klen bases of seq starting at start
	 * @param code set to the k-mer's code on success
	 * @return false if the k-mer runs past the end of seq or has a base that can't be encoded, code is then unchanged
	 */
	bool encode(const std::string & seq, size_t start, uint64_t & code) const;

	/**
	 * @brief encode a k-mer whose length is klen
	 * @return the code, throws if seq isn't klen long or has a base that can't be encoded
	 */
	[[nodiscard]] uint64_t encode(const std::string & seq) const;

	/**@brief the upper case k-mer for a code */
	[[nodiscard]] std::string decode(uint64_t code) const;

	/**@brief the code of the reverse complement of the k-mer code encodes */
	[[nodiscard]] uint64_t revComp(uint64_t code) const;

	/**@brief the smaller of code and its reverse complement, so a k-mer and its reverse complement share one value */
	[[nodiscard]] uint64_t canonical(uint64_t code) const {
		return std::min(code, revComp(code));
	}

	/**
	 * @brief call func(pos, fwd, rev) for every k-mer of seq that can be encoded, in order of position
	 *
	 * fwd is the k-mer's code and rev the code of its reverse complement, updated in O(1) per base
	 * @param func called as func(size_t pos, uint64_t fwd, uint64_t rev), pos is the k-mer's start in seq
	 */
	template<typename FUNC>
	void forEachKmer(const std::string & seq, FUNC && func) const {
		uint64_t fwd = 0;
		uint64_t rev = 0;
		uint32_t basesInWindow = 0;
		const uint32_t topShift = 2 * (klen_ - 1);
		for (size_t pos = 0; pos < seq.size(); ++pos) {
			const uint8_t code = baseCode(seq[pos]);
			if (notEncodable == code) {
				basesInWindow = 0;
				fwd = 0;
				rev = 0;
				continue;
			}
			fwd = ((fwd << 2) | code) & mask_;
			rev = (rev >> 2) | (static_cast<uint64_t>(3 - code) << topShift);
			if (basesInWindow < klen_) {
				++basesInWindow;
			}
			if (basesInWindow == klen_) {
				func(pos + 1 - klen_, fwd, rev);
			}
		}
	}

	/**@brief the canonical codes of every k-mer of seq that can be encoded, in order of position */
	[[nodiscard]] std::vector<uint64_t> canonicalKmers(const std::string & seq) const;

	/**
	 * @brief scramble a code with murmur3's 64-bit finalizer, for sampling by hash value (e.g. keep if mix(code) % s == 0)
	 *
	 * A bijection on uint64_t, so mixed values stay collision-free and unmix() recovers the code.
	 */
	[[nodiscard]] static constexpr uint64_t mix(uint64_t x) {
		x ^= x >> 33;
		x *= mixMult1_;
		x ^= x >> 33;
		x *= mixMult2_;
		x ^= x >> 33;
		return x;
	}

	/**@brief the inverse of mix() */
	[[nodiscard]] static constexpr uint64_t unmix(uint64_t x) {
		x ^= x >> 33;
		x *= modInverse(mixMult2_);
		x ^= x >> 33;
		x *= modInverse(mixMult1_);
		x ^= x >> 33;
		return x;
	}

private:
	uint32_t klen_;
	uint64_t mask_;

	static constexpr uint64_t mixMult1_ = 0xff51afd7ed558ccdULL;
	static constexpr uint64_t mixMult2_ = 0xc4ceb9fe1a85ec53ULL;

	/**@brief inverse of an odd number mod 2^64, by Newton's iteration (each step doubles the correct low bits) */
	static constexpr uint64_t modInverse(uint64_t a) {
		uint64_t inv = a;
		for (uint32_t i = 0; i < 5; ++i) {
			inv *= 2 - a * inv;
		}
		return inv;
	}

	static const std::array<uint8_t, 256> baseCodes_;
};

}  // namespace njhseq
