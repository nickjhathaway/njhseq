/*
 * TwoBitKmerEncoder.cpp
 *
 *  Created on: Nov 30, 2026
 *      Author: nick
 */


#include "TwoBitKmerEncoder.hpp"


namespace njhseq {

static_assert(TwoBitKmerEncoder::unmix(TwoBitKmerEncoder::mix(0x0123456789abcdefULL)) == 0x0123456789abcdefULL,
		"unmix must invert mix");

const std::array<uint8_t, 256> TwoBitKmerEncoder::baseCodes_ = []() {
	std::array<uint8_t, 256> codes{};
	codes.fill(notEncodable);
	codes['A'] = 0;
	codes['C'] = 1;
	codes['G'] = 2;
	codes['T'] = 3;
	codes['a'] = 0;
	codes['c'] = 1;
	codes['g'] = 2;
	codes['t'] = 3;
	return codes;
}();

TwoBitKmerEncoder::TwoBitKmerEncoder(uint32_t klen) :
		klen_(klen), mask_(maxKlen == klen ? ~0ULL : (1ULL << (2 * klen)) - 1) {
	if (0 == klen || klen > maxKlen) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, klen must be 1 to " << maxKlen << ", not " << klen << "\n";
		throw std::runtime_error { ss.str() };
	}
}

bool TwoBitKmerEncoder::encode(const std::string & seq, size_t start, uint64_t & code) const {
	if (start > seq.size() || seq.size() - start < klen_) {
		return false;
	}
	uint64_t ret = 0;
	for (size_t pos = start; pos < start + klen_; ++pos) {
		const uint8_t base = baseCode(seq[pos]);
		if (notEncodable == base) {
			return false;
		}
		ret = (ret << 2) | base;
	}
	code = ret;
	return true;
}

uint64_t TwoBitKmerEncoder::encode(const std::string & seq) const {
	uint64_t code = 0;
	if (seq.size() != klen_ || !encode(seq, 0, code)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, can't encode " << seq << " as a " << klen_
			 << "-mer, it must be " << klen_ << " bases of A, C, G or T\n";
		throw std::runtime_error { ss.str() };
	}
	return code;
}

std::string TwoBitKmerEncoder::decode(uint64_t code) const {
	static const std::array<char, 4> bases{'A', 'C', 'G', 'T'};
	std::string ret(klen_, 'A');
	for (size_t pos = klen_; pos > 0; --pos) {
		ret[pos - 1] = bases[code & 3ULL];
		code >>= 2;
	}
	return ret;
}

uint64_t TwoBitKmerEncoder::revComp(uint64_t code) const {
	//complement every base (x ^ 3), then reverse the order of the 2-bit groups across the whole word
	uint64_t x = ~code;
	x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
	x = ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
	x = ((x >> 8) & 0x00FF00FF00FF00FFULL) | ((x & 0x00FF00FF00FF00FFULL) << 8);
	x = ((x >> 16) & 0x0000FFFF0000FFFFULL) | ((x & 0x0000FFFF0000FFFFULL) << 16);
	x = (x >> 32) | (x << 32);
	//the k-mer now sits in the top 2 * klen bits
	return x >> (2 * (maxKlen - klen_));
}

std::vector<uint64_t> TwoBitKmerEncoder::canonicalKmers(const std::string & seq) const {
	std::vector<uint64_t> ret;
	if (seq.size() >= klen_) {
		ret.reserve(seq.size() - klen_ + 1);
	}
	forEachKmer(seq, [&ret](size_t, uint64_t fwd, uint64_t rev) {
		ret.emplace_back(std::min(fwd, rev));
	});
	return ret;
}

}  // namespace njhseq
