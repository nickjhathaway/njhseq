#include <catch_amalgamated.hpp>
#include <random>
#include "njhseq/objects/kmer/TwoBitKmerEncoder.hpp"
#include "njhseq/objects/kmer/SimpleKmerHash.hpp"
#include "njhseq/helpers/seqUtil.hpp"

using namespace njhseq;

namespace {

std::string randomSeq(std::mt19937_64 & gen, size_t len, const std::string & alphabet = "ACGT") {
	std::uniform_int_distribution<size_t> pick(0, alphabet.size() - 1);
	std::string ret(len, 'A');
	for (auto & base : ret) {
		base = alphabet[pick(gen)];
	}
	return ret;
}

//every k-mer of length klen in lexicographic order, built without the encoder
void allKmersInOrder(uint32_t klen, std::string & current, std::vector<std::string> & out) {
	if (current.size() == klen) {
		out.emplace_back(current);
		return;
	}
	for (const char base : std::string("ACGT")) {
		current.push_back(base);
		allKmersInOrder(klen, current, out);
		current.pop_back();
	}
}

std::string upper(std::string seq) {
	for (auto & base : seq) {
		base = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
	}
	return seq;
}

}  // namespace

TEST_CASE("TwoBitKmerEncoder klen limits", "[TwoBitKmerEncoder]") {
	CHECK_THROWS(TwoBitKmerEncoder(0));
	CHECK_THROWS(TwoBitKmerEncoder(33));
	CHECK(TwoBitKmerEncoder(1).mask() == 3ULL);
	CHECK(TwoBitKmerEncoder(31).mask() == (1ULL << 62) - 1);
	CHECK(TwoBitKmerEncoder(32).mask() == ~0ULL);

	TwoBitKmerEncoder enc32(32);
	CHECK(enc32.encode(std::string(32, 'A')) == 0ULL);
	CHECK(enc32.encode(std::string(32, 'T')) == ~0ULL);
	CHECK(enc32.decode(~0ULL) == std::string(32, 'T'));
}

TEST_CASE("TwoBitKmerEncoder codes are 0 to 4^k - 1 in lexicographic order", "[TwoBitKmerEncoder]") {
	for (uint32_t klen = 1; klen <= 7; ++klen) {
		TwoBitKmerEncoder enc(klen);
		std::vector<std::string> kmers;
		std::string current;
		allKmersInOrder(klen, current, kmers);
		REQUIRE(kmers.size() == (1ULL << (2 * klen)));
		for (uint64_t expected = 0; expected < kmers.size(); ++expected) {
			REQUIRE(enc.encode(kmers[expected]) == expected);
			REQUIRE(enc.decode(expected) == kmers[expected]);
		}
	}
}

TEST_CASE("TwoBitKmerEncoder encode", "[TwoBitKmerEncoder]") {
	TwoBitKmerEncoder enc(4);
	CHECK(enc.encode("ACGT") == 0b00011011ULL);
	CHECK(enc.encode("acgt") == enc.encode("ACGT"));
	CHECK(enc.encode("AcGt") == enc.encode("ACGT"));
	CHECK_THROWS(enc.encode("ACG"));
	CHECK_THROWS(enc.encode("ACGTA"));
	CHECK_THROWS(enc.encode("ACNT"));
	CHECK_THROWS(enc.encode("ACRT"));

	uint64_t code = 99;
	CHECK(enc.encode("TTACGTTT", 2, code));
	CHECK(code == enc.encode("ACGT"));
	code = 99;
	CHECK_FALSE(enc.encode("TTACGNTT", 2, code));
	CHECK_FALSE(enc.encode("TTACG", 2, code));
	CHECK_FALSE(enc.encode("TTACG", 10, code));
	CHECK(code == 99);
}

TEST_CASE("TwoBitKmerEncoder revComp and canonical", "[TwoBitKmerEncoder]") {
	std::mt19937_64 gen(7);
	for (const uint32_t klen : {1U, 2U, 3U, 15U, 19U, 20U, 21U, 31U, 32U}) {
		TwoBitKmerEncoder enc(klen);
		for (uint32_t rep = 0; rep < 500; ++rep) {
			const auto kmer = randomSeq(gen, klen);
			const auto rc = seqUtil::reverseComplement(kmer, "DNA");
			const auto code = enc.encode(kmer);
			const auto rcCode = enc.encode(rc);
			REQUIRE(enc.revComp(code) == rcCode);
			REQUIRE(enc.revComp(rcCode) == code);
			REQUIRE(enc.canonical(code) == enc.canonical(rcCode));
			REQUIRE(enc.canonical(code) == std::min(code, rcCode));
			REQUIRE(enc.revComp(code) <= enc.mask());
		}
	}
	//an even k-mer can be its own reverse complement
	TwoBitKmerEncoder enc4(4);
	CHECK(enc4.revComp(enc4.encode("ACGT")) == enc4.encode("ACGT"));
}

TEST_CASE("TwoBitKmerEncoder forEachKmer matches encoding each position", "[TwoBitKmerEncoder]") {
	std::mt19937_64 gen(11);
	//mixed case, Ns and an IUPAC code, so windows get broken and restarted
	const std::string seq = randomSeq(gen, 3000, "ACGTACGTACGTACGTacgtNR");
	for (const uint32_t klen : {1U, 5U, 19U, 21U, 31U, 32U}) {
		TwoBitKmerEncoder enc(klen);
		std::vector<std::tuple<size_t, uint64_t, uint64_t>> rolling;
		enc.forEachKmer(seq, [&rolling](size_t pos, uint64_t fwd, uint64_t rev) {
			rolling.emplace_back(pos, fwd, rev);
		});
		std::vector<std::tuple<size_t, uint64_t, uint64_t>> expected;
		std::vector<uint64_t> expectedCanonical;
		for (size_t pos = 0; pos + klen <= seq.size(); ++pos) {
			uint64_t fwd = 0;
			if (enc.encode(seq, pos, fwd)) {
				const auto rev = enc.encode(seqUtil::reverseComplement(upper(seq.substr(pos, klen)), "DNA"));
				expected.emplace_back(pos, fwd, rev);
				expectedCanonical.emplace_back(std::min(fwd, rev));
			}
		}
		REQUIRE(!expected.empty());
		CHECK(rolling == expected);
		CHECK(enc.canonicalKmers(seq) == expectedCanonical);
	}
	TwoBitKmerEncoder enc5(5);
	CHECK(enc5.canonicalKmers("ACGT").empty());
	CHECK(enc5.canonicalKmers("ACGTNACGT").empty());
	CHECK(enc5.canonicalKmers("").empty());
}

TEST_CASE("TwoBitKmerEncoder agrees with SimpleKmerHash on 19-mers", "[TwoBitKmerEncoder]") {
	std::mt19937_64 gen(13);
	const std::string seq = randomSeq(gen, 5000);
	const uint32_t klen = 19;
	TwoBitKmerEncoder enc(klen);
	SimpleKmerHash simple;
	std::set<uint64_t> simpleCodes;
	std::set<uint64_t> twoBitCodes;
	for (size_t pos = 0; pos + klen <= seq.size(); ++pos) {
		const auto simpleCode = simple.hash(seq, pos, klen);
		uint64_t twoBitCode = 0;
		REQUIRE(enc.encode(seq, pos, twoBitCode));
		REQUIRE(simple.reverseHash(simpleCode) == enc.decode(twoBitCode));
		simpleCodes.emplace(simpleCode);
		twoBitCodes.emplace(twoBitCode);
	}
	CHECK(simpleCodes.size() == twoBitCodes.size());
}

TEST_CASE("TwoBitKmerEncoder mix is invertible and spreads codes", "[TwoBitKmerEncoder]") {
	std::mt19937_64 gen(17);
	for (const uint64_t x : {0ULL, 1ULL, 3ULL, ~0ULL, 0x8000000000000000ULL}) {
		CHECK(TwoBitKmerEncoder::unmix(TwoBitKmerEncoder::mix(x)) == x);
	}
	for (uint32_t rep = 0; rep < 10000; ++rep) {
		const uint64_t x = gen();
		REQUIRE(TwoBitKmerEncoder::unmix(TwoBitKmerEncoder::mix(x)) == x);
	}
	//consecutive codes (k-mers differing only in their last bases) still sample at about 1 in s
	const uint64_t total = 200000;
	const uint64_t s = 10;
	uint64_t kept = 0;
	for (uint64_t code = 0; code < total; ++code) {
		if (0 == TwoBitKmerEncoder::mix(code) % s) {
			++kept;
		}
	}
	CHECK(kept > total / s * 95 / 100);
	CHECK(kept < total / s * 105 / 100);
}
