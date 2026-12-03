#pragma once
// Shared helpers for the njhseq HtsUtils tests (htsBamReaderTests.cpp, htsBamToolsComparisonTests.cpp)

#include <catch_amalgamated.hpp>

#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include <htslib/hts.h>
#include <htslib/sam.h>

#include "njhseq/common.h"
#include "njhseq/HtsUtils.h"

namespace htsTest {

namespace bfs = boost::filesystem;

struct TempDir {
	TempDir() : dir_(bfs::temp_directory_path() / bfs::unique_path("njhseqTest-%%%%-%%%%")) {
		bfs::create_directories(dir_);
	}
	~TempDir() {
		bfs::remove_all(dir_);
	}
	bfs::path dir_;
};

inline std::string bases(size_t len) {
	std::string ret;
	const std::string unit = "ACGTTGCA";
	while (ret.size() < len) {
		ret += unit;
	}
	return ret.substr(0, len);
}

inline std::string quals(size_t len) {
	std::string ret;
	for (size_t pos = 0; pos < len; ++pos) {
		ret.push_back(static_cast<char>('#' + (pos % 30)));
	}
	return ret;
}

// one record per line, coordinate sorted, covering the cases where BamTools and htslib could differ
inline std::string exampleSam() {
	std::vector<std::string> lines {
		"@HD\tVN:1.6\tSO:coordinate",
		"@SQ\tSN:chr1\tLN:1000",
		"@SQ\tSN:chr2\tLN:500",
		"@RG\tID:rg1\tSM:sample1",
		// starts before region [100, 150) and ends inside it
		"span90\t0\tchr1\t91\t60\t30M\t*\t0\t0\t" + bases(30) + "\t" + quals(30) + "\tRG:Z:rg1",
		"pair1\t99\tchr1\t101\t60\t10M\t=\t201\t110\t" + bases(10) + "\t" + quals(10) + "\tRG:Z:rg1\tNM:i:0",
		"indel\t16\tchr1\t111\t50\t3S7M2I3M1D4M\t*\t0\t0\t" + bases(19) + "\t" + quals(19) + "\tNM:i:3",
		// secondary with no sequence or qualities
		"sec\t256\tchr1\t121\t0\t10M\t*\t0\t0\t*\t*",
		"supp\t2048\tchr1\t131\t30\t5H10M\t*\t0\t0\t" + bases(10) + "\t" + quals(10) + "\tSA:Z:chr2,50,+,5S10M,60,0;",
		// sequence but no qualities
		"noqual\t0\tchr1\t141\t60\t8M\t*\t0\t0\t" + bases(8) + "\t*",
		// unmapped but placed, no CIGAR
		"placedUnmapped\t4\tchr1\t151\t0\t*\t*\t0\t0\t" + bases(6) + "\t" + quals(6),
		"spliced\t0\tchr1\t161\t60\t5M100N5M\t*\t0\t0\t" + bases(10) + "\t" + quals(10),
		"pair1\t147\tchr1\t201\t60\t10M\t=\t101\t-110\t" + bases(10) + "\t" + quals(10) + "\tRG:Z:rg1",
		"padded\t0\tchr1\t301\t60\t2M1P2M\t*\t0\t0\t" + bases(4) + "\t" + quals(4),
		"eqx\t0\tchr1\t311\t60\t4=1X5=\t*\t0\t0\t" + bases(10) + "\t" + quals(10),
		// every tag type, the B array before a string to exercise skipping
		"tags\t0\tchr1\t401\t60\t6M\t*\t0\t0\t" + bases(6) + "\t" + quals(6)
				+ "\tXA:A:x\tXC:i:-5\tXU:i:200\tXs:i:-300\tXS:i:60000\tXi:i:-70000\tXI:i:3000000000\tXf:f:1.5\tXH:H:1AE3\tXB:B:c,1,2,3\tXZ:Z:hello",
		"chr2read\t0\tchr2\t51\t60\t10M\t*\t0\t0\t" + bases(10) + "\t" + quals(10),
		"unmapped\t4\t*\t0\t0\t*\t*\t0\t0\t" + bases(5) + "\t" + quals(5)
	};
	std::string ret;
	for (const auto & line : lines) {
		ret += line + "\n";
	}
	return ret;
}

// write the SAM, convert it to an indexed BAM with htslib, return the BAM's path
inline bfs::path writeExampleBam(const bfs::path & dir) {
	const auto samFnp = dir / "example.sam";
	const auto bamFnp = dir / "example.bam";
	{
		std::ofstream out(samFnp.string());
		out << exampleSam();
	}
	htsFile * in = sam_open(samFnp.string().c_str(), "r");
	REQUIRE(nullptr != in);
	sam_hdr_t * hdr = sam_hdr_read(in);
	REQUIRE(nullptr != hdr);
	htsFile * out = sam_open(bamFnp.string().c_str(), "wb");
	REQUIRE(nullptr != out);
	REQUIRE(0 == sam_hdr_write(out, hdr));
	bam1_t * b = bam_init1();
	while (sam_read1(in, hdr, b) >= 0) {
		REQUIRE(sam_write1(out, hdr, b) >= 0);
	}
	bam_destroy1(b);
	sam_close(out);
	sam_hdr_destroy(hdr);
	sam_close(in);
	REQUIRE(0 == sam_index_build(bamFnp.string().c_str(), 0));
	return bamFnp;
}

inline std::vector<njhseq::BamAlignment> readAllHts(const bfs::path & fnp) {
	njhseq::BamReader reader;
	REQUIRE(reader.Open(fnp.string()));
	std::vector<njhseq::BamAlignment> ret;
	njhseq::BamAlignment aln;
	while (reader.GetNextAlignment(aln)) {
		ret.emplace_back(aln);
	}
	REQUIRE(reader.GetErrorString().empty());
	return ret;
}

inline std::vector<std::string> regionNamesHts(const bfs::path & bamFnp, int32_t refID, int32_t start, int32_t end) {
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	REQUIRE(reader.LocateIndex());
	REQUIRE(reader.SetRegion(refID, start, refID, end));
	std::vector<std::string> ret;
	njhseq::BamAlignment aln;
	while (reader.GetNextAlignment(aln)) {
		ret.emplace_back(aln.Name + ":" + std::to_string(aln.Position));
	}
	return ret;
}

// write every record of bamFnp back out with njhseq::BamWriter
inline void rewriteWithHts(const bfs::path & bamFnp, const bfs::path & outFnp) {
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	njhseq::BamWriter writer;
	REQUIRE(writer.Open(outFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
	njhseq::BamAlignment aln;
	while (reader.GetNextAlignment(aln)) {
		REQUIRE(writer.SaveAlignment(aln));
	}
	writer.Close();
	REQUIRE(writer.GetErrorString().empty());
}

// every field of two njhseq records (not Filename)
inline void requireSameRecord(const njhseq::BamAlignment & expected, const njhseq::BamAlignment & got) {
	INFO("read " << expected.Name);
	REQUIRE(got.Name == expected.Name);
	REQUIRE(got.Length == expected.Length);
	REQUIRE(got.QueryBases == expected.QueryBases);
	REQUIRE(got.GetAlignedBases() == expected.GetAlignedBases());
	REQUIRE(got.GetAlignedBasesLength() == expected.GetAlignedBasesLength());
	REQUIRE(got.Qualities == expected.Qualities);
	REQUIRE(got.TagData == expected.TagData);
	REQUIRE(got.RefID == expected.RefID);
	REQUIRE(got.Position == expected.Position);
	REQUIRE(got.Bin == expected.Bin);
	REQUIRE(got.MapQuality == expected.MapQuality);
	REQUIRE(got.AlignmentFlag == expected.AlignmentFlag);
	REQUIRE(got.MateRefID == expected.MateRefID);
	REQUIRE(got.MatePosition == expected.MatePosition);
	REQUIRE(got.InsertSize == expected.InsertSize);
	REQUIRE(got.CigarData == expected.CigarData);
}

}  // namespace htsTest
