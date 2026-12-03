// Compares njhseq's htslib layer (HtsUtils) with BamTools, field for field. njhseq no longer
// depends on BamTools, so this file compiles to nothing unless BamTools' headers are on the include
// path; to run it, temporarily add "bamtools:develop" to the libs in configure.py, rerun
// ./configure.py and ./setup.py, and rebuild the tests. With NJHSEQ_TEST_BAM=/path/to/indexed.bam
// the [external] cases also compare a real BAM.

#if __has_include(<api/BamReader.h>)

#include <catch_amalgamated.hpp>

#include <iostream>

// BamTools before htslib: htslib's sam.h #defines BAM_CIGAR_SHIFT and BAM_CIGAR_MASK, which
// BamTools' BamConstants.h declares as constants, so the other order doesn't compile
#include <api/BamReader.h>
#include <api/BamWriter.h>

#include "htsTestUtils.hpp"

using namespace htsTest;

namespace {

// BamTools keeps phred+33 text, or the 0xFF bytes when there are no qualities; njhseq keeps raw scores, empty when none
std::string bamToolsStyleQuals(const njhseq::BamAlignment & aln) {
	if (aln.Qualities.empty() && !aln.QueryBases.empty()) {
		return std::string(aln.QueryBases.size(), static_cast<char>(0xFF));
	}
	return aln.GetQualitiesString();
}

void requireSame(const BamTools::BamAlignment & expected, const njhseq::BamAlignment & got) {
	INFO("read " << expected.Name);
	REQUIRE(got.Name == expected.Name);
	REQUIRE(got.Length == expected.Length);
	REQUIRE(got.QueryBases == expected.QueryBases);
	REQUIRE(got.GetAlignedBases() == expected.AlignedBases);
	REQUIRE(got.GetAlignedBasesLength() == expected.AlignedBases.size());
	REQUIRE(bamToolsStyleQuals(got) == expected.Qualities);
	REQUIRE(got.TagData == expected.TagData);
	REQUIRE(got.RefID == expected.RefID);
	REQUIRE(got.Position == expected.Position);
	REQUIRE(got.Bin == expected.Bin);
	REQUIRE(got.MapQuality == expected.MapQuality);
	REQUIRE(got.AlignmentFlag == expected.AlignmentFlag);
	REQUIRE(got.MateRefID == expected.MateRefID);
	REQUIRE(got.MatePosition == expected.MatePosition);
	REQUIRE(got.InsertSize == expected.InsertSize);
	REQUIRE(got.CigarData.size() == expected.CigarData.size());
	for (size_t pos = 0; pos < expected.CigarData.size(); ++pos) {
		REQUIRE(got.CigarData[pos].Type == expected.CigarData[pos].Type);
		REQUIRE(got.CigarData[pos].Length == expected.CigarData[pos].Length);
	}
	for (bool usePadded : {false, true}) {
		for (bool closedInterval : {false, true}) {
			if (expected.Position < 0) {
				// BamTools gives -1 + the CIGAR's reference length (- 1); njhseq gives NoPosition for unplaced records
				REQUIRE(got.GetEndPosition(usePadded, closedInterval) == njhseq::BamAlignment::NoPosition);
			} else {
				REQUIRE(got.GetEndPosition(usePadded, closedInterval) == static_cast<uint32_t>(expected.GetEndPosition(usePadded, closedInterval)));
			}
		}
	}
	REQUIRE(got.IsDuplicate() == expected.IsDuplicate());
	REQUIRE(got.IsFailedQC() == expected.IsFailedQC());
	REQUIRE(got.IsFirstMate() == expected.IsFirstMate());
	REQUIRE(got.IsMapped() == expected.IsMapped());
	REQUIRE(got.IsMateMapped() == expected.IsMateMapped());
	REQUIRE(got.IsMateReverseStrand() == expected.IsMateReverseStrand());
	REQUIRE(got.IsPaired() == expected.IsPaired());
	REQUIRE(got.IsProperPair() == expected.IsProperPair());
	REQUIRE(got.IsReverseStrand() == expected.IsReverseStrand());
	REQUIRE(got.IsSecondMate() == expected.IsSecondMate());
	// both exclude secondary and supplementary (nickjhathaway/bamtools behavior)
	REQUIRE(got.IsPrimaryAlignment() == expected.IsPrimaryAlignment());
	REQUIRE(got.GetTagNames() == expected.GetTagNames());
	for (const auto & tag : {"RG", "SA", "XZ", "XH"}) {
		std::string expectedVal;
		std::string gotVal;
		REQUIRE(got.GetTag(tag, gotVal) == expected.GetTag(tag, expectedVal));
		REQUIRE(gotVal == expectedVal);
	}
}

std::vector<BamTools::BamAlignment> readAllBamTools(const bfs::path & bamFnp) {
	BamTools::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	std::vector<BamTools::BamAlignment> ret;
	BamTools::BamAlignment aln;
	while (reader.GetNextAlignment(aln)) {
		ret.emplace_back(aln);
	}
	return ret;
}

std::vector<std::string> regionNamesBamTools(const bfs::path & bamFnp, int32_t refID, int32_t start, int32_t end) {
	BamTools::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	REQUIRE(reader.LocateIndex());
	REQUIRE(reader.SetRegion(refID, start, refID, end));
	std::vector<std::string> ret;
	BamTools::BamAlignment aln;
	while (reader.GetNextAlignment(aln)) {
		ret.emplace_back(aln.Name + ":" + std::to_string(aln.Position));
	}
	return ret;
}

// what BamTools reads from a file njhseq::BamWriter wrote must equal what it reads from the original
void requireRewriteSame(const bfs::path & bamFnp, const bfs::path & outFnp) {
	rewriteWithHts(bamFnp, outFnp);
	const auto original = readAllBamTools(bamFnp);
	const auto rewritten = readAllHts(outFnp);
	REQUIRE(rewritten.size() == original.size());
	for (size_t pos = 0; pos < original.size(); ++pos) {
		requireSame(original[pos], rewritten[pos]);
	}
	const auto rewrittenByBamTools = readAllBamTools(outFnp);
	REQUIRE(rewrittenByBamTools.size() == original.size());
	for (size_t pos = 0; pos < original.size(); ++pos) {
		REQUIRE(rewrittenByBamTools[pos].Name == original[pos].Name);
		REQUIRE(rewrittenByBamTools[pos].QueryBases == original[pos].QueryBases);
		REQUIRE(rewrittenByBamTools[pos].Qualities == original[pos].Qualities);
		REQUIRE(rewrittenByBamTools[pos].TagData == original[pos].TagData);
		REQUIRE(rewrittenByBamTools[pos].Bin == original[pos].Bin);
	}
}

}  // namespace

TEST_CASE("njhseq::BamReader reads every record and field the way BamTools does", "[hts][bamtools][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto expected = readAllBamTools(bamFnp);
	const auto got = readAllHts(bamFnp);
	REQUIRE(expected.size() == 14);
	REQUIRE(got.size() == expected.size());
	for (size_t pos = 0; pos < expected.size(); ++pos) {
		requireSame(expected[pos], got[pos]);
	}
}

TEST_CASE("njhseq::BamReader has the same references as BamTools", "[hts][bamtools][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	BamTools::BamReader bReader;
	REQUIRE(bReader.Open(bamFnp.string()));
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	const auto & expected = bReader.GetReferenceData();
	const auto & got = reader.GetReferenceData();
	REQUIRE(got.size() == expected.size());
	for (size_t pos = 0; pos < expected.size(); ++pos) {
		REQUIRE(got[pos].RefName == expected[pos].RefName);
		REQUIRE(got[pos].RefLength == expected[pos].RefLength);
	}
	REQUIRE(reader.GetReferenceID("chr2") == bReader.GetReferenceID("chr2"));
}

TEST_CASE("njhseq::BamReader returns the same records for a region as BamTools", "[hts][bamtools][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	struct Region {
		int32_t refID;
		int32_t start;
		int32_t end;
	};
	for (const auto & region : std::vector<Region> { { 0, 100, 150 }, { 0, 0, 95 }, { 0, 120, 121 }, { 0, 119, 120 },
			{ 0, 150, 160 }, { 0, 150, 151 }, { 0, 170, 180 }, { 0, 300, 305 }, { 0, 95, 1000 }, { 0, 999, 1000 },
			{ 1, 0, 500 }, { 1, 60, 61 }, { 1, 61, 62 } }) {
		INFO("region " << region.refID << ":" << region.start << "-" << region.end);
		REQUIRE(regionNamesHts(bamFnp, region.refID, region.start, region.end)
				== regionNamesBamTools(bamFnp, region.refID, region.start, region.end));
	}
}

TEST_CASE("njhseq::BamReader matches BamTools on the BAM in NJHSEQ_TEST_BAM", "[hts][bamtools][BamReader][external]") {
	const char * envBam = std::getenv("NJHSEQ_TEST_BAM");
	if (nullptr == envBam) {
		SKIP("NJHSEQ_TEST_BAM not set");
	}
	const bfs::path bamFnp(envBam);
	const auto expected = readAllBamTools(bamFnp);
	const auto got = readAllHts(bamFnp);
	REQUIRE(got.size() == expected.size());
	for (size_t pos = 0; pos < expected.size(); ++pos) {
		requireSame(expected[pos], got[pos]);
	}
	// every 1 kb window of every reference: everything BamTools returns, in the same order and
	// field for field. BamTools' index lookup misses alignments that start before a 16,384-bp
	// linear-index boundary and reach into a window starting just past it (any read length), and
	// can skip long alignments that start well before the window; htslib returns them, and each
	// of those extras must really overlap the window
	BamTools::BamReader bReader;
	REQUIRE(bReader.Open(bamFnp.string()));
	REQUIRE(bReader.LocateIndex());
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	REQUIRE(reader.LocateIndex());
	size_t matchedRecords = 0;
	size_t extraRecords = 0;
	const auto refs = bReader.GetReferenceData();
	for (int32_t refID = 0; refID < static_cast<int32_t>(refs.size()); ++refID) {
		for (int32_t start = 0; start < refs[refID].RefLength; start += 1000) {
			const int32_t end = std::min(start + 1000, refs[refID].RefLength);
			INFO("region " << refs[refID].RefName << ":" << start << "-" << end);
			REQUIRE(bReader.SetRegion(refID, start, refID, end));
			REQUIRE(reader.SetRegion(refID, start, refID, end));
			std::vector<BamTools::BamAlignment> windowExpected;
			BamTools::BamAlignment bAln;
			while (bReader.GetNextAlignment(bAln)) {
				windowExpected.emplace_back(bAln);
			}
			size_t expectedPos = 0;
			njhseq::BamAlignment aln;
			while (reader.GetNextAlignment(aln)) {
				if (expectedPos < windowExpected.size() && aln.Name == windowExpected[expectedPos].Name
						&& aln.Position == windowExpected[expectedPos].Position
						&& aln.AlignmentFlag == windowExpected[expectedPos].AlignmentFlag) {
					requireSame(windowExpected[expectedPos], aln);
					++expectedPos;
					++matchedRecords;
				} else {
					INFO("extra read " << aln.Name << " " << aln.Position << "-" << aln.GetEndPosition());
					REQUIRE(aln.Position < end);
					REQUIRE(aln.GetEndPosition() > start);
					++extraRecords;
				}
			}
			REQUIRE(expectedPos == windowExpected.size());
		}
	}
	REQUIRE(matchedRecords > 0);
	std::cout << bamFnp.string() << "\twhole-file records " << expected.size() << "\twindow records matched " << matchedRecords
			<< "\textra (missed by BamTools) " << extraRecords << std::endl;
}

TEST_CASE("njhseq::BamWriter output reads the same in BamTools", "[hts][bamtools][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	requireRewriteSame(bamFnp, tmp.dir_ / "rewritten.bam");
}

TEST_CASE("njhseq::BamWriter writes the same records as BamTools' BamWriter", "[hts][bamtools][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto byHtsFnp = tmp.dir_ / "byHts.bam";
	rewriteWithHts(bamFnp, byHtsFnp);
	const auto byBamToolsFnp = tmp.dir_ / "byBamTools.bam";
	{
		BamTools::BamReader bReader;
		REQUIRE(bReader.Open(bamFnp.string()));
		BamTools::BamWriter bWriter;
		REQUIRE(bWriter.Open(byBamToolsFnp.string(), bReader.GetHeader(), bReader.GetReferenceData()));
		BamTools::BamAlignment bAln;
		while (bReader.GetNextAlignment(bAln)) {
			REQUIRE(bWriter.SaveAlignment(bAln));
		}
	}
	const auto byHts = readAllHts(byHtsFnp);
	const auto byBamTools = readAllHts(byBamToolsFnp);
	REQUIRE(byHts.size() == byBamTools.size());
	for (size_t pos = 0; pos < byHts.size(); ++pos) {
		INFO("read " << byHts[pos].Name);
		REQUIRE(byHts[pos].Name == byBamTools[pos].Name);
		REQUIRE(byHts[pos].QueryBases == byBamTools[pos].QueryBases);
		REQUIRE(bamToolsStyleQuals(byHts[pos]) == byBamTools[pos].Qualities);
		REQUIRE(byHts[pos].TagData == byBamTools[pos].TagData);
		REQUIRE(byHts[pos].CigarData == byBamTools[pos].CigarData);
		REQUIRE(byHts[pos].RefID == byBamTools[pos].RefID);
		REQUIRE(byHts[pos].Position == byBamTools[pos].Position);
		REQUIRE(byHts[pos].AlignmentFlag == byBamTools[pos].AlignmentFlag);
		REQUIRE(byHts[pos].MapQuality == byBamTools[pos].MapQuality);
		REQUIRE(byHts[pos].MateRefID == byBamTools[pos].MateRefID);
		REQUIRE(byHts[pos].MatePosition == byBamTools[pos].MatePosition);
		REQUIRE(byHts[pos].InsertSize == byBamTools[pos].InsertSize);
	}
}

TEST_CASE("njhseq::BamWriter writes back the BAM in NJHSEQ_TEST_BAM the way BamTools reads it", "[hts][bamtools][BamWriter][external]") {
	const char * envBam = std::getenv("NJHSEQ_TEST_BAM");
	if (nullptr == envBam) {
		SKIP("NJHSEQ_TEST_BAM not set");
	}
	TempDir tmp;
	requireRewriteSame(bfs::path(envBam), tmp.dir_ / "rewritten.bam");
}

TEST_CASE("njhseq::BamAlignment adds and removes tags with the same bytes as BamTools", "[hts][bamtools][BamAlignment]") {
	BamTools::BamAlignment bAln;
	njhseq::BamAlignment aln;
	REQUIRE(bAln.AddTag("SA", "Z", std::string("chr,1450,-,90S60M,60,0;")));
	REQUIRE(aln.AddTag("SA", "Z", std::string("chr,1450,-,90S60M,60,0;")));
	REQUIRE(bAln.AddTag("NM", "i", int32_t(-70000)));
	REQUIRE(aln.AddTag("NM", "i", int32_t(-70000)));
	REQUIRE(bAln.AddTag("XC", "C", uint8_t(200)));
	REQUIRE(aln.AddTag("XC", "C", uint8_t(200)));
	REQUIRE(bAln.AddTag("XS", "s", int16_t(-300)));
	REQUIRE(aln.AddTag("XS", "s", int16_t(-300)));
	REQUIRE(bAln.AddTag("XF", "f", 2.5f));
	REQUIRE(aln.AddTag("XF", "f", 2.5f));
	REQUIRE(aln.TagData == bAln.TagData);
	bAln.RemoveTag("NM");
	REQUIRE(aln.RemoveTag("NM"));
	REQUIRE(aln.TagData == bAln.TagData);
}

#endif  // __has_include(<api/BamReader.h>)
