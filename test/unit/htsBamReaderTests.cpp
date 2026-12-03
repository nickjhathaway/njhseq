// Tests for njhseq's htslib layer (HtsUtils): BamReader, BamWriter, BamAlignment, SamHeader.
// The expected values follow BamTools' semantics, which the layer reproduces; when BamTools is on
// the include path, htsBamToolsComparisonTests.cpp also compares against BamTools directly.

#include <catch_amalgamated.hpp>

#include "htsTestUtils.hpp"

#include <htslib/sam.h>

#include <future>
#include <thread>

#include "njhseq/BamUtils.h"
#include "njhseq/IO/SeqIO/SeqInput.hpp"

using namespace htsTest;

namespace {

const njhseq::BamAlignment & byName(const std::vector<njhseq::BamAlignment> & alns, const std::string & name) {
	for (const auto & aln : alns) {
		if (aln.Name == name) {
			return aln;
		}
	}
	FAIL("no read named " << name);
	return alns.front();
}

}  // namespace

TEST_CASE("njhseq::BamReader fills every field the way BamTools does", "[hts][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto alns = readAllHts(bamFnp);
	REQUIRE(alns.size() == 14);
	for (const auto & aln : alns) {
		REQUIRE(aln.Filename == bamFnp.string());
	}

	const auto & span90 = byName(alns, "span90");
	REQUIRE(span90.RefID == 0);
	REQUIRE(span90.Position == 90);
	REQUIRE(span90.Length == 30);
	REQUIRE(span90.QueryBases == bases(30));
	REQUIRE(span90.GetAlignedBases() == bases(30));
	REQUIRE(span90.GetQualitiesString() == quals(30));
	REQUIRE(span90.HasQualities());
	REQUIRE(span90.Qualities.front() == static_cast<uint8_t>('#' - 33));  // raw score, no +33
	REQUIRE(span90.MapQuality == 60);
	REQUIRE(span90.GetEndPosition() == 120);
	REQUIRE(span90.GetEndPosition(false, true) == 119);
	REQUIRE(span90.IsPrimaryAlignment());

	const auto & pair1 = alns[1];
	REQUIRE(pair1.Name == "pair1");
	REQUIRE(pair1.IsPaired());
	REQUIRE(pair1.IsProperPair());
	REQUIRE(pair1.IsFirstMate());
	REQUIRE(pair1.IsMateReverseStrand());
	REQUIRE(pair1.MateRefID == 0);
	REQUIRE(pair1.MatePosition == 200);
	REQUIRE(pair1.InsertSize == 110);

	// soft clip dropped, insertion kept, deletion as '-'; insertions only count when padded
	const auto & indel = byName(alns, "indel");
	const std::string indelBases = bases(19);
	REQUIRE(indel.IsReverseStrand());
	REQUIRE(indel.CigarData == std::vector<njhseq::CigarOp> { { 'S', 3 }, { 'M', 7 }, { 'I', 2 }, { 'M', 3 }, { 'D', 1 }, { 'M', 4 } });
	REQUIRE(indel.GetAlignedBases() == indelBases.substr(3, 7) + indelBases.substr(10, 2) + indelBases.substr(12, 3) + "-" + indelBases.substr(15, 4));
	REQUIRE(indel.GetEndPosition() == 125);
	REQUIRE(indel.GetEndPosition(true, false) == 127);

	// no sequence or qualities
	const auto & sec = byName(alns, "sec");
	REQUIRE(sec.Length == 0);
	REQUIRE(sec.QueryBases.empty());
	REQUIRE(sec.Qualities.empty());
	REQUIRE(sec.GetAlignedBases().empty());
	REQUIRE(sec.IsSecondary());
	REQUIRE_FALSE(sec.IsPrimaryAlignment());

	const auto & supp = byName(alns, "supp");
	REQUIRE(supp.IsSupplementary());
	REQUIRE_FALSE(supp.IsPrimaryAlignment());
	REQUIRE(supp.CigarData.front() == njhseq::CigarOp('H', 5));
	std::string sa;
	REQUIRE(supp.GetTag("SA", sa));
	REQUIRE(sa == "chr2,50,+,5S10M,60,0;");

	// sequence but no qualities (0xFF in the file): an empty Qualities, where BamTools kept the 0xFF bytes
	const auto & noqual = byName(alns, "noqual");
	REQUIRE(noqual.QueryBases == bases(8));
	REQUIRE(noqual.Qualities.empty());
	REQUIRE_FALSE(noqual.HasQualities());
	REQUIRE(noqual.GetQualitiesString().empty());

	// unmapped but placed: no CIGAR, so its end is its start (htslib's bam_endpos would say start + 1)
	const auto & placed = byName(alns, "placedUnmapped");
	REQUIRE_FALSE(placed.IsMapped());
	REQUIRE(placed.RefID == 0);
	REQUIRE(placed.Position == 150);
	REQUIRE(placed.CigarData.empty());
	REQUIRE(placed.GetAlignedBases().empty());
	REQUIRE(placed.GetEndPosition() == 150);

	const auto & spliced = byName(alns, "spliced");
	REQUIRE(spliced.GetAlignedBases() == bases(10).substr(0, 5) + std::string(100, 'N') + bases(10).substr(5));
	REQUIRE(spliced.GetEndPosition() == 270);

	const auto & padded = byName(alns, "padded");
	REQUIRE(padded.GetAlignedBases() == bases(4).substr(0, 2) + "*" + bases(4).substr(2));
	REQUIRE(padded.GetEndPosition() == 304);

	const auto & eqx = byName(alns, "eqx");
	REQUIRE(eqx.GetAlignedBases() == bases(10));
	REQUIRE(eqx.GetEndPosition() == 320);

	const auto & chr2read = byName(alns, "chr2read");
	REQUIRE(chr2read.RefID == 1);
	REQUIRE(chr2read.Position == 50);

	const auto & unmapped = byName(alns, "unmapped");
	REQUIRE(unmapped.RefID == njhseq::BamAlignment::NoRefID);
	REQUIRE(unmapped.Position == njhseq::BamAlignment::NoPosition);
	REQUIRE_FALSE(unmapped.IsMapped());
	REQUIRE(unmapped.QueryBases == bases(5));
}

TEST_CASE("njhseq::BamAlignment builds AlignedBases on demand and its length from the CIGAR alone", "[hts][BamAlignment]") {
	TempDir tmp;
	const auto alns = readAllHts(writeExampleBam(tmp.dir_));
	for (const auto & aln : alns) {
		INFO("read " << aln.Name);
		REQUIRE(aln.GetAlignedBasesLength() == aln.GetAlignedBases().size());
	}
	REQUIRE(byName(alns, "spliced").GetAlignedBasesLength() == 110);
	njhseq::BamAlignment bad = byName(alns, "span90");
	bad.CigarData.front().Type = 'Q';
	REQUIRE_THROWS(bad.GetAlignedBases());
}

TEST_CASE("njhseq::BamReader::GetNextAlignmentCore fills the core fields and leaves sequence, qualities and tags empty", "[hts][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto full = readAllHts(bamFnp);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	// one record reused for every read, as callers do, so nothing may carry over from the previous read
	njhseq::BamAlignment aln;
	size_t pos = 0;
	while (reader.GetNextAlignmentCore(aln)) {
		REQUIRE(pos < full.size());
		const auto & expected = full[pos];
		INFO("read " << expected.Name);
		REQUIRE(aln.Name == expected.Name);
		REQUIRE(aln.Length == expected.Length);
		REQUIRE(aln.RefID == expected.RefID);
		REQUIRE(aln.Position == expected.Position);
		REQUIRE(aln.Bin == expected.Bin);
		REQUIRE(aln.MapQuality == expected.MapQuality);
		REQUIRE(aln.AlignmentFlag == expected.AlignmentFlag);
		REQUIRE(aln.CigarData == expected.CigarData);
		REQUIRE(aln.MateRefID == expected.MateRefID);
		REQUIRE(aln.MatePosition == expected.MatePosition);
		REQUIRE(aln.InsertSize == expected.InsertSize);
		REQUIRE(aln.GetEndPosition() == expected.GetEndPosition());
		REQUIRE(aln.QueryBases.empty());
		REQUIRE(aln.Qualities.empty());
		REQUIRE(aln.TagData.empty());
		++pos;
	}
	REQUIRE(pos == full.size());

	// regions: the same reads as the full read, and a full read after a core read refills everything
	REQUIRE(reader.LocateIndex());
	REQUIRE(reader.SetRegion(0, 100, 0, 200));
	std::vector<std::string> coreNames;
	while (reader.GetNextAlignmentCore(aln)) {
		coreNames.emplace_back(aln.Name);
	}
	REQUIRE(reader.SetRegion(0, 100, 0, 200));
	std::vector<std::string> fullNames;
	while (reader.GetNextAlignment(aln)) {
		fullNames.emplace_back(aln.Name);
		REQUIRE(aln.QueryBases.size() == static_cast<size_t>(aln.Length));
	}
	REQUIRE_FALSE(coreNames.empty());
	REQUIRE(coreNames == fullNames);
}

TEST_CASE("njhseq::genCigarStr writes the CIGAR in SAM order", "[hts][BamUtils]") {
	TempDir tmp;
	const auto alns = readAllHts(writeExampleBam(tmp.dir_));
	REQUIRE(njhseq::genCigarStr(byName(alns, "indel")) == "3S7M2I3M1D4M");
	REQUIRE(njhseq::genCigarStr(byName(alns, "spliced")) == "5M100N5M");
	REQUIRE(njhseq::genCigarStr(byName(alns, "unmapped")) == "*");
}

TEST_CASE("njhseq::BamReader throws on a truncated file instead of reporting the end, and so does SeqInput", "[hts][BamReader]") {
	TempDir tmp;
	// big enough to span several compressed blocks, so a cut-off copy still has its header
	const auto bamFnp = tmp.dir_ / "big.bam";
	{
		njhseq::BamReader reader;
		REQUIRE(reader.Open(writeExampleBam(tmp.dir_).string()));
		std::vector<njhseq::BamAlignment> alns;
		njhseq::BamAlignment aln;
		while (reader.GetNextAlignment(aln)) {
			alns.emplace_back(aln);
		}
		njhseq::BamWriter writer;
		REQUIRE(writer.Open(bamFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
		for (uint32_t copy = 0; copy < 3000; ++copy) {
			for (const auto & a : alns) {
				REQUIRE(writer.SaveAlignment(a));
			}
		}
		writer.Close();
	}
	{
		njhseq::BamReader reader;
		REQUIRE(reader.Open(bamFnp.string()));
		njhseq::BamAlignment aln;
		while (reader.GetNextAlignment(aln)) {
		}
		REQUIRE(reader.GetErrorString().empty());  // a normal end
	}
	// drop the 28-byte end-of-file block and the end of the last record block, as a copy cut off
	// mid-transfer would; the header is in its own block, so it still opens
	std::string bytes;
	{
		std::ifstream in(bamFnp.string(), std::ios::binary);
		bytes.assign((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	}
	const auto truncFnp = tmp.dir_ / "truncated.bam";
	{
		std::ofstream out(truncFnp.string(), std::ios::binary);
		out.write(bytes.data(), static_cast<std::streamsize>(bytes.size() - 40));
	}
	for (const bool core : {false, true}) {
		njhseq::BamReader reader;
		REQUIRE(reader.Open(truncFnp.string()));
		njhseq::BamAlignment aln;
		uint32_t count = 0;
		REQUIRE_THROWS_AS(([&]() {
			while (core ? reader.GetNextAlignmentCore(aln) : reader.GetNextAlignment(aln)) {
				++count;
			}
		}()), std::runtime_error);
		REQUIRE(count > 0);  // the records before the cut were read
		REQUIRE_FALSE(reader.GetErrorString().empty());
	}

	njhseq::SeqInput seqReader(njhseq::SeqIOOptions(truncFnp, njhseq::SeqIOOptions::inFormats::BAM));
	seqReader.openIn();
	njhseq::seqInfo seq;
	REQUIRE_THROWS(([&]() {
		while (seqReader.readNextRead(seq)) {
		}
	}()));
}

TEST_CASE("njhseq::BamReader reads a cut-off BAM by region with threads without hanging", "[hts][BamReader]") {
	// once htslib's threaded read-ahead reaches a cut-off last block, a later index seek either hangs
	// or fails on a region that is intact (both seen, timing dependent), so BamReader reads files
	// missing the end-of-file block without threads
	TempDir tmp;
	const auto bamFnp = tmp.dir_ / "sortedBig.bam";
	{
		njhseq::BamReader reader;
		REQUIRE(reader.Open(writeExampleBam(tmp.dir_).string()));
		njhseq::BamWriter writer;
		REQUIRE(writer.Open(bamFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
		njhseq::BamAlignment aln;
		while (reader.GetNextAlignment(aln)) {
			for (uint32_t copy = 0; copy < 3000; ++copy) {  // copies kept together, so still sorted
				REQUIRE(writer.SaveAlignment(aln));
			}
		}
		writer.Close();
	}
	REQUIRE(0 == sam_index_build(bamFnp.string().c_str(), 0));
	std::string bytes;
	{
		std::ifstream in(bamFnp.string(), std::ios::binary);
		bytes.assign((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	}
	const auto truncFnp = tmp.dir_ / "sortedTruncated.bam";
	{
		std::ofstream out(truncFnp.string(), std::ios::binary);
		out.write(bytes.data(), static_cast<std::streamsize>(bytes.size() - 40));
	}
	bfs::copy_file(bfs::path(bamFnp.string() + ".bai"), bfs::path(truncFnp.string() + ".bai"));

	for (const auto & fnp : {bamFnp, truncFnp}) {
		auto done = std::make_shared<std::promise<std::string>>();
		auto result = done->get_future();
		// run on its own thread so a hang fails the test instead of stopping the run; the thread is
		// left behind if it does hang
		std::thread([fnp, done]() {
			std::string outcome = "finished";
			try {
				njhseq::BamReader reader;
				reader.SetNumThreads(2);
				if (!reader.Open(fnp.string()) || !reader.LocateIndex()) {
					outcome = "could not open";
				} else {
					njhseq::BamAlignment aln;
					// twice, so that seeks back to chr1 follow the read-ahead into the cut-off block
					for (uint32_t pass = 0; pass < 2; ++pass) {
						for (uint32_t refId = 0; refId < reader.GetReferenceCount(); ++refId) {
							for (uint32_t start = 0; start < reader.GetReferenceData()[refId].RefLength; start += 10) {
								if (!reader.SetRegion(refId, start, refId, start + 10)) {
									outcome = "could not set region";
								}
								while (reader.GetNextAlignment(aln)) {
								}
							}
						}
					}
				}
			} catch (const std::exception & e) {
				outcome = "threw";
			}
			done->set_value(outcome);
		}).detach();
		REQUIRE(std::future_status::ready == result.wait_for(std::chrono::seconds(60)));
		// the mapped records are all before the cut, so only the end-of-file block is missing
		CHECK(result.get() == "finished");
	}
}

TEST_CASE("njhseq::BamReader reads the references and header", "[hts][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	const auto & refs = reader.GetReferenceData();
	REQUIRE(refs.size() == 2);
	REQUIRE(refs[0].RefName == "chr1");
	REQUIRE(refs[0].RefLength == 1000);
	REQUIRE(refs[1].RefName == "chr2");
	REQUIRE(refs[1].RefLength == 500);
	REQUIRE(reader.GetReferenceCount() == 2);
	REQUIRE(reader.GetReferenceID("chr2") == 1);
	REQUIRE(reader.GetReferenceID("chrMissing") == njhseq::BamAlignment::NoRefID);
	REQUIRE(reader.GetHeaderText().find("@RG\tID:rg1\tSM:sample1") != std::string::npos);
	REQUIRE(reader.GetHeader().ReadGroups.size() == 1);
}

TEST_CASE("njhseq::BamReader returns the alignments overlapping a region, by BamTools' rule", "[hts][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	using Names = std::vector<std::string>;
	// starts in the region, or starts before it and ends after its start
	REQUIRE(regionNamesHts(bamFnp, 0, 100, 150) == Names { "span90:90", "pair1:100", "indel:110", "sec:120", "supp:130", "noqual:140" });
	REQUIRE(regionNamesHts(bamFnp, 0, 0, 95) == Names { "span90:90" });
	REQUIRE(regionNamesHts(bamFnp, 0, 120, 121) == Names { "indel:110", "sec:120" });
	REQUIRE(regionNamesHts(bamFnp, 0, 119, 120) == Names { "span90:90", "indel:110" });
	// a placed unmapped read counts only from its start
	REQUIRE(regionNamesHts(bamFnp, 0, 150, 160) == Names { "placedUnmapped:150" });
	REQUIRE(regionNamesHts(bamFnp, 0, 150, 151) == Names { "placedUnmapped:150" });
	REQUIRE(regionNamesHts(bamFnp, 0, 170, 180) == Names { "spliced:160" });
	REQUIRE(regionNamesHts(bamFnp, 0, 300, 305) == Names { "padded:300" });
	REQUIRE(regionNamesHts(bamFnp, 0, 95, 1000) == Names { "span90:90", "pair1:100", "indel:110", "sec:120", "supp:130", "noqual:140",
			"placedUnmapped:150", "spliced:160", "pair1:200", "padded:300", "eqx:310", "tags:400" });
	REQUIRE(regionNamesHts(bamFnp, 0, 999, 1000).empty());
	REQUIRE(regionNamesHts(bamFnp, 1, 0, 500) == Names { "chr2read:50" });
	REQUIRE(regionNamesHts(bamFnp, 1, 60, 61).empty());
	REQUIRE(regionNamesHts(bamFnp, 1, 61, 62).empty());
}

TEST_CASE("njhseq::BamReader rejects the regions BamTools rejects", "[hts][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	// no index yet
	REQUIRE_FALSE(reader.SetRegion(0, 0, 0, 100));
	REQUIRE(reader.LocateIndex());
	// start past the end of the reference
	REQUIRE_FALSE(reader.SetRegion(0, 1000, 0, 1001));
	REQUIRE_FALSE(reader.SetRegion(5, 0, 5, 10));
	REQUIRE(reader.SetRegion(0, 999, 0, 1000));
}

TEST_CASE("njhseq::BamReader reads SAM text and gives the same records as the BAM", "[hts][BamReader]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto fromBam = readAllHts(bamFnp);
	const auto fromSam = readAllHts(tmp.dir_ / "example.sam");
	REQUIRE(fromSam.size() == fromBam.size());
	for (size_t pos = 0; pos < fromBam.size(); ++pos) {
		requireSameRecord(fromBam[pos], fromSam[pos]);
	}
}

TEST_CASE("njhseq::BamAlignment reads every tag type", "[hts][BamAlignment]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto alns = readAllHts(bamFnp);
	const auto & tagged = byName(alns, "tags");
	REQUIRE(tagged.GetTagNames() == std::vector<std::string> { "XA", "XC", "XU", "Xs", "XS", "Xi", "XI", "Xf", "XH", "XB", "XZ" });
	int32_t iVal = 0;
	REQUIRE(tagged.GetTag("XA", iVal));
	REQUIRE(iVal == 'x');
	REQUIRE(tagged.GetTag("XC", iVal));
	REQUIRE(iVal == -5);
	REQUIRE(tagged.GetTag("XU", iVal));
	REQUIRE(iVal == 200);
	REQUIRE(tagged.GetTag("Xs", iVal));
	REQUIRE(iVal == -300);
	REQUIRE(tagged.GetTag("XS", iVal));
	REQUIRE(iVal == 60000);
	REQUIRE(tagged.GetTag("Xi", iVal));
	REQUIRE(iVal == -70000);
	uint32_t uVal = 0;
	REQUIRE(tagged.GetTag("XI", uVal));
	REQUIRE(uVal == 3000000000U);
	float fVal = 0;
	REQUIRE(tagged.GetTag("Xf", fVal));
	REQUIRE(fVal == Catch::Approx(1.5));
	// a float doesn't go into an integer, a number isn't a string, an array isn't a number
	REQUIRE_FALSE(tagged.GetTag("Xf", iVal));
	std::string sVal;
	REQUIRE_FALSE(tagged.GetTag("Xi", sVal));
	REQUIRE_FALSE(tagged.GetTag("XB", iVal));
	REQUIRE(tagged.GetTag("XH", sVal));
	REQUIRE(sVal == "1AE3");
	REQUIRE(tagged.GetTag("XZ", sVal));
	REQUIRE(sVal == "hello");
	char type = ' ';
	REQUIRE(tagged.GetTagType("XB", type));
	REQUIRE(type == 'B');
	REQUIRE_FALSE(tagged.HasTag("NM"));
	REQUIRE_FALSE(tagged.GetTag("NM", iVal));
}

TEST_CASE("njhseq::BamWriter writes back every record and field unchanged", "[hts][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto outFnp = tmp.dir_ / "rewritten.bam";
	rewriteWithHts(bamFnp, outFnp);
	const auto original = readAllHts(bamFnp);
	const auto rewritten = readAllHts(outFnp);
	REQUIRE(rewritten.size() == original.size());
	for (size_t pos = 0; pos < original.size(); ++pos) {
		requireSameRecord(original[pos], rewritten[pos]);
	}
}

TEST_CASE("njhseq::BamAlignment keeps unplaced references and positions as NoRefID/NoPosition, written as -1", "[hts][BamAlignment][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto alns = readAllHts(bamFnp);
	const auto & unmapped = byName(alns, "unmapped");
	REQUIRE(unmapped.RefID == njhseq::BamAlignment::NoRefID);
	REQUIRE(unmapped.Position == njhseq::BamAlignment::NoPosition);
	REQUIRE(unmapped.MateRefID == njhseq::BamAlignment::NoRefID);
	REQUIRE(unmapped.MatePosition == njhseq::BamAlignment::NoPosition);
	REQUIRE(unmapped.GetEndPosition() == njhseq::BamAlignment::NoPosition);
	REQUIRE(unmapped.GetEndPosition(false, true) == njhseq::BamAlignment::NoPosition);
	REQUIRE(njhseq::BamAlignment::asFileValue(unmapped.RefID) == -1);
	REQUIRE(njhseq::BamAlignment::asFileValue(unmapped.Position) == -1);
	REQUIRE(njhseq::BamAlignment::asFileValue(50) == 50);

	// the writer turns them back into -1 in the file
	const auto outFnp = tmp.dir_ / "rewritten.bam";
	rewriteWithHts(bamFnp, outFnp);
	htsFile * fp = sam_open(outFnp.string().c_str(), "r");
	REQUIRE(nullptr != fp);
	sam_hdr_t * hdr = sam_hdr_read(fp);
	bam1_t * b = bam_init1();
	bool found = false;
	while (sam_read1(fp, hdr, b) >= 0) {
		if (std::string(bam_get_qname(b)) == "unmapped") {
			found = true;
			REQUIRE(b->core.tid == -1);
			REQUIRE(b->core.pos == -1);
			REQUIRE(b->core.mtid == -1);
			REQUIRE(b->core.mpos == -1);
		}
	}
	bam_destroy1(b);
	sam_hdr_destroy(hdr);
	hts_close(fp);
	REQUIRE(found);
}

TEST_CASE("njhseq::BamWriter writes missing qualities back as 0xFF and keeps raw scores", "[hts][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto outFnp = tmp.dir_ / "rewritten.bam";
	rewriteWithHts(bamFnp, outFnp);
	htsFile * fp = sam_open(outFnp.string().c_str(), "r");
	REQUIRE(nullptr != fp);
	sam_hdr_t * hdr = sam_hdr_read(fp);
	bam1_t * b = bam_init1();
	uint32_t checked = 0;
	while (sam_read1(fp, hdr, b) >= 0) {
		const std::string name = bam_get_qname(b);
		if ("noqual" == name) {
			++checked;
			for (int32_t pos = 0; pos < b->core.l_qseq; ++pos) {
				REQUIRE(bam_get_qual(b)[pos] == 0xFF);
			}
		} else if ("span90" == name) {
			++checked;
			const auto expected = quals(30);
			for (int32_t pos = 0; pos < b->core.l_qseq; ++pos) {
				REQUIRE(bam_get_qual(b)[pos] == static_cast<uint8_t>(expected[pos] - 33));
			}
		}
	}
	bam_destroy1(b);
	sam_hdr_destroy(hdr);
	hts_close(fp);
	REQUIRE(checked == 2);
}

TEST_CASE("njhseq::bamAlnToSeqInfo uses the raw scores and gives 40 when there are none", "[hts][BamAlignment]") {
	TempDir tmp;
	const auto alns = readAllHts(writeExampleBam(tmp.dir_));
	const auto span90 = njhseq::bamAlnToSeqInfo(byName(alns, "span90"), true);
	REQUIRE(span90.seq_ == bases(30));
	REQUIRE(span90.qual_ == byName(alns, "span90").Qualities);
	REQUIRE(span90.getFastqQualString(33) == quals(30));
	const auto noqual = njhseq::bamAlnToSeqInfo(byName(alns, "noqual"), true);
	REQUIRE(noqual.seq_ == bases(8));
	REQUIRE(noqual.qual_ == std::vector<uint8_t>(8, 40));
}

TEST_CASE("njhseq::BamReader decompression threads: default on the main thread, none on workers, same records", "[hts][BamReader]") {
	// NJHSEQ_BAM_THREADS can change the default, so compare against it rather than 2
	{
		njhseq::BamReader reader;
		REQUIRE(reader.GetNumThreads() == njhseq::BamReader::GetDefaultNumThreads());
	}
	uint32_t onWorker = 99;
	std::thread worker([&onWorker]() {
		njhseq::BamReader reader;
		onWorker = reader.GetNumThreads();
	});
	worker.join();
	REQUIRE(onWorker == 0);

	const auto before = njhseq::BamReader::GetDefaultNumThreads();
	njhseq::BamReader::SetDefaultNumThreads(3);
	{
		njhseq::BamReader reader;
		REQUIRE(reader.GetNumThreads() == 3);
	}
	njhseq::BamReader::SetDefaultNumThreads(before);

	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto readAll = [&bamFnp](uint32_t threads) {
		njhseq::BamReader reader;
		reader.SetNumThreads(threads);
		REQUIRE(reader.Open(bamFnp.string()));
		REQUIRE(reader.GetNumThreads() == threads);
		std::vector<njhseq::BamAlignment> ret;
		njhseq::BamAlignment aln;
		while (reader.GetNextAlignment(aln)) {
			ret.emplace_back(aln);
		}
		// region reading with threads too
		REQUIRE(reader.LocateIndex());
		REQUIRE(reader.SetRegion(0, 100, 0, 200));
		while (reader.GetNextAlignment(aln)) {
			ret.emplace_back(aln);
		}
		return ret;
	};
	const auto plain = readAll(0);
	const auto threaded = readAll(2);
	REQUIRE(plain.size() == threaded.size());
	REQUIRE(plain.size() > 14);
	for (size_t pos = 0; pos < plain.size(); ++pos) {
		requireSameRecord(plain[pos], threaded[pos]);
	}
}

TEST_CASE("njhseq::BamWriter compression threads: default on the main thread, none on workers, same bytes", "[hts][BamWriter]") {
	{
		njhseq::BamWriter writer;
		REQUIRE(writer.GetNumThreads() == njhseq::BamWriter::GetDefaultNumThreads());
	}
	uint32_t onWorker = 99;
	std::thread worker([&onWorker]() {
		njhseq::BamWriter writer;
		onWorker = writer.GetNumThreads();
	});
	worker.join();
	REQUIRE(onWorker == 0);

	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	std::vector<njhseq::BamAlignment> alns;
	njhseq::BamAlignment aln;
	while (reader.GetNextAlignment(aln)) {
		alns.emplace_back(aln);
	}
	const auto writeWith = [&](uint32_t threads) {
		const auto outFnp = tmp.dir_ / ("threads" + std::to_string(threads) + ".bam");
		njhseq::BamWriter writer;
		writer.SetNumThreads(threads);
		REQUIRE(writer.Open(outFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
		for (const auto & a : alns) {
			REQUIRE(writer.SaveAlignment(a));
		}
		writer.Close();
		REQUIRE(writer.GetErrorString().empty());
		std::ifstream in(outFnp.string(), std::ios::binary);
		return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	};
	const auto plain = writeWith(0);
	REQUIRE_FALSE(plain.empty());
	REQUIRE(writeWith(4) == plain);
}

TEST_CASE("njhseq::BamWriter writes changed records and SAM text", "[hts][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto original = readAllHts(bamFnp);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	for (const auto & outName : {"changed.bam", "changed.sam"}) {
		const auto outFnp = tmp.dir_ / outName;
		{
			njhseq::BamWriter writer;
			REQUIRE(writer.Open(outFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
			for (auto aln : original) {
				aln.Name.append("[sample=s1]");
				aln.MapQuality = 7;
				REQUIRE(writer.SaveAlignment(aln));
			}
		}
		const auto changed = readAllHts(outFnp);
		REQUIRE(changed.size() == original.size());
		for (size_t pos = 0; pos < original.size(); ++pos) {
			REQUIRE(changed[pos].Name == original[pos].Name + "[sample=s1]");
			REQUIRE(changed[pos].MapQuality == 7);
			REQUIRE(changed[pos].QueryBases == original[pos].QueryBases);
			REQUIRE(changed[pos].TagData == original[pos].TagData);
		}
	}
}

TEST_CASE("njhseq::SamHeader parses read groups and replaces sequences", "[hts][SamHeader]") {
	njhseq::SamHeader header("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n@RG\tID:rg1\tSM:sample1\tPL:ONT\n@RG\tID:rg2\n@PG\tID:test\n");
	REQUIRE(header.ReadGroups.size() == 2);
	REQUIRE(header.ReadGroups[0].ID == "rg1");
	REQUIRE(header.ReadGroups[0].Sample == "sample1");
	REQUIRE(header.ReadGroups[0].Fields.size() == 3);
	REQUIRE(header.ReadGroups[1].Sample.empty());
	REQUIRE(header.Sequences.size() == 2);
	REQUIRE(header.Sequences[1].RefName == "chr2");
	REQUIRE(header.Sequences[1].RefLength == 500);
	header.SetSequences(njhseq::RefVector { { "chrX", 50 } });
	REQUIRE(header.ToString() == "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrX\tLN:50\n@RG\tID:rg1\tSM:sample1\tPL:ONT\n@RG\tID:rg2\n@PG\tID:test\n");
	REQUIRE(header.Sequences.size() == 1);
	REQUIRE(header.ReadGroups.size() == 2);
}

TEST_CASE("njhseq::BamWriter rewrites @SQ lines that don't match the references", "[hts][BamWriter]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	njhseq::RefVector renamed = reader.GetReferenceData();
	renamed[0].RefName = "chrOne";
	const auto outFnp = tmp.dir_ / "renamed.bam";
	{
		njhseq::BamWriter writer;
		REQUIRE(writer.Open(outFnp.string(), reader.GetHeader(), renamed));
	}
	njhseq::BamReader check;
	REQUIRE(check.Open(outFnp.string()));
	REQUIRE(check.GetReferenceData()[0].RefName == "chrOne");
	REQUIRE(check.GetHeader().ReadGroups.size() == 1);
}

// with NJHSEQ_TEST_BAM=/path/to/file.bam, write that BAM back out and compare every record
TEST_CASE("njhseq::BamWriter writes back the BAM in NJHSEQ_TEST_BAM unchanged", "[hts][BamWriter][external]") {
	const char * envBam = std::getenv("NJHSEQ_TEST_BAM");
	if (nullptr == envBam) {
		SKIP("NJHSEQ_TEST_BAM not set");
	}
	TempDir tmp;
	const auto outFnp = tmp.dir_ / "rewritten.bam";
	rewriteWithHts(bfs::path(envBam), outFnp);
	const auto original = readAllHts(bfs::path(envBam));
	const auto rewritten = readAllHts(outFnp);
	REQUIRE(rewritten.size() == original.size());
	for (size_t pos = 0; pos < original.size(); ++pos) {
		requireSameRecord(original[pos], rewritten[pos]);
	}
}

TEST_CASE("njhseq::BamAlignment adds and removes tags", "[hts][BamAlignment]") {
	njhseq::BamAlignment aln;
	REQUIRE(aln.AddTag("SA", "Z", std::string("chr,1450,-,90S60M,60,0;")));
	REQUIRE(aln.AddTag("NM", "i", int32_t(-70000)));
	REQUIRE(aln.AddTag("XC", "C", uint8_t(200)));
	REQUIRE(aln.AddTag("XS", "s", int16_t(-300)));
	REQUIRE(aln.AddTag("XF", "f", 2.5f));
	// BAM layout: two tag letters, a type code, then the value (a NUL-terminated string here)
	REQUIRE(aln.TagData.substr(0, 3) == "SAZ");
	REQUIRE(aln.TagData.substr(3, 24) == std::string("chr,1450,-,90S60M,60,0;") + '\0');
	REQUIRE(aln.GetTagNames() == std::vector<std::string> { "SA", "NM", "XC", "XS", "XF" });
	// adding a tag that's already there fails, as in BamTools
	REQUIRE_FALSE(aln.AddTag("NM", "i", int32_t(1)));
	REQUIRE_FALSE(aln.AddTag("SA", "Z", std::string("x")));
	int32_t nm = 0;
	REQUIRE(aln.GetTag("NM", nm));
	REQUIRE(nm == -70000);
	REQUIRE(aln.RemoveTag("NM"));
	REQUIRE_FALSE(aln.RemoveTag("NM"));
	REQUIRE_FALSE(aln.GetTag("NM", nm));
	REQUIRE(aln.GetTagNames() == std::vector<std::string> { "SA", "XC", "XS", "XF" });
	int32_t xc = 0;
	REQUIRE(aln.GetTag("XC", xc));
	REQUIRE(xc == 200);
	float xf = 0;
	REQUIRE(aln.GetTag("XF", xf));
	REQUIRE(xf == Catch::Approx(2.5));
}

TEST_CASE("njhseq::BamAlignment flags separate secondary from supplementary", "[hts][BamAlignment]") {
	njhseq::BamAlignment aln;
	aln.AlignmentFlag = 0x100;
	REQUIRE(aln.IsSecondary());
	REQUIRE_FALSE(aln.IsSupplementary());
	REQUIRE_FALSE(aln.IsPrimaryAlignment());
	aln.AlignmentFlag = 0x800;
	REQUIRE_FALSE(aln.IsSecondary());
	REQUIRE(aln.IsSupplementary());
	REQUIRE_FALSE(aln.IsPrimaryAlignment());
	aln.AlignmentFlag = 0x10;
	REQUIRE(aln.IsPrimaryAlignment());
}

namespace {

// split the example BAM's records alternately into two BAMs; the second gets an extra read group
std::pair<bfs::path, bfs::path> splitExampleBam(const bfs::path & dir) {
	const auto bamFnp = writeExampleBam(dir);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	const auto aFnp = dir / "a.bam";
	const auto bFnp = dir / "b.bam";
	njhseq::BamWriter aWriter;
	njhseq::BamWriter bWriter;
	REQUIRE(aWriter.Open(aFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
	REQUIRE(bWriter.Open(bFnp.string(), reader.GetHeaderText() + "@RG\tID:rg2\tSM:sample2\n", reader.GetReferenceData()));
	njhseq::BamAlignment aln;
	size_t count = 0;
	while (reader.GetNextAlignment(aln)) {
		REQUIRE((0 == count % 2 ? aWriter : bWriter).SaveAlignment(aln));
		++count;
	}
	return { aFnp, bFnp };
}

}  // namespace

TEST_CASE("njhseq::mergeSortedBams merges sorted BAMs back into coordinate order with an index", "[hts][BamMerge]") {
	TempDir tmp;
	const auto [aFnp, bFnp] = splitExampleBam(tmp.dir_);
	const auto mergedFnp = tmp.dir_ / "merged.bam";
	njhseq::mergeSortedBams({ aFnp.string(), bFnp.string() }, mergedFnp.string());
	const auto original = readAllHts(tmp.dir_ / "example.bam");
	const auto merged = readAllHts(mergedFnp);
	REQUIRE(merged.size() == original.size());
	for (size_t pos = 0; pos < original.size(); ++pos) {
		requireSameRecord(original[pos], merged[pos]);
	}
	// indexed, so regions work, and both read groups are in the header
	REQUIRE(bfs::exists(mergedFnp.string() + ".bai"));
	REQUIRE(regionNamesHts(mergedFnp, 0, 100, 150) == std::vector<std::string> { "span90:90", "pair1:100", "indel:110", "sec:120", "supp:130", "noqual:140" });
	njhseq::BamReader reader;
	REQUIRE(reader.Open(mergedFnp.string()));
	const auto header = reader.GetHeader();
	REQUIRE(header.ReadGroups.size() == 2);
	REQUIRE(header.ReadGroups[1].ID == "rg2");
	REQUIRE(header.ToString().find("SO:coordinate") != std::string::npos);
}

TEST_CASE("njhseq::mergeSortedBams keeps input order for equal positions and can skip the index", "[hts][BamMerge]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto mergedFnp = tmp.dir_ / "doubled.bam";
	njhseq::BamMergePars pars;
	pars.buildIndex = false;
	pars.numThreads = 2;
	njhseq::mergeSortedBams({ bamFnp.string(), bamFnp.string() }, mergedFnp.string(), pars);
	REQUIRE_FALSE(bfs::exists(mergedFnp.string() + ".bai"));
	const auto original = readAllHts(bamFnp);
	const auto merged = readAllHts(mergedFnp);
	REQUIRE(merged.size() == 2 * original.size());
	// each record twice in a row; unmapped records last
	for (size_t pos = 0; pos < original.size(); ++pos) {
		requireSameRecord(original[pos], merged[2 * pos]);
		requireSameRecord(original[pos], merged[2 * pos + 1]);
	}
	REQUIRE(merged.back().Name == "unmapped");
}

TEST_CASE("njhseq::mergeSortedBams rejects unsorted inputs, different references and existing outputs", "[hts][BamMerge]") {
	TempDir tmp;
	const auto bamFnp = writeExampleBam(tmp.dir_);
	const auto original = readAllHts(bamFnp);
	njhseq::BamReader reader;
	REQUIRE(reader.Open(bamFnp.string()));
	// out of order
	const auto unsortedFnp = tmp.dir_ / "unsorted.bam";
	{
		njhseq::BamWriter writer;
		REQUIRE(writer.Open(unsortedFnp.string(), reader.GetHeader(), reader.GetReferenceData()));
		REQUIRE(writer.SaveAlignment(original[2]));
		REQUIRE(writer.SaveAlignment(original[0]));
	}
	REQUIRE_THROWS(njhseq::mergeSortedBams({ bamFnp.string(), unsortedFnp.string() }, (tmp.dir_ / "out1.bam").string()));
	// different references
	const auto otherRefsFnp = tmp.dir_ / "otherRefs.bam";
	{
		njhseq::BamWriter writer;
		REQUIRE(writer.Open(otherRefsFnp.string(), std::string("@HD\tVN:1.6\n"), njhseq::RefVector { { "chrZ", 100 } }));
	}
	REQUIRE_THROWS(njhseq::mergeSortedBams({ bamFnp.string(), otherRefsFnp.string() }, (tmp.dir_ / "out2.bam").string()));
	// existing output needs overWrite
	const auto outFnp = tmp.dir_ / "out3.bam";
	njhseq::mergeSortedBams({ bamFnp.string() }, outFnp.string());
	REQUIRE_THROWS(njhseq::mergeSortedBams({ bamFnp.string() }, outFnp.string()));
	njhseq::BamMergePars pars;
	pars.overWrite = true;
	REQUIRE_NOTHROW(njhseq::mergeSortedBams({ bamFnp.string() }, outFnp.string(), pars));
	// the RunOutput form reports failures instead of throwing
	const auto runOut = njhseq::runMergeSortedBams({ (tmp.dir_ / "missing.bam").string() }, (tmp.dir_ / "out4.bam").string());
	REQUIRE_FALSE(runOut.success_);
	REQUIRE_FALSE(runOut.stdErr_.empty());
	const auto okOut = njhseq::runMergeSortedBams({ bamFnp.string() }, (tmp.dir_ / "out5.bam").string());
	REQUIRE(okOut.success_);
	REQUIRE(okOut.cmd_.find("njhseq::mergeSortedBams") == 0);
}
