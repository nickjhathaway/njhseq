#include <catch_amalgamated.hpp>
#include "njhseq/objects/collapseObjects/chimeraScore/ChimeraScore.hpp"
#include "njhseq/objects/collapseObjects/collapser.hpp"
#include "chimeraScoreTestData.hpp"

//golden values come from the Python reference (Amplicon_Freq_COI_Benchmarking_Manuscript analyses/chimera_score,
//njhseq_golden.py: score.py calibration_rows / score and simple_calibration.py simple_calibrate) on a simulated run

using namespace njhseq;
namespace golden = chimeraScoreGolden;

namespace {

using HapsBySampleTarget = std::map<std::pair<std::string, std::string>, std::vector<chimeraScore::HapReads>>;

HapsBySampleTarget goldenHaps() {
	HapsBySampleTarget ret;
	for (const auto & hap : golden::haps()) {
		ret[{hap.sample, hap.target}].emplace_back(hap.seq, hap.reads);
	}
	return ret;
}

std::vector<chimeraScore::CalibrationRow> goldenRows() {
	std::vector<chimeraScore::CalibrationRow> rows;
	for (const auto & st : goldenHaps()) {
		auto stRows = chimeraScore::calibrationRows(st.first.first, st.first.second, st.second);
		rows.insert(rows.end(), stRows.begin(), stRows.end());
	}
	return rows;
}

std::shared_ptr<ChimeraScoreCalibration> goldenCalibration() {
	auto cal = std::make_shared<ChimeraScoreCalibration>();
	cal->mu0_ = golden::mu0;
	cal->k_ = golden::k;
	cal->pi_ = golden::pi;
	cal->cut_ = golden::cut;
	for (const auto & a : golden::alphas()) {
		cal->sampleLevels_[a.first] = a.second;
	}
	return cal;
}

}  // namespace

TEST_CASE("chimera score NB pieces match scipy", "[chimeraScore]") {
	for (const auto & ch : golden::mathChecks()) {
		INFO("y " << ch.y << " mu " << ch.mu << " k " << ch.k << " N " << ch.N << " cut " << ch.cut);
		REQUIRE(chimeraScore::nbLogPmf(ch.y, ch.mu, ch.k) == Catch::Approx(ch.logPmf).epsilon(1e-10));
		REQUIRE(chimeraScore::nbProbBelow(ch.mu, ch.k, ch.cut) == Catch::Approx(ch.probBelow).epsilon(1e-10));
		REQUIRE(chimeraScore::nbProbAtLeast(ch.mu, ch.k, ch.cut) == Catch::Approx(ch.probAtLeast).epsilon(1e-8));
		REQUIRE(chimeraScore::llr(ch.y, ch.mu, ch.N, ch.k, ch.cut) == Catch::Approx(ch.llr).epsilon(1e-8));
	}
}

TEST_CASE("calibration rows are every crossover of the top two haplotypes", "[chimeraScore]") {
	auto rows = goldenRows();
	REQUIRE(rows.size() == golden::nCalibrationRows);
	uint32_t seen = 0;
	for (const auto & row : rows) {
		if (row.reads_ >= golden::cut) {
			++seen;
		}
		REQUIRE(row.w_ >= 1);
		REQUIRE(row.snps_ >= 2);
		REQUIRE(row.fA_ > 0);
		REQUIRE(row.fB_ > 0);
	}
	REQUIRE(seen == golden::nSeen);

	SECTION("a single crossover between two haplotypes differing at 3 positions") {
		//top two differ at positions 10, 20 and 30: crossovers switch in (10, 20] or (20, 30], both directions
		std::string first(40, 'A');
		std::string second = first;
		second[10] = 'C';
		second[20] = 'C';
		second[30] = 'C';
		std::string chimera = first.substr(0, 20) + second.substr(20);
		std::vector<chimeraScore::HapReads> haps { {first, 600}, {second, 300}, {chimera, 100} };
		auto stRows = chimeraScore::calibrationRows("s", "t", haps);
		REQUIRE(stRows.size() == 4);
		const auto & hit = *std::find_if(stRows.begin(), stRows.end(), [&chimera](const auto & row) {
			return row.seq_ == chimera;
		});
		REQUIRE(hit.reads_ == 100);
		REQUIRE(hit.totalReads_ == 1000);
		REQUIRE(hit.w_ == 10);
		REQUIRE(hit.fA_ == Catch::Approx(0.6));
		REQUIRE(hit.fB_ == Catch::Approx(0.3));
		REQUIRE(hit.bpMid_ == Catch::Approx(std::abs(30 / 2.0 / 40 - 0.5)));
		REQUIRE(hit.snps_ == 3);
	}
	SECTION("no rows when the second haplotype is below the minimums or the lengths differ") {
		std::string first(40, 'A');
		std::string second = first;
		second[10] = 'C';
		second[20] = 'C';
		REQUIRE(chimeraScore::calibrationRows("s", "t", { {first, 600}, {second, 9} }).empty());
		REQUIRE(chimeraScore::calibrationRows("s", "t", { {first, 6000}, {second, 20} }).empty());
		REQUIRE(chimeraScore::calibrationRows("s", "t", { {first, 600}, {second + "A", 300} }).empty());
	}
}

TEST_CASE("grid calibration matches simple_calibration.py", "[chimeraScore]") {
	ChimeraScoreCalibrator::Pars pars;
	pars.cut_ = golden::cut;
	ChimeraScoreCalibrator calibrator(pars);
	auto cal = calibrator.calibrate(goldenRows());
	REQUIRE(cal.mu0_ == Catch::Approx(golden::mu0).margin(1e-9));
	REQUIRE(cal.k_ == Catch::Approx(golden::k).epsilon(1e-9));
	REQUIRE(cal.pi_ == Catch::Approx(golden::pi));
	REQUIRE(cal.sampleLevels_.size() == golden::alphas().size());
	for (const auto & a : golden::alphas()) {
		INFO(a.first);
		REQUIRE(cal.sampleLevel(a.first) == Catch::Approx(a.second).margin(1e-9));
	}
	REQUIRE(cal.sampleLevel("notASample") == 0);

	SECTION("the calibration table round trips") {
		auto fnp = bfs::temp_directory_path() / "njhseq_chimeraCalibrationTest.tsv";
		cal.writeTable(fnp, true);
		auto read = ChimeraScoreCalibration::readTable(fnp);
		bfs::remove(fnp);
		REQUIRE(read.mu0_ == Catch::Approx(cal.mu0_));
		REQUIRE(read.k_ == Catch::Approx(cal.k_));
		REQUIRE(read.pi_ == Catch::Approx(cal.pi_));
		REQUIRE(read.cut_ == cal.cut_);
		REQUIRE(read.sampleLevels_.size() == cal.sampleLevels_.size());
		for (const auto & a : cal.sampleLevels_) {
			REQUIRE(read.sampleLevel(a.first) == Catch::Approx(a.second));
		}
	}
}

TEST_CASE("collapser::scoreChimeras matches score.py", "[chimeraScore][collapser]") {
	CollapserOpts colOpts;
	collapser collapserObj(colOpts);
	ChimeraOpts chiOpts;
	chiOpts.scoreOpts_.use_ = true;
	chiOpts.scoreOpts_.calibration_ = goldenCalibration();
	//score.py has no minimum switch window
	chiOpts.scoreOpts_.minWindow_ = 1;
	//score.py uses a fixed cut; the golden haplotypes include some below it, treat those as dropped downstream
	chiOpts.scoreOpts_.keptAbove_ = golden::cut - 1;

	std::map<std::tuple<std::string, std::string, std::string>, const golden::Scored *> expected;
	for (const auto & sc : golden::scored()) {
		expected[{sc.sample, sc.target, sc.seq}] = &sc;
	}
	uint32_t matched = 0;
	uint32_t markedByLLR = 0;
	for (const auto & st : goldenHaps()) {
		std::vector<seqInfo> reads;
		for (const auto & hap : st.second) {
			seqInfo seq(njh::pasteAsStr("hap.", reads.size()), hap.seq_);
			seq.cnt_ = hap.reads_;
			reads.emplace_back(seq);
		}
		auto scores = collapserObj.scoreChimeras(reads, chiOpts, st.first.first);
		for (const auto & row : scores.content_) {
			const auto readName = row[scores.getColPos("read")];
			const auto & seq = *std::find_if(reads.begin(), reads.end(), [&readName](const seqInfo & read) {
				return read.name_ == readName;
			});
			auto search = expected.find({st.first.first, st.first.second, seq.seq_});
			INFO(st.first.first << " " << st.first.second << " " << readName);
			REQUIRE(expected.end() != search);
			const auto & sc = *search->second;
			REQUIRE(njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("readCnt")]) == sc.reads);
			REQUIRE(njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("mu")]) == Catch::Approx(sc.mu).epsilon(1e-4));
			REQUIRE(njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("S")]) == Catch::Approx(sc.S).margin(1e-4));
			REQUIRE(njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("LLR")]) == Catch::Approx(sc.LLR).margin(1e-3));
			//marked (CHI_ prefix) exactly when LLR < the cut-off
			const bool marked = sc.LLR < chiOpts.scoreOpts_.llrCutOff_;
			REQUIRE(marked == seq.isChimeric());
			REQUIRE(njh::boolToStr(marked) == row[scores.getColPos("marked")]);
			if (marked) {
				++markedByLLR;
			}
			++matched;
		}
	}
	//every candidate score.py scored is scored here too
	REQUIRE(matched == golden::scored().size());
	REQUIRE(markedByLLR > 0);
	REQUIRE(markedByLLR < matched);
}

TEST_CASE("collapser::scoreChimeras leaves haplotypes that are not crossovers alone", "[chimeraScore][collapser]") {
	CollapserOpts colOpts;
	collapser collapserObj(colOpts);
	ChimeraOpts chiOpts;
	chiOpts.scoreOpts_.use_ = true;
	chiOpts.scoreOpts_.calibration_ = goldenCalibration();
	std::string first = "ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATCGGATCAGGTCAT";
	std::string second = first;
	second[12] = 'G';
	second[30] = 'A';
	//differs from both at its own position
	std::string third = first;
	third[22] = 'T';
	std::vector<seqInfo> reads { seqInfo("first", first), seqInfo("second", second), seqInfo("third", third) };
	reads[0].cnt_ = 1000;
	reads[1].cnt_ = 500;
	reads[2].cnt_ = 12;
	auto scores = collapserObj.scoreChimeras(reads, chiOpts, "S00");
	REQUIRE(scores.content_.empty());
	for (const auto & read : reads) {
		REQUIRE(!read.isChimeric());
	}
	REQUIRE_THROWS(collapserObj.scoreChimeras(reads, ChimeraOpts(), "S00"));
}

TEST_CASE("collapser::scoreChimeras with indels", "[chimeraScore][collapser]") {
	CollapserOpts colOpts;
	collapser collapserObj(colOpts);
	ChimeraOpts chiOpts;
	chiOpts.scoreOpts_.use_ = true;
	auto cal = std::make_shared<ChimeraScoreCalibration>();
	cal->mu0_ = -8;
	cal->k_ = 0.5;
	cal->cut_ = 3;
	chiOpts.scoreOpts_.calibration_ = cal;
	const std::string first = "ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATCGGATCAGGTCAT";
	std::string second = first;
	second[12] = 'G';
	second[30] = 'A';
	SECTION("an indel variant of a parent is not a crossover candidate") {
		//first with the T at 14 deleted: first's prefix and suffix cover it
		std::string deleted = first.substr(0, 14) + first.substr(15);
		std::vector<seqInfo> reads { seqInfo("first", first), seqInfo("second", second), seqInfo("deleted", deleted) };
		reads[0].cnt_ = 1000;
		reads[1].cnt_ = 500;
		reads[2].cnt_ = 20;
		auto scores = collapserObj.scoreChimeras(reads, chiOpts, "s");
		REQUIRE(scores.content_.empty());
	}
	SECTION("a crossover of a parent with a deletion in its end part") {
		//end parent: second with the C at 40 deleted; candidate: first up to 20, then the end parent
		std::string endParent = second.substr(0, 40) + second.substr(41);
		std::string candidate = first.substr(0, 20) + endParent.substr(20);
		std::vector<seqInfo> reads { seqInfo("first", first), seqInfo("endParent", endParent), seqInfo("candidate", candidate) };
		reads[0].cnt_ = 1000;
		reads[1].cnt_ = 500;
		reads[2].cnt_ = 20;
		auto scores = collapserObj.scoreChimeras(reads, chiOpts, "s");
		REQUIRE(scores.content_.size() == 1);
		const auto & row = scores.content_.front();
		REQUIRE(row[scores.getColPos("read")] == reads[2].name_);
		//front match: candidate = first up to the first difference (30); end match: endParent after its last difference
		//to the candidate (12); w = 30 - 12 = 18, the parents differ in length so snps = 2
		REQUIRE(row[scores.getColPos("bestW")] == "18");
		const double n = candidate.size();
		const double eta = std::log(1520.0) + cal->mu0_
				+ ChimeraScoreShape().term(18, 1000 / 1520.0, 500 / 1520.0, std::abs((12 + 1 + 30) / 2.0 / n - 0.5), 2);
		REQUIRE(njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("mu")]) == Catch::Approx(std::exp(eta)).epsilon(1e-4));
	}
}

TEST_CASE("collapser::scoreChimeras minimum switch window", "[chimeraScore][collapser]") {
	CollapserOpts colOpts;
	collapser collapserObj(colOpts);
	ChimeraOpts chiOpts;
	chiOpts.scoreOpts_.use_ = true;
	auto cal = std::make_shared<ChimeraScoreCalibration>();
	cal->mu0_ = -3;
	cal->k_ = 0.5;
	cal->cut_ = 3;
	chiOpts.scoreOpts_.calibration_ = cal;
	REQUIRE(4 == chiOpts.scoreOpts_.minWindow_);
	const std::string first = "ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATCGGATCAGGTCAT";
	//parents differing at bases gap apart; the candidate switches from first to second between them, so w = gap
	auto crossover = [&first](uint32_t gap) {
		std::string second = first;
		second[20] = 'T';
		second[20 + gap] = 'C' == first[20 + gap] ? 'G' : 'C';
		std::string candidate = first.substr(0, 21) + second.substr(21);
		std::vector<seqInfo> reads { seqInfo("first", first), seqInfo("second", second), seqInfo("candidate", candidate) };
		reads[0].cnt_ = 1000;
		reads[1].cnt_ = 500;
		reads[2].cnt_ = 20;
		return reads;
	};
	SECTION("parents differing at adjacent bases: not scored or marked by default") {
		auto reads = crossover(1);
		auto scores = collapserObj.scoreChimeras(reads, chiOpts, "s");
		REQUIRE(scores.content_.empty());
		REQUIRE(!reads[2].isChimeric());
		//without the guard it is scored (w 1) and marked
		chiOpts.scoreOpts_.minWindow_ = 1;
		scores = collapserObj.scoreChimeras(reads, chiOpts, "s");
		REQUIRE(scores.content_.size() == 1);
		REQUIRE(scores.content_.front()[scores.getColPos("bestW")] == "1");
		REQUIRE(reads[2].isChimeric());
	}
	SECTION("w 3 is not scored, w 4 is") {
		auto reads3 = crossover(3);
		REQUIRE(collapserObj.scoreChimeras(reads3, chiOpts, "s").content_.empty());
		auto reads4 = crossover(4);
		auto scores = collapserObj.scoreChimeras(reads4, chiOpts, "s");
		REQUIRE(scores.content_.size() == 1);
		REQUIRE(scores.content_.front()[scores.getColPos("bestW")] == "4");
	}
}

TEST_CASE("collapser::scoreChimeras read cut follows the smallest kept cluster", "[chimeraScore][collapser]") {
	CollapserOpts colOpts;
	collapser collapserObj(colOpts);
	ChimeraOpts chiOpts;
	chiOpts.scoreOpts_.use_ = true;
	auto cal = std::make_shared<ChimeraScoreCalibration>();
	cal->mu0_ = -3;
	cal->k_ = 0.5;
	cal->cut_ = 10;
	chiOpts.scoreOpts_.calibration_ = cal;
	const std::string first = "ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATCGGATCAGGTCAT";
	std::string second = first;
	second[12] = 'G';
	second[30] = 'A';
	//first up to 20, then second: a crossover with w 18
	const std::string candidate = first.substr(0, 21) + second.substr(21);
	auto makeReads = [&](double candidateCnt) {
		std::vector<seqInfo> reads { seqInfo("first", first), seqInfo("second", second), seqInfo("candidate", candidate) };
		reads[0].cnt_ = 1000;
		reads[1].cnt_ = 500;
		reads[2].cnt_ = candidateCnt;
		return reads;
	};
	SECTION("a kept cluster below the calibration's cut is scored with the cut lowered to it") {
		auto reads = makeReads(6);
		auto scores = collapserObj.scoreChimeras(reads, chiOpts, "s");
		REQUIRE(scores.content_.size() == 1);
		const auto & row = scores.content_.front();
		REQUIRE(row[scores.getColPos("cut")] == "6");
		const double mu = njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("mu")]);
		REQUIRE(njh::StrToNumConverter::stoToNum<double>(row[scores.getColPos("LLR")])
				== Catch::Approx(chimeraScore::llr(6, mu, 1506, cal->k_, 6)).margin(1e-4));
	}
	SECTION("clusters that are dropped downstream (<= keptAbove_) don't lower the cut") {
		chiOpts.scoreOpts_.keptAbove_ = 6;
		auto reads = makeReads(6);
		REQUIRE(collapserObj.scoreChimeras(reads, chiOpts, "s").content_.empty());
	}
	SECTION("clusters at or above the calibration's cut: the calibration's cut") {
		auto reads = makeReads(40);
		auto scores = collapserObj.scoreChimeras(reads, chiOpts, "s");
		REQUIRE(scores.content_.size() == 1);
		REQUIRE(scores.content_.front()[scores.getColPos("cut")] == "10");
	}
}
