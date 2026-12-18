#include <catch_amalgamated.hpp>
#include "njhseq/objects/BioDataObject/pmo/pmoFilter.hpp"
#include "njhseq/objects/BioDataObject/pmo/pmoTables.hpp"
#include <fstream>

using njhseq::VecStr;
using njhseq::table;
using namespace njhseq::pmo;
namespace bfs = njh::bfs;

namespace {
//3 specimens (s3 without a library sample), s1 with 2 library samples, 3 targets where the representatives are in another order than target_info
nlohmann::json testPmoJson() {
	return nlohmann::json::parse(R"({
"pmo_header": {"pmo_version": "1.1.0", "generation_method": {"program_name": "tester", "program_version": "1"}},
"targeted_genomes": [{"name": "Pf3D7", "genome_version": "v1", "taxon_id": [5833], "url": "NA"}],
"panel_info": [{"panel_name": "panelA", "reactions": [{"reaction_name": "r1", "panel_targets": [0, 1]}, {"reaction_name": "r2", "panel_targets": [1, 2]}]}],
"target_info": [
	{"target_name": "t0", "forward_primer": {"seq": "AC"}, "reverse_primer": {"seq": "TT"}, "insert_location": {"genome_id": 0, "chrom": "chr2", "start": 5, "end": 15, "strand": "-", "ref_seq": "ACGTACGTAC"}},
	{"target_name": "t1", "forward_primer": {"seq": "CC"}, "reverse_primer": {"seq": "GT"}, "insert_location": {"genome_id": 0, "chrom": "chr1", "start": 50, "end": 60}},
	{"target_name": "t2", "forward_primer": {"seq": "GG"}, "reverse_primer": {"seq": "CT"}, "insert_location": {"genome_id": 0, "chrom": "chr1", "start": 7, "end": 9}}],
"specimen_info": [
	{"specimen_name": "s1", "collection_country": "Uganda", "host_age": 25.1, "specimen_taxon_id": [5833, 5855], "site": "A"},
	{"specimen_name": "s2", "collection_country": "Kenya", "gravid": true},
	{"specimen_name": "s3", "collection_country": "Uganda"}],
"library_sample_info": [
	{"library_sample_name": "s2-lib", "specimen_id": 1, "panel_id": 0},
	{"library_sample_name": "s1-a", "specimen_id": 0, "panel_id": 0},
	{"library_sample_name": "s1-b", "specimen_id": 0, "panel_id": 0}],
"representative_microhaplotypes": {"targets": [
	{"target_id": 2, "microhaplotypes": [{"seq": "AA", "microhaplotype_name": "t2.0"}, {"seq": "AT"}]},
	{"target_id": 0, "microhaplotypes": [{"seq": "CA"}]},
	{"target_id": 1, "microhaplotypes": [{"seq": "GA"}]}]},
"detected_microhaplotypes": [{"library_samples": [
	{"library_sample_id": 0, "target_results": [{"mhaps_target_id": 0, "mhaps": [{"mhap_id": 0, "reads": 90}, {"mhap_id": 1, "reads": 10}]}, {"mhaps_target_id": 1, "mhaps": [{"mhap_id": 0, "reads": 5}]}]},
	{"library_sample_id": 1, "target_results": [{"mhaps_target_id": 0, "mhaps": [{"mhap_id": 0, "reads": 50, "umis": 7}]}]},
	{"library_sample_id": 2, "target_results": [{"mhaps_target_id": 2, "mhaps": [{"mhap_id": 0, "reads": 3}]}]}]}],
"read_counts_by_stage": [{"read_counts_by_library_sample_by_stage": [
	{"library_sample_id": 0, "total_raw_count": 200, "read_counts_for_targets": [{"target_id": 2, "stages": [{"stage": "raw", "reads": 120}]}, {"target_id": 0, "stages": [{"stage": "raw", "reads": 9}]}]},
	{"library_sample_id": 2, "total_raw_count": 20}]}]
})");
}

PortableMicrohaplotypeObject testPmo() {
	auto ret = PortableMicrohaplotypeObject::from_json(testPmoJson());
	ret.validate();
	return ret;
}

std::string alleles(const PortableMicrohaplotypeObject & pmoObj, const AlleleTablePars & pars = {}) {
	std::stringstream out;
	writeAlleleTable(pmoObj, pars, out);
	return out.str();
}

AlleleTablePars withReads() {
	AlleleTablePars ret;
	ret.mhapFields_ = {"reads"};
	return ret;
}

const std::string run = "detected_microhaplotypes_count_idx_0";
const std::string alleleHeader = "library_sample_name\ttarget_name\tseq\tbioinformatics_run_name\treads\n";
std::string alleleRow(const std::string & library, const std::string & target, const std::string & seq, const std::string & reads) {
	return library + "\t" + target + "\t" + seq + "\t" + run + "\t" + reads + "\n";
}
}  // namespace

TEST_CASE("a PMO with decimals is the same after being read and written", "[pmoFilter]") {
	CHECK(testPmo().to_json() == testPmoJson());
	CHECK(testPmo().to_json()["specimen_info"][0]["host_age"].dump() == "25.1");
}

TEST_CASE("filterPmoByLibrarySampleNames keeps the specimens of the library samples", "[pmoFilter]") {
	const auto filtered = filterPmoByLibrarySampleNames(testPmo(), {"s1-b", "s2-lib"});
	REQUIRE(filtered.library_sample_info_.size() == 2);
	REQUIRE(filtered.specimen_info_.size() == 2);
	CHECK(filtered.library_sample_info_[1].library_sample_name_ == "s1-b");
	CHECK(filtered.specimen_info_[filtered.library_sample_info_[1].specimen_id_].specimen_name_ == "s1");
	CHECK(alleles(filtered, withReads()) == alleleHeader + alleleRow("s2-lib", "t2", "AA", "90") + alleleRow("s2-lib", "t2", "AT", "10")
			+ alleleRow("s2-lib", "t0", "CA", "5") + alleleRow("s1-b", "t1", "GA", "3"));
	const auto & counts = filtered.read_counts_by_stage_->front().read_counts_by_library_sample_by_stage_;
	REQUIRE(counts.size() == 2);
	CHECK(counts[1].library_sample_id_ == 1);
	CHECK(counts[1].total_raw_count_ == 20);
}

TEST_CASE("filterPmoBySpecimenNames keeps all library samples of a specimen and specimens without any", "[pmoFilter]") {
	const auto filtered = filterPmoBySpecimenNames(testPmo(), {"s1", "s3"});
	REQUIRE(filtered.specimen_info_.size() == 2);
	CHECK(filtered.library_sample_info_.size() == 2);
	CHECK(alleles(filtered, withReads()) == alleleHeader + alleleRow("s1-a", "t2", "AA", "50") + alleleRow("s1-b", "t1", "GA", "3"));
}

TEST_CASE("filterPmoByTargetNames updates every target id", "[pmoFilter]") {
	const auto filtered = filterPmoByTargetNames(testPmo(), {"t2"});
	REQUIRE(filtered.target_info_.size() == 1);
	REQUIRE(filtered.panel_info_[0].reactions_.size() == 1);
	CHECK(filtered.panel_info_[0].reactions_[0].reaction_name_ == "r2");
	CHECK(filtered.panel_info_[0].reactions_[0].panel_targets_ == std::vector<uint32_t>{0});
	CHECK(filtered.library_sample_info_.size() == 3);
	CHECK(alleles(filtered, withReads()) == alleleHeader + alleleRow("s2-lib", "t2", "AA", "90") + alleleRow("s2-lib", "t2", "AT", "10") + alleleRow("s1-a", "t2", "AA", "50"));
	const auto & targetCounts = filtered.read_counts_by_stage_->front().read_counts_by_library_sample_by_stage_[0].read_counts_for_targets_.value();
	REQUIRE(targetCounts.size() == 1);
	CHECK(targetCounts[0].target_id_ == 0);
	CHECK(targetCounts[0].stages_[0].reads_ == 120);
}

TEST_CASE("filters error on names that aren't in the PMO", "[pmoFilter]") {
	CHECK_THROWS_WITH(filterPmoByTargetNames(testPmo(), {"t2", "t9", "t8"}), Catch::Matchers::ContainsSubstring("t8,t9"));
	CHECK_THROWS_WITH(filterPmoBySpecimenNames(testPmo(), {"s1-a"}), Catch::Matchers::ContainsSubstring("s1-a"));
	CHECK_THROWS_WITH(filterPmoByLibrarySampleNames(testPmo(), {"s1"}), Catch::Matchers::ContainsSubstring("s1"));
}

TEST_CASE("filterPmoByReads is inclusive and drops what's left empty", "[pmoFilter]") {
	const auto filtered = filterPmoByReads(testPmo(), 10);
	CHECK(alleles(filtered, withReads()) == alleleHeader + alleleRow("s2-lib", "t2", "AA", "90") + alleleRow("s2-lib", "t2", "AT", "10") + alleleRow("s1-a", "t2", "AA", "50"));
	CHECK(filtered.detected_microhaplotypes_[0].library_samples_.size() == 2);
	CHECK(filtered.detected_microhaplotypes_[0].library_samples_[0].target_results_.size() == 1);
	CHECK(filtered.library_sample_info_.size() == 3);
}

TEST_CASE("filterPmoBySpecimenMeta matches schema and custom fields", "[pmoFilter]") {
	const auto results = filterPmoBySpecimenMeta(testPmo(), parseSpecimenMetaGroups("collection_country=Uganda,Tanzania:site=A,B;gravid=true"));
	CHECK(results.specimensPerGroup_ == std::map<std::string, uint32_t>{{"0", 1}, {"1", 1}});
	REQUIRE(results.pmo_.specimen_info_.size() == 2);
	CHECK(results.pmo_.specimen_info_[0].specimen_name_ == "s1");
	CHECK(results.pmo_.specimen_info_[1].specimen_name_ == "s2");
	CHECK(filterPmoBySpecimenMeta(testPmo(), parseSpecimenMetaGroups("host_age=25.1")).pmo_.specimen_info_.size() == 1);
	CHECK_THROWS_WITH(filterPmoBySpecimenMeta(testPmo(), parseSpecimenMetaGroups("nope=1")), Catch::Matchers::ContainsSubstring("nope"));
	CHECK_THROWS(parseSpecimenMetaGroups("collection_country"));
	CHECK_THROWS(parseSpecimenMetaGroups("site=A:site=B"));
}

TEST_CASE("parseSpecimenMetaGroups reads tables", "[pmoFilter]") {
	const auto fnp = bfs::temp_directory_path() / bfs::unique_path("pmoGroups-%%%%%%%%.tab.txt");
	{
		std::ofstream out(fnp.string());
		out << "field\tvalues\tgroup\nsite\tA,B\tg1\ncollection_country\tKenya\tg2\n";
	}
	const auto groups = parseSpecimenMetaGroups(fnp.string());
	bfs::remove(fnp);
	CHECK(groups == SpecimenMetaGroups{{"g1", {{"site", {"A", "B"}}}}, {"g2", {{"collection_country", {"Kenya"}}}}});
}

TEST_CASE("PMO counts", "[pmoTables]") {
	const auto pmoObj = testPmo();
	CHECK(countTargetsPerLibrarySample(pmoObj, 5).content_ == std::vector<VecStr>{{run, "s2-lib", "2"}, {run, "s1-a", "1"}, {run, "s1-b", "0"}});
	CHECK(countLibrarySamplesPerTarget(pmoObj).content_ == std::vector<VecStr>{{run, "t0", "1"}, {run, "t1", "1"}, {run, "t2", "2"}});
	CHECK(countLibrarySamplesPerTarget(pmoObj, 60, true).content_ == std::vector<VecStr>{{"t2", "1"}});
	//t1 is in both reactions
	CHECK(countTargetsPerPanel(pmoObj).content_ == std::vector<VecStr>{{"panelA", "3"}});
	CHECK(countSpecimenMetaValues(pmoObj, {"collection_country", "site"}).content_
			== std::vector<VecStr>{{"Kenya", "NA", "1", "0.3333333333333333", "3"}, {"Uganda", "A", "1", "0.3333333333333333", "3"}, {"Uganda", "NA", "1", "0.3333333333333333", "3"}});
	CHECK(librarySamplesPerSpecimen(pmoObj).content_ == std::vector<VecStr>{{"s1", "s1-a", "2"}, {"s1", "s1-b", "2"}, {"s2", "s2-lib", "1"}});
	CHECK(alleleFrequencies(pmoObj).content_ == std::vector<VecStr>{{run, "t0", "0", "1", "1.0", "1"}, {run, "t1", "0", "1", "1.0", "1"},
			{run, "t2", "0", "2", "0.6666666666666666", "3"}, {run, "t2", "1", "1", "0.3333333333333333", "3"}});
}

TEST_CASE("panelInserts sorts by location and errors without one", "[pmoTables]") {
	const auto inserts = panelInserts(testPmo());
	REQUIRE(inserts.content_.size() == 4);
	CHECK(inserts.getColumn("target_id") == VecStr{"t2", "t1", "t1", "t0"});
	CHECK(inserts.content_[3] == VecStr{"chr2", "5", "15", "t0", "10", "-", "[genome_name_version=Pf3D7_v1;panel=panelA;reaction=r1;]", "ACGTACGTAC"});
	auto pmoObj = testPmo();
	pmoObj.target_info_[1].insert_location_.reset();
	CHECK_THROWS_WITH(panelInserts(pmoObj), Catch::Matchers::ContainsSubstring("t1"));
}

TEST_CASE("sectionTable writes names for ids and NA for missing", "[pmoTables]") {
	const auto pmoObj = testPmo();
	const auto specimens = sectionTable(pmoObj, "specimen_info");
	CHECK(specimens.columnNames_ == VecStr{"specimen_name", "collection_country", "gravid", "host_age", "site", "specimen_taxon_id"});
	CHECK(specimens.content_[0] == VecStr{"s1", "Uganda", "NA", "25.1", "A", "5833,5855"});
	CHECK(sectionTable(pmoObj, "library_sample_info").content_[0] == VecStr{"s2-lib", "s2", "panelA"});
	CHECK(sectionTable(pmoObj, "panel_info").content_ == std::vector<VecStr>{{"panelA", "t0", "r1"}, {"panelA", "t1", "r1,r2"}, {"panelA", "t2", "r2"}});
	CHECK_FALSE(hasSectionTable(pmoObj, "project_info"));
	CHECK_THROWS(sectionTable(pmoObj, "project_info"));
	CHECK_THROWS(sectionTable(pmoObj, "not_a_section"));
}

TEST_CASE("writeAlleleTable adds fields and errors on unknown or repeated ones", "[pmoTables]") {
	AlleleTablePars pars;
	pars.specimenFields_ = {"site"};
	pars.mhapFields_ = {"umis"};
	pars.representativeFields_ = {"microhaplotype_name"};
	const auto out = alleles(filterPmoByLibrarySampleNames(testPmo(), {"s1-a"}), pars);
	CHECK(out == "library_sample_name\ttarget_name\tseq\tbioinformatics_run_name\tsite\tumis\tmicrohaplotype_name\ns1-a\tt2\tAA\t" + run + "\tA\t7\tt2.0\n");
	pars.specimenFields_ = {"nope"};
	CHECK_THROWS_WITH(alleles(testPmo(), pars), Catch::Matchers::ContainsSubstring("nope"));
	pars.specimenFields_ = {"site", "site"};
	CHECK_THROWS(alleles(testPmo(), pars));
}
