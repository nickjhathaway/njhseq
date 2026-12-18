#include <catch_amalgamated.hpp>
#include <regex>
#include "njhseq/objects/BioDataObject/pmo/pmoMerge.hpp"

using njhseq::VecStr;
using namespace njhseq::pmo;
using Catch::Matchers::ContainsSubstring;
using json = nlohmann::json;

namespace {
PmoGenerationMethod mergeMethod() {
	PmoGenerationMethod ret;
	ret.program_name_ = "tester";
	ret.program_version_ = "1";
	return ret;
}

//only the required sections and fields, the suffix makes the names its own
json minimumPmo(const std::string & suffix, const std::string & target = "tMin") {
	auto ret = json::parse(R"({
"pmo_header": {"pmo_version": "1.1.0"},
"panel_info": [{"panel_name": "panelMin", "reactions": [{"reaction_name": "r1", "panel_targets": [0]}]}],
"target_info": [{"forward_primer": {"seq": "ACGT"}, "reverse_primer": {"seq": "TTGG"}}],
"specimen_info": [{}],
"library_sample_info": [{"specimen_id": 0, "panel_id": 0}],
"representative_microhaplotypes": {"targets": [{"target_id": 0, "microhaplotypes": [{"seq": "AAAA"}]}]},
"detected_microhaplotypes": [{"library_samples": [{"library_sample_id": 0, "target_results": [{"mhaps_target_id": 0, "mhaps": [{"mhap_id": 0, "reads": 10}]}]}]}]
})");
	ret["target_info"][0]["target_name"] = target;
	ret["specimen_info"][0]["specimen_name"] = "spec" + suffix;
	ret["library_sample_info"][0]["library_sample_name"] = "lib" + suffix;
	return ret;
}

//every section and every field of the schema, with custom fields on most entries and no id that's the same in every section
json fullPmo() {
	return json::parse(R"({
"pmo_header": {"pmo_version": "1.1.0", "creation_date": "2026-01-01", "generation_method": {"program_name": "full", "program_version": "1"}},
"targeted_genomes": [
	{"name": "gA", "genome_version": "v1", "taxon_id": [1], "url": "http://a.org/gA", "gff_url": "http://a.org/gA.gff", "chromosomes": ["chrA"], "custom": "gA"},
	{"name": "gB", "genome_version": "v2", "taxon_id": [2, 3], "url": "http://a.org/gB"}],
"target_info": [
	{"target_name": "t0", "gene_name": "geneA", "target_attributes": ["drug"], "custom": "t0",
		"forward_primer": {"seq": "AC", "location": {"genome_id": 1, "chrom": "chrB", "start": 0, "end": 2, "strand": "+", "ref_seq": "AC"}},
		"reverse_primer": {"seq": "TT", "location": {"genome_id": 1, "chrom": "chrB", "start": 20, "end": 22, "strand": "-"}},
		"insert_location": {"genome_id": 1, "chrom": "chrB", "start": 2, "end": 20},
		"markers_of_interest": [{"marker_location": {"genome_id": 1, "chrom": "chrB", "start": 5, "end": 6}, "associations": ["resistance"]}]},
	{"target_name": "t1", "forward_primer": {"seq": "CC"}, "reverse_primer": {"seq": "GT"},
		"insert_location": {"genome_id": 0, "chrom": "chrA", "start": 50, "end": 60}}],
"panel_info": [{"panel_name": "panelA", "custom": "p", "reactions": [{"reaction_name": "r1", "panel_targets": [0], "custom": "r"}, {"reaction_name": "r2", "panel_targets": [0, 1]}]}],
"project_info": [
	{"project_name": "projA", "project_description": "first"},
	{"project_name": "projB", "project_description": "second", "BioProject_accession": "PRJ1", "project_collector_chief_scientist": "someone", "project_contributors": ["x", "y"], "project_type": "TES", "custom": "proj"}],
"sequencing_info": [
	{"sequencing_info_name": "seqA", "seq_platform": "ILLUMINA", "seq_instrument_model": "MiSeq", "library_layout": "paired-end", "library_strategy": "AMPLICON", "library_source": "GENOMIC", "library_selection": "PCR"},
	{"sequencing_info_name": "seqB", "seq_platform": "NANOPORE", "seq_instrument_model": "MinION", "library_layout": "single", "library_strategy": "AMPLICON", "library_source": "GENOMIC", "library_selection": "PCR",
		"seq_date": "2026-01", "seq_center": "here", "library_kit": "kit", "library_screen": "none", "nucl_acid_amp": "a", "nucl_acid_amp_date": "2026-01-01", "nucl_acid_ext": "b", "nucl_acid_ext_date": "2026-01-01", "pcr_cond": "30 cycles", "custom": "seq"}],
"specimen_info": [
	{"specimen_name": "s0", "project_id": 1, "collection_country": "Uganda", "host_age": 25.1, "specimen_taxon_id": [5833], "site": "A",
		"parasite_density_info": [{"parasite_density": 10.5, "parasite_density_method": "qPCR"}], "storage_plate_info": {"plate_name": "pl", "plate_row": "A", "plate_col": 1}},
	{"specimen_name": "s1", "project_id": 0}],
"library_sample_info": [
	{"library_sample_name": "l0", "specimen_id": 1, "panel_id": 0, "sequencing_info_id": 1, "run_accession": "SRR1", "experiment_accession": "SRX1", "fastqs_loc": "here", "alternate_identifiers": ["x"],
		"library_prep_plate_info": {"plate_name": "pl", "plate_row": "B", "plate_col": 2}, "qpcr_parasite_density_info": [{"parasite_density": 2.5, "parasite_density_method": "qPCR"}], "custom": "lib"},
	{"library_sample_name": "l1", "specimen_id": 0, "panel_id": 0, "sequencing_info_id": 0}],
"bioinformatics_methods_info": [
	{"methods": [{"program": "A", "program_version": "1"}]},
	{"methods": [{"program": "B", "program_version": "2", "program_description": "d", "program_url": "http://b.org", "additional_argument": ["--x"]}], "custom": "m"}],
"bioinformatics_run_info": [
	{"bioinformatics_run_name": "runA", "bioinformatics_methods_id": 1, "run_date": "2026-01-01", "custom": "run"},
	{"bioinformatics_run_name": "runB", "bioinformatics_methods_id": 0}],
"representative_microhaplotypes": {"custom": "reps", "targets": [
	{"target_id": 1, "custom": "rep", "mhap_location": {"genome_id": 0, "chrom": "chrA", "start": 50, "end": 60}, "microhaplotypes": [
		{"seq": "CA", "microhaplotype_name": "t1.0", "quality": "II", "alt_annotations": ["wt"], "custom": "hap",
			"masking": [{"seq_start": 0, "seq_segment_size": 1, "replacement_size": 1, "masking_generation_description": "trf"}],
			"pseudocigar": {"pseudocigar_seq": "1T", "ref_loc": {"genome_id": 0, "chrom": "chrA", "start": 50, "end": 60}, "pseudocigar_generation_description": "d"},
			"associated_seq_variants": [{"genome_id": 0, "chrom": "chrA", "start": 51, "end": 52, "ref_seq": "T", "alt_seq": "A"}],
			"associated_protein_variants": [{"protein_location": {"genome_id": 0, "chrom": "geneA.1", "start": 3, "end": 4, "alt_seq": "K"}, "codon_genomic_location": {"genome_id": 0, "chrom": "chrA", "start": 50, "end": 53}, "gene_name": "geneA", "alternative_gene_name": "gA"}]},
		{"seq": "CC", "microhaplotype_name": "t1.1"}]},
	{"target_id": 0, "microhaplotypes": [{"seq": "AA"}]}]},
"detected_microhaplotypes": [
	{"bioinformatics_run_id": 1, "custom": "detected", "library_samples": [
		{"library_sample_id": 1, "custom": "sample", "target_results": [{"mhaps_target_id": 0, "custom": "results", "mhaps": [{"mhap_id": 1, "reads": 50, "umis": 7, "custom": "call"}, {"mhap_id": 0, "reads": 3}]}, {"mhaps_target_id": 1, "mhaps": [{"mhap_id": 0, "reads": 9}]}]}]},
	{"bioinformatics_run_id": 0, "library_samples": [
		{"library_sample_id": 0, "target_results": [{"mhaps_target_id": 1, "mhaps": [{"mhap_id": 0, "reads": 20}]}]},
		{"library_sample_id": 1, "target_results": [{"mhaps_target_id": 1, "mhaps": [{"mhap_id": 0, "reads": 8}]}]}]}],
"read_counts_by_stage": [
	{"bioinformatics_run_id": 1, "custom": "counts", "read_counts_by_library_sample_by_stage": [
		{"library_sample_id": 1, "total_raw_count": 200, "custom": "c", "read_counts_for_targets": [{"target_id": 1, "custom": "tc", "stages": [{"stage": "raw", "reads": 120, "custom": "s"}]}]}]},
	{"bioinformatics_run_id": 0, "read_counts_by_library_sample_by_stage": [{"library_sample_id": 0, "total_raw_count": 20}, {"library_sample_id": 1, "total_raw_count": 90}]}]
})");
}

PortableMicrohaplotypeObject toPmo(const json & j) {
	auto ret = PortableMicrohaplotypeObject::from_json(j);
	ret.validate();
	return ret;
}

json merge(const std::vector<json> & pmos) {
	std::vector<PortableMicrohaplotypeObject> all;
	for (const auto & pmo : pmos) {
		all.emplace_back(toPmo(pmo));
	}
	const auto merged = mergePmos(all, mergeMethod());
	REQUIRE(findPmoIdProblems(merged).empty());
	return merged.to_json();
}

//warnings of a merge that worked
std::string warningsOf(const std::vector<json> & pmos) {
	PmoMerger merger(mergeMethod());
	for (const auto & pmo : pmos) {
		merger.add(toPmo(pmo));
	}
	const auto merged = merger.finish();
	return njh::conToStr(merger.warnings(), "\n");
}

json withoutHeader(json j) {
	j.erase("pmo_header");
	return j;
}

//the genome_id of every location under j
void nameGenomes(json & j, const json & pmo) {
	if (j.is_object() && j.contains("genome_id")) {
		const auto & genome = pmo["targeted_genomes"].at(j["genome_id"].get<size_t>());
		j["genome_id"] = genome["name"].get<std::string>() + " " + genome["genome_version"].get<std::string>();
	}
	if (j.is_structured()) {
		for (auto & child : j) {
			nameGenomes(child, pmo);
		}
	}
}

//everything in a PMO keyed by names, with no ids left
json byName(const json & pmo) {
	json ret = json::object();
	auto nameOf = [&pmo](const char * section, const json & id, const char * field) {
		return pmo.at(section).at(id.get<size_t>()).at(field).get<std::string>();
	};
	for (auto genome : pmo.value("targeted_genomes", json::array())) {
		ret["genomes"][genome["name"].get<std::string>() + " " + genome["genome_version"].get<std::string>()] = genome;
	}
	for (auto target : pmo["target_info"]) {
		nameGenomes(target, pmo);
		ret["targets"][target["target_name"].get<std::string>()] = target;
	}
	for (auto panel : pmo["panel_info"]) {
		for (auto & reaction : panel["reactions"]) {
			for (auto & target : reaction["panel_targets"]) {
				target = nameOf("target_info", target, "target_name");
			}
		}
		ret["panels"][panel["panel_name"].get<std::string>()] = panel;
	}
	for (const auto & project : pmo.value("project_info", json::array())) {
		ret["projects"][project["project_name"].get<std::string>()] = project;
	}
	for (auto specimen : pmo["specimen_info"]) {
		if (specimen.contains("project_id")) {
			specimen["project_id"] = nameOf("project_info", specimen["project_id"], "project_name");
		}
		ret["specimens"][specimen["specimen_name"].get<std::string>()] = specimen;
	}
	for (auto library : pmo["library_sample_info"]) {
		library["specimen_id"] = nameOf("specimen_info", library["specimen_id"], "specimen_name");
		library["panel_id"] = nameOf("panel_info", library["panel_id"], "panel_name");
		if (library.contains("sequencing_info_id")) {
			library["sequencing_info_id"] = pmo["sequencing_info"].at(library["sequencing_info_id"].get<size_t>());
		}
		ret["libraries"][library["library_sample_name"].get<std::string>()] = library;
	}
	for (auto run : pmo.value("bioinformatics_run_info", json::array())) {
		run["bioinformatics_methods_id"] = pmo["bioinformatics_methods_info"].at(run["bioinformatics_methods_id"].get<size_t>());
		ret["runs"][run["bioinformatics_run_name"].get<std::string>()] = run;
	}
	const auto & reps = pmo["representative_microhaplotypes"]["targets"];
	for (auto rep : reps) {
		nameGenomes(rep, pmo);
		const auto target = nameOf("target_info", rep["target_id"], "target_name");
		for (const auto & mhap : rep["microhaplotypes"]) {
			ret["mhaps"][target][mhap["seq"].get<std::string>()] = mhap;
		}
		rep.erase("target_id");
		rep.erase("microhaplotypes");
		ret["reps"][target] = rep;
	}
	auto runOf = [&nameOf](const json & results) {
		return results.contains("bioinformatics_run_id") ? nameOf("bioinformatics_run_info", results["bioinformatics_run_id"], "bioinformatics_run_name") : std::string("no run");
	};
	for (const auto & run : pmo["detected_microhaplotypes"]) {
		for (const auto & sample : run["library_samples"]) {
			for (auto results : sample["target_results"]) {
				const auto & rep = reps.at(results["mhaps_target_id"].get<size_t>());
				for (auto & mhap : results["mhaps"]) {
					mhap["mhap_id"] = rep["microhaplotypes"].at(mhap["mhap_id"].get<size_t>())["seq"];
				}
				results.erase("mhaps_target_id");
				ret["detected"][runOf(run)][nameOf("library_sample_info", sample["library_sample_id"], "library_sample_name")][nameOf("target_info", rep["target_id"], "target_name")] = results;
			}
		}
	}
	for (const auto & run : pmo.value("read_counts_by_stage", json::array())) {
		for (auto counts : run["read_counts_by_library_sample_by_stage"]) {
			if (counts.contains("read_counts_for_targets")) {
				for (auto & target : counts["read_counts_for_targets"]) {
					target["target_id"] = nameOf("target_info", target["target_id"], "target_name");
				}
			}
			const auto name = nameOf("library_sample_info", counts["library_sample_id"], "library_sample_name");
			counts.erase("library_sample_id");
			ret["counts"][runOf(run)][name] = counts;
		}
	}
	return ret;
}

//the by name versions of PMOs without entries in common
json unionOf(json first, const json & second) {
	first.merge_patch(second);
	return first;
}

//take out an optional section and the ids that refer to it
json without(json pmo, const std::string & section) {
	auto eraseField = [](json & entries, const char * field) {
		for (auto & entry : entries) {
			entry.erase(field);
		}
	};
	if ("targeted_genomes" == section) {
		for (auto & target : pmo["target_info"]) {
			target.erase("insert_location");
			target.erase("markers_of_interest");
			target["forward_primer"].erase("location");
			target["reverse_primer"].erase("location");
		}
		for (auto & target : pmo["representative_microhaplotypes"]["targets"]) {
			target.erase("mhap_location");
			for (const auto field : {"pseudocigar", "associated_seq_variants", "associated_protein_variants"}) {
				eraseField(target["microhaplotypes"], field);
			}
		}
	} else if ("project_info" == section) {
		eraseField(pmo["specimen_info"], "project_id");
	} else if ("sequencing_info" == section) {
		eraseField(pmo["library_sample_info"], "sequencing_info_id");
	} else if ("bioinformatics_run_info" == section) {
		//without runs the same library sample can't be in both
		pmo["detected_microhaplotypes"].erase(1);
		eraseField(pmo["detected_microhaplotypes"], "bioinformatics_run_id");
		if (pmo.contains("read_counts_by_stage")) {
			pmo["read_counts_by_stage"].erase(1);
			eraseField(pmo["read_counts_by_stage"], "bioinformatics_run_id");
		}
		pmo.erase("bioinformatics_methods_info");
	}
	pmo.erase(section);
	return pmo;
}

const VecStr optionalSections{"targeted_genomes", "project_info", "sequencing_info", "bioinformatics_run_info", "read_counts_by_stage"};
}  // namespace

TEST_CASE("merging one PMO gives the same PMO", "[pmoMerge]") {
	REQUIRE(findPmoIdProblems(toPmo(fullPmo())).empty());
	REQUIRE(withoutHeader(fullPmo()) == withoutHeader(merge({fullPmo()})));
	REQUIRE(withoutHeader(minimumPmo("1")) == withoutHeader(merge({minimumPmo("1")})));
	REQUIRE(warningsOf({fullPmo()}).empty());
}

TEST_CASE("a minimum and a fully loaded PMO merge in either order", "[pmoMerge]") {
	const auto expected = unionOf(byName(fullPmo()), byName(minimumPmo("1")));
	REQUIRE(expected == byName(merge({fullPmo(), minimumPmo("1")})));
	REQUIRE(expected == byName(merge({minimumPmo("1"), fullPmo()})));
	//the results without a run aren't given one of the other PMO
	const auto merged = merge({minimumPmo("1"), fullPmo()});
	REQUIRE(3 == merged["detected_microhaplotypes"].size());
	REQUIRE_FALSE(merged["detected_microhaplotypes"][0].contains("bioinformatics_run_id"));
	REQUIRE(warningsOf({minimumPmo("1"), fullPmo()}).empty());
}

TEST_CASE("PMOs with any mix of optional sections merge", "[pmoMerge]") {
	//every combination of the optional sections
	for (uint32_t mix = 0; mix < (1u << optionalSections.size()); ++mix) {
		auto some = fullPmo();
		std::string missing;
		for (size_t pos = 0; pos < optionalSections.size(); ++pos) {
			if (mix & (1u << pos)) {
				some = without(some, optionalSections[pos]);
				missing += optionalSections[pos] + " ";
			}
		}
		INFO("without " << missing);
		REQUIRE(withoutHeader(some) == withoutHeader(merge({some})));
		const auto expected = unionOf(byName(some), byName(minimumPmo("1")));
		REQUIRE(expected == byName(merge({minimumPmo("1"), some})));
		REQUIRE(expected == byName(merge({some, minimumPmo("1")})));
		for (const auto & section : optionalSections) {
			REQUIRE(some.contains(section) == merge({minimumPmo("1"), some}).contains(section));
		}
	}
}

TEST_CASE("every id is updated when the sections are in another order", "[pmoMerge]") {
	//a PMO with its own names and its entries after ones that aren't in fullPmo, so no id stays the same
	auto other = json::parse(std::regex_replace(fullPmo().dump(), std::regex("\"(t0|t1|s0|s1|l0|l1|runA|runB|projA|projB|seqA|seqB|panelA|gA|gB)\""), "\"$1x\""));
	const auto merged = merge({fullPmo(), other});
	REQUIRE(unionOf(byName(fullPmo()), byName(other)) == byName(merged));
	REQUIRE(4 == merged["targeted_genomes"].size());
	REQUIRE(4 == merged["sequencing_info"].size());
	//the same methods in both PMOs
	REQUIRE(2 == merged["bioinformatics_methods_info"].size());
	REQUIRE(4 == merged["bioinformatics_run_info"].size());
	//the primer and pseudocigar locations, the second genome of other is the fourth of the merged one
	REQUIRE(3 == merged["target_info"][2]["forward_primer"]["location"]["genome_id"]);
	REQUIRE(3 == merged["target_info"][2]["reverse_primer"]["location"]["genome_id"]);
	REQUIRE(2 == merged["representative_microhaplotypes"]["targets"][2]["microhaplotypes"][0]["pseudocigar"]["ref_loc"]["genome_id"]);
}

TEST_CASE("ids without an entry are errors", "[pmoMerge]") {
	const std::string hap = "/representative_microhaplotypes/targets/0/microhaplotypes/0";
	const std::vector<std::pair<std::string, std::string>> ids{
		{"/target_info/0/insert_location/genome_id", "target t0 insert_location refers to genome 99 but there are only 2 targeted_genomes"},
		{"/target_info/0/forward_primer/location/genome_id", "forward_primer location refers to genome 99"},
		{"/target_info/0/reverse_primer/location/genome_id", "reverse_primer location refers to genome 99"},
		{"/target_info/0/markers_of_interest/0/marker_location/genome_id", "marker_location refers to genome 99"},
		{"/representative_microhaplotypes/targets/0/mhap_location/genome_id", "mhap_location refers to genome 99"},
		{hap + "/pseudocigar/ref_loc/genome_id", "pseudocigar ref_loc refers to genome 99"},
		{hap + "/associated_seq_variants/0/genome_id", "associated_seq_variants refers to genome 99"},
		{hap + "/associated_protein_variants/0/protein_location/genome_id", "protein_location refers to genome 99"},
		{hap + "/associated_protein_variants/0/codon_genomic_location/genome_id", "codon_genomic_location refers to genome 99"},
		{"/panel_info/0/reactions/1/panel_targets/1", "panel panelA reaction r2 refers to target 99"},
		{"/specimen_info/0/project_id", "specimen s0 refers to project 99"},
		{"/library_sample_info/0/specimen_id", "library sample l0 refers to specimen 99"},
		{"/library_sample_info/0/panel_id", "library sample l0 refers to panel 99"},
		{"/library_sample_info/0/sequencing_info_id", "library sample l0 refers to sequencing info 99"},
		{"/bioinformatics_run_info/0/bioinformatics_methods_id", "bioinformatics run runA refers to bioinformatics methods 99"},
		{"/representative_microhaplotypes/targets/0/target_id", "representative_microhaplotypes refers to target 99"},
		{"/detected_microhaplotypes/0/bioinformatics_run_id", "detected_microhaplotypes refers to bioinformatics run 99"},
		{"/detected_microhaplotypes/0/library_samples/0/library_sample_id", "detected_microhaplotypes refers to library sample 99"},
		{"/detected_microhaplotypes/0/library_samples/0/target_results/0/mhaps_target_id", "detected_microhaplotypes refers to target 99"},
		{"/detected_microhaplotypes/0/library_samples/0/target_results/0/mhaps/0/mhap_id", "detected_microhaplotypes refers to haplotype 99"},
		{"/read_counts_by_stage/0/bioinformatics_run_id", "read_counts_by_stage refers to bioinformatics run 99"},
		{"/read_counts_by_stage/0/read_counts_by_library_sample_by_stage/0/library_sample_id", "read_counts_by_stage refers to library sample 99"},
		{"/read_counts_by_stage/0/read_counts_by_library_sample_by_stage/0/read_counts_for_targets/0/target_id", "read_counts_by_stage refers to target 99"}};
	for (const auto & id : ids) {
		auto bad = fullPmo();
		bad.at(json::json_pointer(id.first)) = 99;
		INFO(id.first);
		REQUIRE(1 == findPmoIdProblems(toPmo(bad)).size());
		REQUIRE_THROWS_WITH(merge({minimumPmo("1"), bad}), ContainsSubstring(id.second));
	}
	//a whole section that's missing while there are ids for it
	for (const std::string section : {"targeted_genomes", "project_info", "sequencing_info", "bioinformatics_methods_info", "bioinformatics_run_info"}) {
		auto bad = fullPmo();
		bad.erase(section);
		REQUIRE_THROWS_WITH(merge({bad}), ContainsSubstring("but there are only 0 " + section));
	}
	//optional ids can be NA
	auto na = fullPmo();
	na["specimen_info"][0]["project_id"] = "NA";
	na["library_sample_info"][0]["sequencing_info_id"] = "NA";
	REQUIRE(findPmoIdProblems(toPmo(na)).empty());
	REQUIRE_NOTHROW(merge({na, minimumPmo("1")}));
}

TEST_CASE("projects with the same name are merged", "[pmoMerge]") {
	auto pmo1 = minimumPmo("1");
	auto pmo2 = minimumPmo("2");
	pmo1["project_info"] = json::parse(R"([{"project_name": "p", "project_description": "d", "project_type": "NA"}])");
	pmo2["project_info"] = json::parse(R"([{"project_name": "other", "project_description": "d"}, {"project_name": "p", "project_description": "d", "project_type": "TES", "BioProject_accession": "PRJ1"}])");
	pmo1["specimen_info"][0]["project_id"] = 0;
	pmo2["specimen_info"][0]["project_id"] = 1;
	SECTION("missing and NA fields are filled in") {
		const auto merged = merge({pmo1, pmo2});
		REQUIRE(2 == merged["project_info"].size());
		REQUIRE("TES" == merged["project_info"][0]["project_type"]);
		REQUIRE("PRJ1" == merged["project_info"][0]["BioProject_accession"]);
		REQUIRE(0 == merged["specimen_info"][0]["project_id"]);
		REQUIRE(0 == merged["specimen_info"][1]["project_id"]);
	}
	SECTION("different information is an error") {
		pmo2["project_info"][1]["project_description"] = "e";
		REQUIRE_THROWS_WITH(merge({pmo1, pmo2}), ContainsSubstring("project p has conflicting values for project_description: \"d\" and \"e\""));
	}
	SECTION("a specimen in different projects is an error") {
		pmo2 = minimumPmo("1", "t2");
		pmo2["project_info"] = json::parse(R"([{"project_name": "other", "project_description": "d"}])");
		pmo2["specimen_info"][0]["project_id"] = 0;
		REQUIRE_THROWS_WITH(merge({pmo1, pmo2}), ContainsSubstring("specimen spec1 is in different projects: p and other"));
	}
}

TEST_CASE("sequencing entries become one only when they're the same", "[pmoMerge]") {
	auto pmo1 = minimumPmo("1");
	auto pmo2 = minimumPmo("2");
	pmo1["sequencing_info"] = json::array({fullPmo()["sequencing_info"][0]});
	pmo2["sequencing_info"] = fullPmo()["sequencing_info"];
	pmo1["library_sample_info"][0]["sequencing_info_id"] = 0;
	pmo2["library_sample_info"][0]["sequencing_info_id"] = 0;
	SECTION("the same") {
		const auto merged = merge({pmo1, pmo2});
		REQUIRE(2 == merged["sequencing_info"].size());
		REQUIRE(0 == merged["library_sample_info"][1]["sequencing_info_id"]);
		REQUIRE(warningsOf({pmo1, pmo2}).empty());
	}
	SECTION("the same name with something different") {
		pmo2["sequencing_info"][0]["library_selection"] = "Hybrid Selection";
		const auto merged = merge({pmo1, pmo2});
		REQUIRE(3 == merged["sequencing_info"].size());
		REQUIRE("Hybrid Selection" == merged["sequencing_info"][merged["library_sample_info"][1]["sequencing_info_id"].get<size_t>()]["library_selection"]);
		REQUIRE_THAT(warningsOf({pmo1, pmo2}), ContainsSubstring("sequencing_info with the same name is different") && ContainsSubstring("(1): seqA"));
	}
	SECTION("the same name twice within a PMO isn't a difference between PMOs") {
		pmo2["sequencing_info"][0]["sequencing_info_name"] = "seqB";
		REQUIRE(3 == merge({pmo1, pmo2})["sequencing_info"].size());
		REQUIRE(warningsOf({pmo1, pmo2}).empty());
	}
	SECTION("a library sample with different sequencing is an error") {
		pmo2["library_sample_info"][0]["sequencing_info_id"] = 1;
		pmo2["library_sample_info"][0]["library_sample_name"] = "lib1";
		pmo2["specimen_info"][0]["specimen_name"] = "spec1";
		REQUIRE_THROWS_WITH(merge({pmo1, pmo2}), ContainsSubstring("library sample lib1 has different sequencing_info") && ContainsSubstring("MinION"));
	}
}

TEST_CASE("bioinformatics runs", "[pmoMerge]") {
	auto withRun = [](json pmo, const std::string & run, const std::string & version) {
		pmo["bioinformatics_methods_info"] = json::array({{{"methods", json::array({{{"program", "A"}, {"program_version", version}}})}}});
		pmo["bioinformatics_run_info"] = json::array({{{"bioinformatics_run_name", run}, {"bioinformatics_methods_id", 0}}});
		pmo["detected_microhaplotypes"][0]["bioinformatics_run_id"] = 0;
		pmo["read_counts_by_stage"] = json::parse(R"([{"bioinformatics_run_id": 0, "read_counts_by_library_sample_by_stage": [{"library_sample_id": 0, "total_raw_count": 100}]}])");
		return pmo;
	};
	SECTION("the same run in PMOs per target is one run") {
		auto pmo2 = withRun(minimumPmo("1", "t2"), "run", "1");
		pmo2["bioinformatics_run_info"][0]["run_date"] = "2026-01-01";
		const auto merged = merge({withRun(minimumPmo("1", "t1"), "run", "1"), pmo2});
		REQUIRE(1 == merged["bioinformatics_run_info"].size());
		REQUIRE("2026-01-01" == merged["bioinformatics_run_info"][0]["run_date"]);
		REQUIRE(1 == merged["detected_microhaplotypes"].size());
		REQUIRE(2 == merged["detected_microhaplotypes"][0]["library_samples"][0]["target_results"].size());
	}
	SECTION("a library sample in two runs keeps the results of each") {
		auto pmo1 = withRun(minimumPmo("1"), "run1", "1");
		auto pmo2 = withRun(minimumPmo("1"), "run2", "1");
		pmo2["detected_microhaplotypes"][0]["library_samples"][0]["target_results"][0]["mhaps"][0]["reads"] = 25;
		//the total is per run
		pmo2["read_counts_by_stage"][0]["read_counts_by_library_sample_by_stage"][0]["total_raw_count"] = 300;
		const auto merged = merge({pmo1, pmo2});
		REQUIRE(1 == merged["library_sample_info"].size());
		REQUIRE(1 == merged["bioinformatics_methods_info"].size());
		const auto named = byName(merged);
		REQUIRE(10 == named["detected"]["run1"]["lib1"]["tMin"]["mhaps"][0]["reads"]);
		REQUIRE(25 == named["detected"]["run2"]["lib1"]["tMin"]["mhaps"][0]["reads"]);
		REQUIRE(100 == named["counts"]["run1"]["lib1"]["total_raw_count"]);
		REQUIRE(300 == named["counts"]["run2"]["lib1"]["total_raw_count"]);
	}
	SECTION("the same target twice in one run is an error") {
		REQUIRE_THROWS_WITH(merge({withRun(minimumPmo("1"), "run", "1"), withRun(minimumPmo("1"), "run", "1")}),
				ContainsSubstring("library sample lib1 has results for target tMin more than once in bioinformatics run run"));
	}
	SECTION("the same run name with different methods is an error") {
		REQUIRE_THROWS_WITH(merge({withRun(minimumPmo("1"), "run", "1"), withRun(minimumPmo("2"), "run", "2")}),
				ContainsSubstring("bioinformatics run run has different bioinformatics_methods_info"));
	}
	SECTION("the same run name with different dates is an error") {
		auto pmo1 = withRun(minimumPmo("1"), "run", "1");
		auto pmo2 = withRun(minimumPmo("2"), "run", "1");
		pmo1["bioinformatics_run_info"][0]["run_date"] = "2026-01-01";
		pmo2["bioinformatics_run_info"][0]["run_date"] = "2026-01-02";
		REQUIRE_THROWS_WITH(merge({pmo1, pmo2}), ContainsSubstring("bioinformatics run run has conflicting values for run_date"));
	}
	SECTION("results without a run belong to the only run of their PMO") {
		auto pmo1 = withRun(minimumPmo("1"), "run1", "1");
		pmo1["detected_microhaplotypes"][0].erase("bioinformatics_run_id");
		const auto named = byName(merge({withRun(minimumPmo("2"), "run2", "1"), pmo1}));
		REQUIRE(named["detected"]["run1"].contains("lib1"));
	}
	SECTION("merging a merged PMO again keeps the results without a run separate") {
		//only the one without a run has read counts for its library sample
		auto noRun = minimumPmo("1");
		noRun["read_counts_by_stage"] = json::parse(R"([{"read_counts_by_library_sample_by_stage": [{"library_sample_id": 0, "total_raw_count": 5}]}])");
		auto run = withRun(minimumPmo("2"), "run", "1");
		run.erase("read_counts_by_stage");
		const auto once = merge({noRun, run});
		REQUIRE(withoutHeader(once) == withoutHeader(merge({once})));
		REQUIRE(byName(merge({noRun, run, minimumPmo("3")})) == byName(merge({once, minimumPmo("3")})));
		REQUIRE(byName(once)["counts"].contains("no run"));
	}
	SECTION("results without any run are together") {
		const auto merged = merge({minimumPmo("1"), withRun(minimumPmo("2"), "run", "1"), minimumPmo("3")});
		REQUIRE(2 == merged["detected_microhaplotypes"].size());
		REQUIRE(2 == merged["detected_microhaplotypes"][0]["library_samples"].size());
		REQUIRE_THROWS_WITH(merge({minimumPmo("1"), minimumPmo("1")}), ContainsSubstring("more than once"));
	}
}

TEST_CASE("library samples that don't match are errors with the names of what's different", "[pmoMerge]") {
	auto pmo2 = minimumPmo("1", "t2");
	SECTION("specimen") {
		pmo2["specimen_info"][0]["specimen_name"] = "specOther";
		REQUIRE_THROWS_WITH(merge({minimumPmo("1"), pmo2}), ContainsSubstring("library sample lib1 is from different specimens: spec1 and specOther"));
	}
	SECTION("panel") {
		pmo2["panel_info"][0]["panel_name"] = "panelOther";
		REQUIRE_THROWS_WITH(merge({minimumPmo("1"), pmo2}), ContainsSubstring("library sample lib1 is from different panels: panelMin and panelOther"));
	}
}

TEST_CASE("targets and haplotypes are filled in and the first value is kept for differences", "[pmoMerge]") {
	const auto full = fullPmo();
	//the same targets over another sample, first without anything optional
	auto bare = json::parse(std::regex_replace(without(full, "targeted_genomes").dump(), std::regex("\"(s0|s1|l0|l1)\""), "\"$1x\""));
	for (auto & target : bare["target_info"]) {
		target = {{"target_name", target["target_name"]}, {"forward_primer", target["forward_primer"]}, {"reverse_primer", target["reverse_primer"]}};
	}
	for (auto & target : bare["representative_microhaplotypes"]["targets"]) {
		for (auto & mhap : target["microhaplotypes"]) {
			mhap = {{"seq", mhap["seq"]}};
		}
	}
	SECTION("filled in, whichever is first") {
		for (const auto & pmos : std::vector<std::vector<json>>{{bare, full}, {full, bare}}) {
			const auto named = byName(merge(pmos));
			const auto expected = byName(full);
			REQUIRE(expected["targets"] == named["targets"]);
			REQUIRE(expected["mhaps"] == named["mhaps"]);
			REQUIRE(expected["reps"] == named["reps"]);
			REQUIRE(expected["panels"] == named["panels"]);
			REQUIRE(warningsOf(pmos).empty());
		}
	}
	SECTION("differences are kept from the first PMO with a warning") {
		auto other = json::parse(std::regex_replace(full.dump(), std::regex("\"(s0|s1|l0|l1)\""), "\"$1x\""));
		auto & target = other["target_info"][0];
		target["gene_name"] = "geneOther";
		target["insert_location"]["start"] = 3;
		target["target_attributes"] = {"drug", "diversity"};
		target["markers_of_interest"].push_back({{"marker_location", {{"genome_id", 1}, {"chrom", "chrB"}, {"start", 9}, {"end", 10}}}});
		auto & mhap = other["representative_microhaplotypes"]["targets"][0]["microhaplotypes"][0];
		mhap["quality"] = "??";
		mhap["alt_annotations"] = {"mut"};
		mhap["microhaplotype_name"] = "other.0";
		const auto merged = merge({full, other});
		REQUIRE("geneA" == merged["target_info"][0]["gene_name"]);
		REQUIRE(2 == merged["target_info"][0]["insert_location"]["start"]);
		REQUIRE(json({"drug", "diversity"}) == merged["target_info"][0]["target_attributes"]);
		REQUIRE(2 == merged["target_info"][0]["markers_of_interest"].size());
		const auto & mergedMhap = merged["representative_microhaplotypes"]["targets"][0]["microhaplotypes"][0];
		REQUIRE("II" == mergedMhap["quality"]);
		REQUIRE("t1.0" == mergedMhap["microhaplotype_name"]);
		REQUIRE(json({"wt", "mut"}) == mergedMhap["alt_annotations"]);
		REQUIRE_THAT(warningsOf({full, other}), ContainsSubstring("target gene_name differs between PMOs, the first one was kept (1): t0")
				&& ContainsSubstring("target insert_location differs") && ContainsSubstring("haplotype quality differs between PMOs, the first one was kept (1): t1"));
	}
	SECTION("different primers are an error") {
		bare["target_info"][1]["reverse_primer"]["seq"] = "GGGG";
		REQUIRE_THROWS_WITH(merge({full, bare}), ContainsSubstring("target t1 has different primers"));
	}
}

TEST_CASE("custom sections aren't carried over and are in the warnings", "[pmoMerge]") {
	auto pmo = fullPmo();
	pmo["my_section"] = json::array({1});
	REQUIRE_FALSE(merge({pmo}).contains("my_section"));
	REQUIRE_THAT(warningsOf({pmo}), ContainsSubstring("custom sections aren't carried over to the merged PMO (1): my_section"));
}

TEST_CASE("genomes with conflicting information are an error", "[pmoMerge]") {
	auto pmo1 = minimumPmo("1");
	auto pmo2 = minimumPmo("2");
	pmo1["targeted_genomes"] = fullPmo()["targeted_genomes"];
	pmo2["targeted_genomes"] = fullPmo()["targeted_genomes"];
	pmo2["targeted_genomes"][1]["taxon_id"] = {9};
	REQUIRE_THROWS_WITH(merge({pmo1, pmo2}), ContainsSubstring("genome gB v2 has conflicting values for taxon_id"));
}
