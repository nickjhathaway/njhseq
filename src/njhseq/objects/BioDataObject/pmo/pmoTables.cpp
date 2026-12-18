//
// Counts and flat tables out of a PMO, ported from the PMOProcessor counts and PMOExporter of pmotools-python
//

#include "pmoTables.hpp"

namespace njhseq::pmo {

namespace {
using TableRow = std::map<std::string, std::string>;

[[noreturn]] void throwTableError(const std::string & what) {
	std::stringstream ss;
	ss << "njhseq::pmo::pmoTables, error, " << what << "\n";
	throw std::runtime_error{ss.str()};
}

bool isSimple(const nlohmann::json & value) {
	return !value.is_object() && !value.is_array();
}

bool isSimpleOrList(const nlohmann::json & value) {
	return isSimple(value) || (value.is_array() && std::all_of(value.begin(), value.end(), isSimple));
}

std::string numberText(double number) {
	return nlohmann::json(number).dump();
}

//add the fields that fit in a cell, leaving out fields handled separately
void addFields(TableRow & row, const nlohmann::json & entry, const std::string & prefix = "", const std::set<std::string> & skip = {}) {
	for (const auto & field : entry.items()) {
		if (!njh::in(field.key(), skip) && isSimpleOrList(field.value())) {
			row[prefix + field.key()] = pmoFieldText(field.value());
		}
	}
}

//the leading columns that any row has and then the rest by name
table rowsToTable(const std::vector<TableRow> & rows, const VecStr & leadingColumns) {
	std::set<std::string> columns;
	for (const auto & row : rows) {
		for (const auto & cell : row) {
			columns.emplace(cell.first);
		}
	}
	VecStr columnNames;
	for (const auto & column : leadingColumns) {
		if (0 < columns.erase(column) || rows.empty()) {
			columnNames.emplace_back(column);
		}
	}
	columnNames.insert(columnNames.end(), columns.begin(), columns.end());
	table ret(columnNames);
	for (const auto & row : rows) {
		VecStr content;
		for (const auto & column : columnNames) {
			auto search = row.find(column);
			content.emplace_back(row.end() == search ? "NA" : search->second);
		}
		ret.addRow(content);
	}
	return ret;
}

//ids can be missing (max) or past the end in a PMO that otherwise validates
template<typename T>
std::string nameOf(const std::vector<T> & entries, uint32_t id, std::string T::*name) {
	return id < entries.size() ? pmoFieldText(entries[id].*name) : "NA";
}

const std::string & targetNameOfResults(const PortableMicrohaplotypeObject & pmoObj, const DetectedMicrohaplotypesForTarget & results) {
	return pmoObj.target_info_.at(pmoObj.representative_microhaplotypes_.targets_.at(results.mhaps_target_id_).target_id_).target_name_;
}

uint64_t readsOf(const DetectedMicrohaplotypesForTarget & results) {
	uint64_t ret = 0;
	for (const auto & mhap : results.mhaps_) {
		ret += mhap.reads_;
	}
	return ret;
}

bool hasRunId(const DetectedMicrohaplotypes & run) {
	return run.bioinformatics_run_id_.has_value() && std::numeric_limits<uint32_t>::max() != run.bioinformatics_run_id_.value();
}

//sorts by number and has the text to write
using RunKey = std::pair<uint32_t, std::string>;

RunKey runKey(const PortableMicrohaplotypeObject & pmoObj, uint32_t runPos) {
	const auto & run = pmoObj.detected_microhaplotypes_[runPos];
	if (hasRunId(run)) {
		return {run.bioinformatics_run_id_.value(), estd::to_string(run.bioinformatics_run_id_.value())};
	}
	return {runPos, njh::pasteAsStr("detected_microhaplotypes_count_idx_", runPos)};
}

//the entries of a section that just have their own fields
template<typename T>
table simpleSectionTable(const std::vector<T> & entries, const VecStr & leadingColumns, const std::string & idColumn = "") {
	std::vector<TableRow> rows;
	for (const auto pos : iter::range(entries.size())) {
		TableRow row;
		addFields(row, entries[pos].to_json());
		if (!idColumn.empty()) {
			row[idColumn] = estd::to_string(pos);
		}
		rows.emplace_back(row);
	}
	return rowsToTable(rows, leadingColumns);
}

table specimenTable(const PortableMicrohaplotypeObject & pmoObj) {
	std::vector<TableRow> rows;
	for (const auto & specimen : pmoObj.specimen_info_) {
		TableRow row;
		addFields(row, specimen.to_json());
		if (specimen.project_id_.has_value() && pmoObj.project_info_.has_value()) {
			row.erase("project_id");
			row["project_name"] = nameOf(pmoObj.project_info_.value(), specimen.project_id_.value(), &ProjectInfo::project_name_);
		}
		rows.emplace_back(row);
	}
	return rowsToTable(rows, {"specimen_name"});
}

table specimenTravelTable(const PortableMicrohaplotypeObject & pmoObj) {
	std::vector<TableRow> rows;
	for (const auto & specimen : pmoObj.specimen_info_) {
		if (!specimen.travel_out_six_month_.has_value()) {
			continue;
		}
		for (const auto & travel : specimen.travel_out_six_month_.value()) {
			TableRow row;
			addFields(row, travel.to_json());
			row["specimen_name"] = specimen.specimen_name_;
			rows.emplace_back(row);
		}
	}
	return rowsToTable(rows, {"specimen_name", "travel_country", "travel_start_date", "travel_end_date"});
}

table librarySampleTable(const PortableMicrohaplotypeObject & pmoObj) {
	std::vector<TableRow> rows;
	for (const auto & library : pmoObj.library_sample_info_) {
		TableRow row;
		addFields(row, library.to_json(), "", {"specimen_id", "panel_id"});
		row["specimen_name"] = nameOf(pmoObj.specimen_info_, library.specimen_id_, &SpecimenInfo::specimen_name_);
		row["panel_name"] = nameOf(pmoObj.panel_info_, library.panel_id_, &PanelInfo::panel_name_);
		if (library.sequencing_info_id_.has_value() && pmoObj.sequencing_info_.has_value()) {
			row.erase("sequencing_info_id");
			row["sequencing_info_name"] = nameOf(pmoObj.sequencing_info_.value(), library.sequencing_info_id_.value(), &SequencingInfo::sequencing_info_name_);
		}
		rows.emplace_back(row);
	}
	return rowsToTable(rows, {"library_sample_name", "specimen_name", "panel_name"});
}

table panelTable(const PortableMicrohaplotypeObject & pmoObj) {
	std::vector<TableRow> rows;
	for (const auto & panel : pmoObj.panel_info_) {
		TableRow panelRow;
		addFields(panelRow, panel.to_json(), "", {"reactions"});
		//targets in the order they're first in a reaction
		std::vector<std::pair<uint32_t, VecStr>> reactionsPerTarget;
		std::unordered_map<uint32_t, uint32_t> targetPositions;
		for (const auto & reaction : panel.reactions_) {
			for (const auto targetId : reaction.panel_targets_) {
				const auto added = targetPositions.emplace(targetId, reactionsPerTarget.size());
				if (added.second) {
					reactionsPerTarget.emplace_back(targetId, VecStr{});
				}
				reactionsPerTarget[added.first->second].second.emplace_back(reaction.reaction_name_);
			}
		}
		for (const auto & target : reactionsPerTarget) {
			auto row = panelRow;
			row["target_name"] = nameOf(pmoObj.target_info_, target.first, &TargetInfo::target_name_);
			row["reaction_name"] = njh::conToStr(target.second, ",");
			rows.emplace_back(row);
		}
	}
	return rowsToTable(rows, {"panel_name", "target_name", "reaction_name"});
}

table targetTable(const PortableMicrohaplotypeObject & pmoObj) {
	std::vector<TableRow> rows;
	for (const auto & target : pmoObj.target_info_) {
		TableRow row;
		addFields(row, target.to_json());
		auto addPrimer = [&row](const PrimerInfo & primer, const std::string & prefix) {
			row[prefix + "seq"] = primer.seq_;
			if (primer.location_.has_value()) {
				addFields(row, primer.location_->to_json(), prefix);
			}
		};
		addPrimer(target.forward_primer_, "forward_primer_");
		addPrimer(target.reverse_primer_, "reverse_primer_");
		if (target.insert_location_.has_value()) {
			addFields(row, target.insert_location_->to_json(), "insert_");
		}
		rows.emplace_back(row);
	}
	return rowsToTable(rows, {"target_name", "forward_primer_seq", "reverse_primer_seq"});
}

table bioinformaticsMethodsTable(const std::vector<BioinformaticsMethodInfo> & methodInfos) {
	std::vector<TableRow> rows;
	for (const auto infoPos : iter::range(methodInfos.size())) {
		TableRow infoRow;
		addFields(infoRow, methodInfos[infoPos].to_json(), "", {"methods"});
		infoRow["bioinformatics_methods_id"] = estd::to_string(infoPos);
		for (const auto methodPos : iter::range(methodInfos[infoPos].methods_.size())) {
			auto row = infoRow;
			row["method_id"] = estd::to_string(methodPos);
			addFields(row, methodInfos[infoPos].methods_[methodPos].to_json());
			rows.emplace_back(row);
		}
	}
	return rowsToTable(rows, {"bioinformatics_methods_id", "method_id", "program", "program_version"});
}

table headerTable(const PmoHeader & header) {
	TableRow row;
	addFields(row, header.to_json());
	if (header.generation_method_.has_value()) {
		addFields(row, header.generation_method_->to_json(), "generation_method.");
	}
	return rowsToTable({row}, {"pmo_version"});
}

struct SectionTableMaker {
	std::string name_;
	std::function<bool(const PortableMicrohaplotypeObject &)> has_;
	std::function<table(const PortableMicrohaplotypeObject &)> make_;
};

const std::vector<SectionTableMaker> & sectionTableMakers() {
	auto always = [](const PortableMicrohaplotypeObject &) {return true;};
	static const std::vector<SectionTableMaker> makers{
		{"pmo_header", always, [](const auto & pmoObj) {return headerTable(pmoObj.pmo_header_);}},
		{"specimen_info", always, specimenTable},
		{"specimen_travel_info", [](const auto & pmoObj) {
			return std::any_of(pmoObj.specimen_info_.begin(), pmoObj.specimen_info_.end(), [](const SpecimenInfo & specimen) {
				return specimen.travel_out_six_month_.has_value() && !specimen.travel_out_six_month_->empty();});
		}, specimenTravelTable},
		{"library_sample_info", always, librarySampleTable},
		{"panel_info", always, panelTable},
		{"target_info", always, targetTable},
		{"targeted_genomes", [](const auto & pmoObj) {return pmoObj.targeted_genomes_.has_value();},
			[](const auto & pmoObj) {return simpleSectionTable(pmoObj.targeted_genomes_.value(), {"genome_id", "name", "genome_version", "taxon_id", "url"}, "genome_id");}},
		{"project_info", [](const auto & pmoObj) {return pmoObj.project_info_.has_value();},
			[](const auto & pmoObj) {return simpleSectionTable(pmoObj.project_info_.value(), {"project_name"});}},
		{"sequencing_info", [](const auto & pmoObj) {return pmoObj.sequencing_info_.has_value();},
			[](const auto & pmoObj) {return simpleSectionTable(pmoObj.sequencing_info_.value(), {"sequencing_info_name"});}},
		{"bioinformatics_run_info", [](const auto & pmoObj) {return pmoObj.bioinformatics_run_info_.has_value();},
			[](const auto & pmoObj) {return simpleSectionTable(pmoObj.bioinformatics_run_info_.value(), {"run_id", "bioinformatics_run_name", "bioinformatics_methods_id"}, "run_id");}},
		{"bioinformatics_methods_info", [](const auto & pmoObj) {return pmoObj.bioinformatics_methods_info_.has_value();},
			[](const auto & pmoObj) {return bioinformaticsMethodsTable(pmoObj.bioinformatics_methods_info_.value());}}
	};
	return makers;
}

const SectionTableMaker & sectionTableMaker(const std::string & section) {
	for (const auto & maker : sectionTableMakers()) {
		if (maker.name_ == section) {
			return maker;
		}
	}
	throwTableError("no table for section " + section + ", options are " + njh::conToStr(pmoTableSections(), ","));
}

//the value of a field of a detected haplotype, looked up directly since there can be millions of them
std::string mhapFieldText(const MicrohaplotypeForTarget & mhap, const std::string & field) {
	if ("reads" == field) {
		return estd::to_string(mhap.reads_);
	}
	if ("mhap_id" == field) {
		return estd::to_string(mhap.mhap_id_);
	}
	if ("umis" == field) {
		return mhap.umis_.has_value() ? estd::to_string(mhap.umis_.value()) : "NA";
	}
	auto search = mhap.extras_.find(field);
	return mhap.extras_.end() == search ? "NA" : pmoFieldText(search->second);
}

bool mhapHasField(const MicrohaplotypeForTarget & mhap, const std::string & field) {
	return "reads" == field || "mhap_id" == field || ("umis" == field && mhap.umis_.has_value()) || njh::in(field, mhap.extras_);
}

//the fields as the end of a row for every entry, errors on fields that none of the entries have
template<typename T>
std::vector<std::string> fieldCells(const std::vector<T> & entries, const VecStr & fields, std::set<std::string> & missing) {
	std::vector<std::string> ret(entries.size());
	if (fields.empty()) {
		return ret;
	}
	for (const auto pos : iter::range(entries.size())) {
		const auto entry = entries[pos].to_json();
		for (const auto & field : fields) {
			auto search = entry.find(field);
			if (entry.end() != search) {
				missing.erase(field);
			}
			ret[pos] += "\t" + (entry.end() == search ? std::string("NA") : pmoFieldText(*search));
		}
	}
	return ret;
}

void throwIfMissing(const std::set<std::string> & missing, const std::string & section) {
	if (!missing.empty()) {
		throwTableError("nothing in " + section + " has these fields: " + njh::conToStr(missing, ","));
	}
}
}  // namespace

std::string pmoFieldText(const nlohmann::json & value) {
	std::string ret;
	if (value.is_null()) {
		ret = "NA";
	} else if (value.is_string()) {
		ret = value.get<std::string>();
	} else if (value.is_array() && isSimpleOrList(value)) {
		for (const auto & element : value) {
			ret += (ret.empty() ? "" : ",") + pmoFieldText(element);
		}
	} else {
		ret = value.dump();
	}
	if (ret.empty()) {
		return "NA";
	}
	for (auto & letter : ret) {
		if ('\t' == letter || '\n' == letter || '\r' == letter) {
			letter = ' ';
		}
	}
	return ret;
}

table countTargetsPerLibrarySample(const PortableMicrohaplotypeObject & pmoObj, double minReads) {
	table ret(VecStr{"bioinformatics_run_id", "library_sample_name", "target_number"});
	for (const auto runPos : iter::range(pmoObj.detected_microhaplotypes_.size())) {
		const auto run = runKey(pmoObj, runPos);
		for (const auto & sample : pmoObj.detected_microhaplotypes_[runPos].library_samples_) {
			const auto targetCount = std::count_if(sample.target_results_.begin(), sample.target_results_.end(), [&minReads](const DetectedMicrohaplotypesForTarget & results) {
				return readsOf(results) >= minReads;
			});
			ret.addRow(run.second, pmoObj.library_sample_info_.at(sample.library_sample_id_).library_sample_name_, targetCount);
		}
	}
	return ret;
}

table countLibrarySamplesPerTarget(const PortableMicrohaplotypeObject & pmoObj, double minReads, bool collapseAcrossRuns) {
	std::map<RunKey, std::map<std::string, uint32_t>> counts;
	for (const auto runPos : iter::range(pmoObj.detected_microhaplotypes_.size())) {
		auto & runCounts = counts[collapseAcrossRuns ? RunKey{0, ""} : runKey(pmoObj, runPos)];
		for (const auto & sample : pmoObj.detected_microhaplotypes_[runPos].library_samples_) {
			for (const auto & results : sample.target_results_) {
				if (readsOf(results) >= minReads) {
					++runCounts[targetNameOfResults(pmoObj, results)];
				}
			}
		}
	}
	table ret(collapseAcrossRuns ? VecStr{"target_name", "sample_count"} : VecStr{"bioinformatics_run_id", "target_name", "sample_count"});
	for (const auto & run : counts) {
		for (const auto & target : run.second) {
			if (collapseAcrossRuns) {
				ret.addRow(target.first, target.second);
			} else {
				ret.addRow(run.first.second, target.first, target.second);
			}
		}
	}
	return ret;
}

table countTargetsPerPanel(const PortableMicrohaplotypeObject & pmoObj) {
	table ret(VecStr{"panel_name", "panel_target_count"});
	for (const auto & panel : pmoObj.panel_info_) {
		std::set<uint32_t> targets;
		for (const auto & reaction : panel.reactions_) {
			targets.insert(reaction.panel_targets_.begin(), reaction.panel_targets_.end());
		}
		ret.addRow(panel.panel_name_, targets.size());
	}
	return ret;
}

table countSpecimenMetaFields(const PortableMicrohaplotypeObject & pmoObj) {
	std::map<std::string, uint32_t> counts;
	for (const auto & specimen : pmoObj.specimen_info_) {
		const auto specimenJson = specimen.to_json();
		for (const auto & field : specimenJson.items()) {
			++counts[field.key()];
		}
	}
	table ret(VecStr{"field", "present_in_specimens_count", "total_specimen_count"});
	for (const auto & count : counts) {
		ret.addRow(count.first, count.second, pmoObj.specimen_info_.size());
	}
	return ret;
}

table countSpecimenMetaValues(const PortableMicrohaplotypeObject & pmoObj, const VecStr & fields) {
	std::map<VecStr, uint32_t> counts;
	for (const auto & specimen : pmoObj.specimen_info_) {
		const auto specimenJson = specimen.to_json();
		VecStr values;
		for (const auto & field : fields) {
			values.emplace_back(specimenJson.contains(field) ? pmoFieldText(specimenJson[field]) : "NA");
		}
		++counts[values];
	}
	auto columns = fields;
	addOtherVec(columns, VecStr{"specimens_count", "specimens_freq", "total_specimen_count"});
	table ret(columns);
	for (const auto & count : counts) {
		auto row = count.first;
		row.emplace_back(estd::to_string(count.second));
		row.emplace_back(numberText(count.second / static_cast<double>(pmoObj.specimen_info_.size())));
		row.emplace_back(estd::to_string(pmoObj.specimen_info_.size()));
		ret.addRow(row);
	}
	return ret;
}

table librarySamplesPerSpecimen(const PortableMicrohaplotypeObject & pmoObj) {
	std::map<uint32_t, VecStr> libraries;
	for (const auto & library : pmoObj.library_sample_info_) {
		libraries[library.specimen_id_].emplace_back(library.library_sample_name_);
	}
	table ret(VecStr{"specimen_name", "library_sample_name", "library_sample_count"});
	for (const auto & specimen : libraries) {
		for (const auto & library : specimen.second) {
			ret.addRow(pmoObj.specimen_info_.at(specimen.first).specimen_name_, library, specimen.second.size());
		}
	}
	return ret;
}

table alleleFrequencies(const PortableMicrohaplotypeObject & pmoObj) {
	std::map<RunKey, std::map<std::string, std::map<uint32_t, uint32_t>>> counts;
	for (const auto runPos : iter::range(pmoObj.detected_microhaplotypes_.size())) {
		auto & runCounts = counts[runKey(pmoObj, runPos)];
		for (const auto & sample : pmoObj.detected_microhaplotypes_[runPos].library_samples_) {
			for (const auto & results : sample.target_results_) {
				auto & targetCounts = runCounts[targetNameOfResults(pmoObj, results)];
				for (const auto & mhap : results.mhaps_) {
					++targetCounts[mhap.mhap_id_];
				}
			}
		}
	}
	table ret(VecStr{"bioinformatics_run_id", "target_name", "mhap_id", "count", "freq", "total_haps_per_target"});
	for (const auto & run : counts) {
		for (const auto & target : run.second) {
			uint32_t total = 0;
			for (const auto & mhap : target.second) {
				total += mhap.second;
			}
			for (const auto & mhap : target.second) {
				ret.addRow(run.first.second, target.first, mhap.first, mhap.second, numberText(mhap.second / static_cast<double>(total)), total);
			}
		}
	}
	return ret;
}

table panelInserts(const PortableMicrohaplotypeObject & pmoObj) {
	std::vector<std::pair<std::tuple<std::string, uint32_t, uint32_t>, VecStr>> inserts;
	std::set<std::string> withoutInsert;
	for (const auto & panel : pmoObj.panel_info_) {
		for (const auto & reaction : panel.reactions_) {
			for (const auto targetId : reaction.panel_targets_) {
				const auto & target = pmoObj.target_info_.at(targetId);
				if (!target.insert_location_.has_value()) {
					withoutInsert.emplace(target.target_name_);
					continue;
				}
				const auto & insert = target.insert_location_.value();
				if (!pmoObj.targeted_genomes_.has_value() || insert.genome_id_ >= pmoObj.targeted_genomes_->size()) {
					throwTableError(njh::pasteAsStr("the insert_location of ", target.target_name_, " is in genome ", insert.genome_id_, " but that's not in targeted_genomes"));
				}
				const auto & genome = pmoObj.targeted_genomes_->at(insert.genome_id_);
				inserts.emplace_back(std::make_tuple(insert.chrom_, insert.start_, insert.end_),
						toVecStr(insert.chrom_, insert.start_, insert.end_, target.target_name_, insert.end_ - insert.start_, insert.strand_.value_or("+"),
								njh::pasteAsStr("[genome_name_version=", genome.name_, "_", genome.genome_version_, ";panel=", panel.panel_name_, ";reaction=", reaction.reaction_name_, ";]"),
								insert.ref_seq_.value_or("")));
			}
		}
	}
	if (!withoutInsert.empty()) {
		throwTableError(njh::pasteAsStr(withoutInsert.size(), " targets don't have an insert_location: ", njh::conToStr(withoutInsert, ",")));
	}
	std::stable_sort(inserts.begin(), inserts.end(), [](const auto & a, const auto & b) {return a.first < b.first;});
	table ret(VecStr{"#chrom", "start", "end", "target_id", "length", "strand", "extra_info", "ref_seq"});
	for (const auto & insert : inserts) {
		ret.addRow(insert.second);
	}
	return ret;
}

const VecStr & pmoTableSections() {
	static const VecStr sections = [] {
		VecStr ret;
		for (const auto & maker : sectionTableMakers()) {
			ret.emplace_back(maker.name_);
		}
		return ret;
	}();
	return sections;
}

bool hasSectionTable(const PortableMicrohaplotypeObject & pmoObj, const std::string & section) {
	return sectionTableMaker(section).has_(pmoObj);
}

table sectionTable(const PortableMicrohaplotypeObject & pmoObj, const std::string & section) {
	const auto & maker = sectionTableMaker(section);
	if (!maker.has_(pmoObj)) {
		throwTableError("the PMO doesn't have " + section);
	}
	return maker.make_(pmoObj);
}

void writeAlleleTable(const PortableMicrohaplotypeObject & pmoObj, const AlleleTablePars & pars, std::ostream & out) {
	VecStr columns{pars.librarySampleCol_, pars.targetCol_, pars.seqCol_, "bioinformatics_run_name"};
	for (const auto & fields : {pars.librarySampleFields_, pars.specimenFields_, pars.mhapFields_, pars.representativeFields_}) {
		columns.insert(columns.end(), fields.begin(), fields.end());
	}
	std::set<std::string> uniqueColumns;
	for (const auto & column : columns) {
		if (!uniqueColumns.emplace(column).second) {
			throwTableError("the allele table would have the column " + column + " more than once");
		}
	}

	auto asSet = [](const VecStr & fields) {return std::set<std::string>(fields.begin(), fields.end());};
	auto missing = asSet(pars.librarySampleFields_);
	const auto libraryCells = fieldCells(pmoObj.library_sample_info_, pars.librarySampleFields_, missing);
	throwIfMissing(missing, "library_sample_info");
	missing = asSet(pars.specimenFields_);
	const auto specimenCells = fieldCells(pmoObj.specimen_info_, pars.specimenFields_, missing);
	throwIfMissing(missing, "specimen_info");
	missing = asSet(pars.representativeFields_);
	std::vector<std::vector<std::string>> representativeCells;
	for (const auto & target : pmoObj.representative_microhaplotypes_.targets_) {
		representativeCells.emplace_back(fieldCells(target.microhaplotypes_, pars.representativeFields_, missing));
	}
	throwIfMissing(missing, "representative_microhaplotypes");
	missing = asSet(pars.mhapFields_);
	for (const auto & run : pmoObj.detected_microhaplotypes_) {
		for (const auto & sample : run.library_samples_) {
			for (const auto & results : sample.target_results_) {
				for (const auto & mhap : results.mhaps_) {
					for (auto field = missing.begin(); field != missing.end();) {
						field = mhapHasField(mhap, *field) ? missing.erase(field) : std::next(field);
					}
				}
			}
		}
	}
	throwIfMissing(missing, "detected_microhaplotypes");

	out << njh::conToStr(columns, "\t") << "\n";
	for (const auto runPos : iter::range(pmoObj.detected_microhaplotypes_.size())) {
		const auto & run = pmoObj.detected_microhaplotypes_[runPos];
		const auto runName = hasRunId(run) && pmoObj.bioinformatics_run_info_.has_value()
				? pmoObj.bioinformatics_run_info_->at(run.bioinformatics_run_id_.value()).bioinformatics_run_name_
				: njh::pasteAsStr("detected_microhaplotypes_count_idx_", runPos);
		for (const auto & sample : run.library_samples_) {
			const auto & library = pmoObj.library_sample_info_.at(sample.library_sample_id_);
			for (const auto & results : sample.target_results_) {
				const auto & targetName = targetNameOfResults(pmoObj, results);
				const auto & representatives = pmoObj.representative_microhaplotypes_.targets_[results.mhaps_target_id_].microhaplotypes_;
				for (const auto & mhap : results.mhaps_) {
					out << library.library_sample_name_ << "\t" << targetName << "\t" << representatives.at(mhap.mhap_id_).seq_ << "\t" << runName
							<< libraryCells[sample.library_sample_id_] << specimenCells.at(library.specimen_id_);
					for (const auto & field : pars.mhapFields_) {
						out << "\t" << mhapFieldText(mhap, field);
					}
					out << representativeCells[results.mhaps_target_id_][mhap.mhap_id_] << "\n";
				}
			}
		}
	}
}

}  // namespace njhseq::pmo
