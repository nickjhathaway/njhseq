//
// Subsetting whole PMOs, ported from the PMOProcessor filters of pmotools-python
//

#include "pmoFilter.hpp"
#include "njhseq/objects/BioDataObject/pmo/pmoTables.hpp"

namespace njhseq::pmo {

namespace {
[[noreturn]] void throwFilterError(const std::string & what) {
	std::stringstream ss;
	ss << "njhseq::pmo::pmoFilter, error, " << what << "\n";
	throw std::runtime_error{ss.str()};
}

//the positions of the entries with these names, ascending
template<typename T, typename FUNC>
std::set<uint32_t> positionsOf(const std::vector<T> & entries, const std::set<std::string> & names, const std::string & what, FUNC getName) {
	std::set<uint32_t> ret;
	std::set<std::string> found;
	for (const auto pos : iter::range(entries.size())) {
		const auto & name = getName(entries[pos]);
		if (njh::in(name, names)) {
			ret.emplace(pos);
			found.emplace(name);
		}
	}
	VecStr missing;
	std::set_difference(names.begin(), names.end(), found.begin(), found.end(), std::back_inserter(missing));
	if (!missing.empty()) {
		throwFilterError(njh::pasteAsStr("the PMO doesn't have these ", what, ": ", njh::conToStr(missing, ",")));
	}
	return ret;
}

template<typename T, typename FUNC>
void eraseIf(std::vector<T> & entries, FUNC shouldErase) {
	entries.erase(std::remove_if(entries.begin(), entries.end(), shouldErase), entries.end());
}

//keep just the entries at these positions, returns the new position of each old position
template<typename T>
std::unordered_map<uint32_t, uint32_t> keepPositions(std::vector<T> & entries, const std::set<uint32_t> & positions) {
	std::unordered_map<uint32_t, uint32_t> newPositions;
	std::vector<T> kept;
	kept.reserve(positions.size());
	for (const auto pos : positions) {
		newPositions.emplace(pos, kept.size());
		kept.emplace_back(std::move(entries.at(pos)));
	}
	entries = std::move(kept);
	return newPositions;
}

//keep the entries whose id has a new id and update it
template<typename T>
void remapIds(std::vector<T> & entries, uint32_t T::*id, const std::unordered_map<uint32_t, uint32_t> & newIds) {
	std::vector<T> kept;
	for (auto & entry : entries) {
		auto search = newIds.find(entry.*id);
		if (newIds.end() != search) {
			entry.*id = search->second;
			kept.emplace_back(std::move(entry));
		}
	}
	entries = std::move(kept);
}

PortableMicrohaplotypeObject keepSamples(PortableMicrohaplotypeObject pmoObj, const std::set<uint32_t> & librarySampleIds, const std::set<uint32_t> & specimenIds) {
	const auto newSpecimenIds = keepPositions(pmoObj.specimen_info_, specimenIds);
	const auto newLibraryIds = keepPositions(pmoObj.library_sample_info_, librarySampleIds);
	for (auto & library : pmoObj.library_sample_info_) {
		library.specimen_id_ = newSpecimenIds.at(library.specimen_id_);
	}
	for (auto & run : pmoObj.detected_microhaplotypes_) {
		remapIds(run.library_samples_, &DetectedMicrohaplotypesForSample::library_sample_id_, newLibraryIds);
	}
	if (pmoObj.read_counts_by_stage_.has_value()) {
		for (auto & run : pmoObj.read_counts_by_stage_.value()) {
			remapIds(run.read_counts_by_library_sample_by_stage_, &ReadCountsByStageForLibrarySample::library_sample_id_, newLibraryIds);
		}
	}
	pmoObj.validate();
	return pmoObj;
}
}  // namespace

PortableMicrohaplotypeObject filterPmoByLibrarySampleNames(PortableMicrohaplotypeObject pmoObj, const std::set<std::string> & librarySampleNames) {
	const auto librarySampleIds = positionsOf(pmoObj.library_sample_info_, librarySampleNames, "library samples",
			[](const LibrarySampleInfo & library) -> const std::string & {return library.library_sample_name_;});
	std::set<uint32_t> specimenIds;
	for (const auto librarySampleId : librarySampleIds) {
		specimenIds.emplace(pmoObj.library_sample_info_[librarySampleId].specimen_id_);
	}
	return keepSamples(std::move(pmoObj), librarySampleIds, specimenIds);
}

PortableMicrohaplotypeObject filterPmoBySpecimenNames(PortableMicrohaplotypeObject pmoObj, const std::set<std::string> & specimenNames) {
	const auto specimenIds = positionsOf(pmoObj.specimen_info_, specimenNames, "specimens",
			[](const SpecimenInfo & specimen) -> const std::string & {return specimen.specimen_name_;});
	std::set<uint32_t> librarySampleIds;
	for (const auto librarySampleId : iter::range(pmoObj.library_sample_info_.size())) {
		if (njh::in(pmoObj.library_sample_info_[librarySampleId].specimen_id_, specimenIds)) {
			librarySampleIds.emplace(librarySampleId);
		}
	}
	return keepSamples(std::move(pmoObj), librarySampleIds, specimenIds);
}

PortableMicrohaplotypeObject filterPmoByTargetNames(PortableMicrohaplotypeObject pmoObj, const std::set<std::string> & targetNames) {
	const auto targetIds = positionsOf(pmoObj.target_info_, targetNames, "targets",
			[](const TargetInfo & target) -> const std::string & {return target.target_name_;});
	const auto newTargetIds = keepPositions(pmoObj.target_info_, targetIds);

	for (auto & panel : pmoObj.panel_info_) {
		std::vector<ReactionInfo> reactions;
		for (auto & reaction : panel.reactions_) {
			std::vector<uint32_t> panelTargets;
			for (const auto targetId : reaction.panel_targets_) {
				auto search = newTargetIds.find(targetId);
				if (newTargetIds.end() != search) {
					panelTargets.emplace_back(search->second);
				}
			}
			if (!panelTargets.empty()) {
				reaction.panel_targets_ = std::move(panelTargets);
				reactions.emplace_back(std::move(reaction));
			}
		}
		panel.reactions_ = std::move(reactions);
	}

	//detected haplotypes refer to the position in representative_microhaplotypes rather than to target_info
	auto & representatives = pmoObj.representative_microhaplotypes_.targets_;
	std::set<uint32_t> representativeIds;
	for (const auto pos : iter::range(representatives.size())) {
		if (njh::in(representatives[pos].target_id_, targetIds)) {
			representativeIds.emplace(pos);
		}
	}
	const auto newRepresentativeIds = keepPositions(representatives, representativeIds);
	for (auto & representative : representatives) {
		representative.target_id_ = newTargetIds.at(representative.target_id_);
	}
	for (auto & run : pmoObj.detected_microhaplotypes_) {
		for (auto & sample : run.library_samples_) {
			remapIds(sample.target_results_, &DetectedMicrohaplotypesForTarget::mhaps_target_id_, newRepresentativeIds);
		}
	}
	if (pmoObj.read_counts_by_stage_.has_value()) {
		for (auto & run : pmoObj.read_counts_by_stage_.value()) {
			for (auto & sample : run.read_counts_by_library_sample_by_stage_) {
				if (sample.read_counts_for_targets_.has_value()) {
					remapIds(sample.read_counts_for_targets_.value(), &ReadCountsByStageForTarget::target_id_, newTargetIds);
				}
			}
		}
	}
	pmoObj.validate();
	return pmoObj;
}

PortableMicrohaplotypeObject filterPmoByReads(PortableMicrohaplotypeObject pmoObj, double minReads) {
	for (auto & run : pmoObj.detected_microhaplotypes_) {
		for (auto & sample : run.library_samples_) {
			for (auto & target : sample.target_results_) {
				eraseIf(target.mhaps_, [&minReads](const MicrohaplotypeForTarget & mhap) {return mhap.reads_ < minReads;});
			}
			eraseIf(sample.target_results_, [](const DetectedMicrohaplotypesForTarget & target) {return target.mhaps_.empty();});
		}
		eraseIf(run.library_samples_, [](const DetectedMicrohaplotypesForSample & sample) {return sample.target_results_.empty();});
	}
	pmoObj.validate();
	return pmoObj;
}

SpecimenMetaGroups parseSpecimenMetaGroups(const std::string & input) {
	SpecimenMetaGroups ret;
	auto addField = [&ret](const std::string & group, const std::string & field, const std::string & values) {
		const auto valueToks = tokenizeString(values, ",");
		if (!ret[group].emplace(field, std::set<std::string>(valueToks.begin(), valueToks.end())).second) {
			throwFilterError("group " + group + " has the field " + field + " more than once");
		}
	};
	if (bfs::exists(input)) {
		const table groupsTab(input, "\t", true);
		groupsTab.checkForColumnsThrow(VecStr{"field", "values"}, __PRETTY_FUNCTION__);
		const bool hasGroup = njh::in(std::string("group"), groupsTab.columnNames_);
		for (const auto & row : groupsTab.content_) {
			addField(hasGroup ? row[groupsTab.getColPos("group")] : "0", row[groupsTab.getColPos("field")], row[groupsTab.getColPos("values")]);
		}
	} else {
		const auto groupToks = tokenizeString(input, ";");
		for (const auto pos : iter::range(groupToks.size())) {
			for (const auto & fieldTok : tokenizeString(groupToks[pos], ":")) {
				const auto fieldValues = tokenizeString(fieldTok, "=");
				if (2 != fieldValues.size()) {
					throwFilterError("in " + groupToks[pos] + ", " + fieldTok + " should be a field and its values separated by = (and there is no file named " + input + ")");
				}
				addField(estd::to_string(pos), fieldValues[0], fieldValues[1]);
			}
		}
	}
	if (ret.empty()) {
		throwFilterError("found no groups in " + input);
	}
	return ret;
}

SpecimenMetaFilterResults filterPmoBySpecimenMeta(PortableMicrohaplotypeObject pmoObj, const SpecimenMetaGroups & groups) {
	SpecimenMetaFilterResults ret;
	std::set<std::string> missingFields;
	for (const auto & group : groups) {
		ret.specimensPerGroup_[group.first] = 0;
		for (const auto & field : group.second) {
			missingFields.emplace(field.first);
		}
	}
	std::set<std::string> specimenNames;
	for (const auto & specimen : pmoObj.specimen_info_) {
		const auto specimenJson = specimen.to_json();
		for (const auto & field : specimenJson.items()) {
			missingFields.erase(field.key());
		}
		for (const auto & group : groups) {
			const bool inGroup = std::all_of(group.second.begin(), group.second.end(), [&specimenJson](const auto & field) {
				return specimenJson.contains(field.first) && njh::in(pmoFieldText(specimenJson[field.first]), field.second);
			});
			if (inGroup) {
				++ret.specimensPerGroup_[group.first];
				specimenNames.emplace(specimen.specimen_name_);
			}
		}
	}
	if (!missingFields.empty()) {
		throwFilterError("no specimens have these fields: " + njh::conToStr(missingFields, ","));
	}
	ret.pmo_ = filterPmoBySpecimenNames(std::move(pmoObj), specimenNames);
	return ret;
}

}  // namespace njhseq::pmo
