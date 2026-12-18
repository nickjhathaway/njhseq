//
// Merging PMOs, from ones with only the required sections to ones with every optional section
//

#include "pmoMerge.hpp"

namespace njhseq::pmo {

namespace {
constexpr uint32_t NA_ID = std::numeric_limits<uint32_t>::max();

[[noreturn]] void throwConflict(const std::string & what) {
	std::stringstream ss;
	ss << "njhseq::pmo::PmoMerger, error, " << what << "\n";
	throw std::runtime_error{ss.str()};
}

bool isNa(const nlohmann::json & value) {
	return value.is_null() || (value.is_string() && njh::in(value.get<std::string>(), PMO_NA_STRINGS()));
}

//add the fields of other to base, NA is the same as missing, conflict is called for the same field with different values and base is kept
template<typename FUNC>
void mergeInto(nlohmann::json & base, const nlohmann::json & other, FUNC conflict) {
	for (const auto & field : other.items()) {
		auto current = base.find(field.key());
		if (base.end() == current || isNa(*current)) {
			base[field.key()] = field.value();
		} else if (!isNa(field.value()) && *current != field.value()) {
			conflict(field.key(), *current, field.value());
		}
	}
}

//add the fields of other to base, the same field with different values is an error
nlohmann::json mergeFields(nlohmann::json base, const nlohmann::json & other, const std::string & name) {
	mergeInto(base, other, [&name](const std::string & field, const nlohmann::json & current, const nlohmann::json & value) {
		throwConflict(name + " has conflicting values for " + field + ": " + current.dump() + " and " + value.dump());
	});
	return base;
}

template<typename T>
void mergeEntry(T & current, const T & other, const std::string & name) {
	const auto currentJson = current.to_json();
	const auto otherJson = other.to_json();
	if (currentJson != otherJson) {
		current = T::from_json(mergeFields(currentJson, otherJson, name));
	}
}

using Extras = std::map<std::string, nlohmann::json>;

void mergeExtras(Extras & base, const Extras & other, const std::string & name) {
	if (!other.empty()) {
		base = mergeFields(nlohmann::json(base), nlohmann::json(other), name).get<Extras>();
	}
}

std::string contentOf(const std::string & entry) {
	return entry;
}

template<typename T>
std::string contentOf(const T & entry) {
	return entry.to_json().dump();
}

//add the entries of other missing from base
template<typename T>
void addMissing(std::optional<std::vector<T>> & base, const std::optional<std::vector<T>> & other) {
	if (!other.has_value()) {
		return;
	}
	if (!base.has_value()) {
		base = other;
		return;
	}
	std::set<std::string> current;
	for (const auto & entry : base.value()) {
		current.emplace(contentOf(entry));
	}
	for (const auto & entry : other.value()) {
		if (current.emplace(contentOf(entry)).second) {
			base->emplace_back(entry);
		}
	}
}

//an optional section that's in the PMO being added is in the merged PMO even if it's empty
template<typename T>
std::vector<T> & ensureSection(std::optional<std::vector<T>> & section) {
	if (!section.has_value()) {
		section = std::vector<T>{};
	}
	return section.value();
}

template<typename T>
uint32_t sectionSize(const std::optional<std::vector<T>> & section) {
	return section.has_value() ? section->size() : 0;
}

bool hasId(const std::optional<uint32_t> & id) {
	return id.has_value() && NA_ID != id.value();
}

//collects the ids without an entry
class IdChecker {
public:
	void check(const uint32_t id, const size_t count, const std::string_view from, const std::string_view entry, const std::string_view section) {
		if (id >= count) {
			problems_.emplace_back(njh::pasteAsStr(from, " refers to ", entry, " ", NA_ID == id ? std::string("NA") : estd::to_string(id), " but there are only ", count, " ", section));
		}
	}
	void checkOptional(const std::optional<uint32_t> & id, const size_t count, const std::string_view from, const std::string_view entry, const std::string_view section) {
		if (hasId(id)) {
			check(id.value(), count, from, entry, section);
		}
	}
	VecStr problems_;
};

//whether a section has results both with and without a run
template<typename T>
bool mixesRunIds(const std::vector<T> & results) {
	const auto withRun = std::count_if(results.begin(), results.end(), [](const T & run) {
		return hasId(run.bioinformatics_run_id_);
	});
	return withRun > 0 && static_cast<size_t>(withRun) < results.size();
}

std::string labelFor(const std::string & what, const std::string & name) {
	return what + " " + name;
}
}  // namespace

VecStr findPmoIdProblems(const PortableMicrohaplotypeObject & pmoObj) {
	IdChecker checker;
	const auto genomeCount = sectionSize(pmoObj.targeted_genomes_);
	const auto projectCount = sectionSize(pmoObj.project_info_);
	const auto sequencingCount = sectionSize(pmoObj.sequencing_info_);
	const auto methodsCount = sectionSize(pmoObj.bioinformatics_methods_info_);
	const auto runCount = sectionSize(pmoObj.bioinformatics_run_info_);
	const auto targetCount = pmoObj.target_info_.size();
	const auto libraryCount = pmoObj.library_sample_info_.size();
	const auto & representatives = pmoObj.representative_microhaplotypes_.targets_;

	//the description is only built when there's a problem, there can be a location for every variant of every haplotype
	auto checkLocation = [&checker, &genomeCount](const GenomicLocation & loc, const std::string & from, const char * field) {
		if (loc.genome_id_ >= genomeCount) {
			checker.check(loc.genome_id_, genomeCount, from + " " + field, "genome", "targeted_genomes");
		}
	};
	for (const auto & target : pmoObj.target_info_) {
		const auto from = labelFor("target", target.target_name_);
		if (target.insert_location_.has_value()) {
			checkLocation(target.insert_location_.value(), from, "insert_location");
		}
		if (target.forward_primer_.location_.has_value()) {
			checkLocation(target.forward_primer_.location_.value(), from, "forward_primer location");
		}
		if (target.reverse_primer_.location_.has_value()) {
			checkLocation(target.reverse_primer_.location_.value(), from, "reverse_primer location");
		}
		if (target.markers_of_interest_.has_value()) {
			for (const auto & marker : target.markers_of_interest_.value()) {
				checkLocation(marker.marker_location_, from, "marker_location");
			}
		}
	}
	for (const auto & panel : pmoObj.panel_info_) {
		for (const auto & reaction : panel.reactions_) {
			for (const auto & target : reaction.panel_targets_) {
				checker.check(target, targetCount, "panel " + panel.panel_name_ + " reaction " + reaction.reaction_name_, "target", "target_info");
			}
		}
	}
	for (const auto & specimen : pmoObj.specimen_info_) {
		checker.checkOptional(specimen.project_id_, projectCount, labelFor("specimen", specimen.specimen_name_), "project", "project_info");
	}
	for (const auto & library : pmoObj.library_sample_info_) {
		const auto from = labelFor("library sample", library.library_sample_name_);
		checker.check(library.specimen_id_, pmoObj.specimen_info_.size(), from, "specimen", "specimen_info");
		checker.check(library.panel_id_, pmoObj.panel_info_.size(), from, "panel", "panel_info");
		checker.checkOptional(library.sequencing_info_id_, sequencingCount, from, "sequencing info", "sequencing_info");
	}
	if (pmoObj.bioinformatics_run_info_.has_value()) {
		for (const auto & run : pmoObj.bioinformatics_run_info_.value()) {
			checker.check(run.bioinformatics_methods_id_, methodsCount, labelFor("bioinformatics run", run.bioinformatics_run_name_), "bioinformatics methods", "bioinformatics_methods_info");
		}
	}
	for (const auto & target : representatives) {
		const auto from = target.target_id_ < targetCount
				? labelFor("representative_microhaplotypes of target", pmoObj.target_info_[target.target_id_].target_name_)
				: std::string("representative_microhaplotypes");
		checker.check(target.target_id_, targetCount, from, "target", "target_info");
		if (target.mhap_location_.has_value()) {
			checkLocation(target.mhap_location_.value(), from, "mhap_location");
		}
		for (const auto & mhap : target.microhaplotypes_) {
			if (mhap.pseudocigar_.has_value()) {
				checkLocation(mhap.pseudocigar_->ref_loc_, from, "pseudocigar ref_loc");
			}
			if (mhap.associated_seq_variants_.has_value()) {
				for (const auto & variant : mhap.associated_seq_variants_.value()) {
					checkLocation(variant, from, "associated_seq_variants");
				}
			}
			if (mhap.associated_protein_variants_.has_value()) {
				for (const auto & variant : mhap.associated_protein_variants_.value()) {
					checkLocation(variant.protein_location_, from, "protein_location");
					if (variant.codon_genomic_location_.has_value()) {
						checkLocation(variant.codon_genomic_location_.value(), from, "codon_genomic_location");
					}
				}
			}
		}
	}
	for (const auto & run : pmoObj.detected_microhaplotypes_) {
		checker.checkOptional(run.bioinformatics_run_id_, runCount, "detected_microhaplotypes", "bioinformatics run", "bioinformatics_run_info");
		for (const auto & sample : run.library_samples_) {
			checker.check(sample.library_sample_id_, libraryCount, "detected_microhaplotypes", "library sample", "library_sample_info");
			for (const auto & results : sample.target_results_) {
				checker.check(results.mhaps_target_id_, representatives.size(), "detected_microhaplotypes", "target", "representative_microhaplotypes");
				if (results.mhaps_target_id_ < representatives.size()) {
					for (const auto & mhap : results.mhaps_) {
						checker.check(mhap.mhap_id_, representatives[results.mhaps_target_id_].microhaplotypes_.size(), "detected_microhaplotypes", "haplotype",
								"microhaplotypes for the target");
					}
				}
			}
		}
	}
	if (pmoObj.read_counts_by_stage_.has_value()) {
		for (const auto & counts : pmoObj.read_counts_by_stage_.value()) {
			checker.checkOptional(counts.bioinformatics_run_id_, runCount, "read_counts_by_stage", "bioinformatics run", "bioinformatics_run_info");
			for (const auto & libraryCounts : counts.read_counts_by_library_sample_by_stage_) {
				checker.check(libraryCounts.library_sample_id_, libraryCount, "read_counts_by_stage", "library sample", "library_sample_info");
				if (libraryCounts.read_counts_for_targets_.has_value()) {
					for (const auto & targetCounts : libraryCounts.read_counts_for_targets_.value()) {
						checker.check(targetCounts.target_id_, targetCount, "read_counts_by_stage", "target", "target_info");
					}
				}
			}
		}
	}
	return checker.problems_;
}

void PmoMerger::IdMaps::mapGenome(GenomicLocation & loc) const {
	loc.genome_id_ = genomes_.at(loc.genome_id_);
}

void PmoMerger::IdMaps::mapGenome(std::optional<GenomicLocation> & loc) const {
	if (loc.has_value()) {
		mapGenome(loc.value());
	}
}

std::optional<uint32_t> PmoMerger::IdMaps::runFor(const std::optional<uint32_t> & runId) const {
	if (hasId(runId)) {
		return runs_.at(runId.value());
	}
	return runForMissing_;
}

template<typename T>
PmoMerger::RunResults<T> & PmoMerger::ResultsByRun<T>::get(const std::optional<uint32_t> & runId) {
	auto search = posByRunId_.find(runId);
	if (posByRunId_.end() == search) {
		search = posByRunId_.emplace(runId, runs_.size()).first;
		runs_.emplace_back();
		runs_.back().results_.bioinformatics_run_id_ = runId;
	}
	return runs_[search->second];
}

template<typename T>
void PmoMerger::fillMissing(T & current, const T & other, const std::string & what, const std::string & name) {
	auto currentJson = current.to_json();
	const auto otherJson = other.to_json();
	if (currentJson == otherJson) {
		return;
	}
	mergeInto(currentJson, otherJson, [this, &what, &name](const std::string & field, const nlohmann::json &, const nlohmann::json &) {
		differences_[what + " " + field + " differs between PMOs, the first one was kept"].emplace(name);
	});
	current = T::from_json(currentJson);
}

std::string PmoMerger::runName(const std::optional<uint32_t> & runId) const {
	return runId.has_value() ? " in bioinformatics run " + merged_.bioinformatics_run_info_->at(runId.value()).bioinformatics_run_name_ : std::string("");
}

PmoMerger::PmoMerger(const PmoGenerationMethod & generationMethod) {
	auto today = njh::getCurrentDate();
	merged_.pmo_header_.pmo_version_ = PMO_SCHEMA_VERSION;
	merged_.pmo_header_.creation_date_ = today.substr(0, today.find('_'));
	merged_.pmo_header_.generation_method_ = generationMethod;
}

void PmoMerger::addGenomes(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	if (!pmoObj.targeted_genomes_.has_value()) {
		return;
	}
	auto & genomes = ensureSection(merged_.targeted_genomes_);
	for (const auto & genome : pmoObj.targeted_genomes_.value()) {
		const auto [search, added] = genomeIds_.emplace(genome.name_ + "\t" + genome.genome_version_, genomes.size());
		if (added) {
			genomes.emplace_back(genome);
		} else {
			mergeEntry(genomes[search->second], genome, "genome " + genome.name_ + " " + genome.genome_version_);
		}
		ids.genomes_.emplace_back(search->second);
	}
}

void PmoMerger::addTargets(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	for (const auto & target : pmoObj.target_info_) {
		auto newTarget = target;
		ids.mapGenome(newTarget.insert_location_);
		ids.mapGenome(newTarget.forward_primer_.location_);
		ids.mapGenome(newTarget.reverse_primer_.location_);
		if (newTarget.markers_of_interest_.has_value()) {
			for (auto & marker : newTarget.markers_of_interest_.value()) {
				ids.mapGenome(marker.marker_location_);
			}
		}
		const auto [search, added] = targetIds_.emplace(target.target_name_, merged_.target_info_.size());
		if (added) {
			merged_.target_info_.emplace_back(newTarget);
		} else {
			auto & current = merged_.target_info_[search->second];
			if (current.forward_primer_.seq_ != target.forward_primer_.seq_ || current.reverse_primer_.seq_ != target.reverse_primer_.seq_) {
				throwConflict("target " + target.target_name_ + " has different primers in different PMOs");
			}
			//these are merged by their contents, what's left to compare as whole fields is made the same
			addMissing(current.markers_of_interest_, newTarget.markers_of_interest_);
			newTarget.markers_of_interest_ = current.markers_of_interest_;
			addMissing(current.target_attributes_, newTarget.target_attributes_);
			newTarget.target_attributes_ = current.target_attributes_;
			fillMissing(current.forward_primer_, newTarget.forward_primer_, "target forward_primer", target.target_name_);
			newTarget.forward_primer_ = current.forward_primer_;
			fillMissing(current.reverse_primer_, newTarget.reverse_primer_, "target reverse_primer", target.target_name_);
			newTarget.reverse_primer_ = current.reverse_primer_;
			fillMissing(current, newTarget, "target", target.target_name_);
		}
		ids.targets_.emplace_back(search->second);
	}
}

void PmoMerger::addPanels(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	for (const auto & panel : pmoObj.panel_info_) {
		const auto [search, added] = panelIds_.emplace(panel.panel_name_, merged_.panel_info_.size());
		if (added) {
			PanelInfo newPanel;
			newPanel.panel_name_ = panel.panel_name_;
			merged_.panel_info_.emplace_back(newPanel);
		}
		auto & currentPanel = merged_.panel_info_[search->second];
		auto panelFields = panel;
		panelFields.reactions_ = currentPanel.reactions_;
		fillMissing(currentPanel, panelFields, "panel", panel.panel_name_);
		auto & reactions = currentPanel.reactions_;
		for (const auto & reaction : panel.reactions_) {
			auto reactionSearch = std::find_if(reactions.begin(), reactions.end(), [&reaction](const ReactionInfo & current) {
				return current.reaction_name_ == reaction.reaction_name_;
			});
			if (reactions.end() == reactionSearch) {
				ReactionInfo newReaction;
				newReaction.reaction_name_ = reaction.reaction_name_;
				reactions.emplace_back(newReaction);
				reactionSearch = std::prev(reactions.end());
			}
			std::set<uint32_t> panelTargets(reactionSearch->panel_targets_.begin(), reactionSearch->panel_targets_.end());
			for (const auto & target : reaction.panel_targets_) {
				panelTargets.emplace(ids.targets_.at(target));
			}
			reactionSearch->panel_targets_ = std::vector<uint32_t>(panelTargets.begin(), panelTargets.end());
			auto reactionFields = reaction;
			reactionFields.panel_targets_ = reactionSearch->panel_targets_;
			fillMissing(*reactionSearch, reactionFields, "panel reaction", panel.panel_name_ + " " + reaction.reaction_name_);
		}
		ids.panels_.emplace_back(search->second);
	}
}

void PmoMerger::addProjects(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	if (!pmoObj.project_info_.has_value()) {
		return;
	}
	auto & projects = ensureSection(merged_.project_info_);
	for (const auto & project : pmoObj.project_info_.value()) {
		const auto [search, added] = projectIds_.emplace(project.project_name_, projects.size());
		if (added) {
			projects.emplace_back(project);
		} else {
			mergeEntry(projects[search->second], project, "project " + project.project_name_);
		}
		ids.projects_.emplace_back(search->second);
	}
}

void PmoMerger::addSequencing(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	if (!pmoObj.sequencing_info_.has_value()) {
		return;
	}
	auto & sequencing = ensureSection(merged_.sequencing_info_);
	for (const auto & info : pmoObj.sequencing_info_.value()) {
		const auto [search, added] = sequencingIdsByContent_.emplace(contentOf(info), sequencing.size());
		if (added) {
			sequencing.emplace_back(info);
			if (njh::in(info.sequencing_info_name_, sequencingNames_)) {
				differences_["sequencing_info with the same name is different between PMOs, all of them were kept as separate entries"].emplace(info.sequencing_info_name_);
			}
		}
		ids.sequencing_.emplace_back(search->second);
	}
	//after all of them, a name used more than once within a PMO isn't a difference between PMOs
	for (const auto & info : pmoObj.sequencing_info_.value()) {
		sequencingNames_.emplace(info.sequencing_info_name_);
	}
}

void PmoMerger::addSpecimens(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	for (const auto & specimen : pmoObj.specimen_info_) {
		auto newSpecimen = specimen;
		if (hasId(newSpecimen.project_id_)) {
			newSpecimen.project_id_ = ids.projects_.at(newSpecimen.project_id_.value());
		}
		const auto [search, added] = specimenIds_.emplace(specimen.specimen_name_, merged_.specimen_info_.size());
		if (added) {
			merged_.specimen_info_.emplace_back(newSpecimen);
		} else {
			auto & current = merged_.specimen_info_[search->second];
			if (hasId(current.project_id_) && hasId(newSpecimen.project_id_) && current.project_id_ != newSpecimen.project_id_) {
				throwConflict("specimen " + specimen.specimen_name_ + " is in different projects: " + merged_.project_info_->at(current.project_id_.value()).project_name_
						+ " and " + merged_.project_info_->at(newSpecimen.project_id_.value()).project_name_);
			}
			mergeEntry(current, newSpecimen, "specimen " + specimen.specimen_name_);
		}
		ids.specimens_.emplace_back(search->second);
	}
}

void PmoMerger::addLibrarySamples(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	for (const auto & library : pmoObj.library_sample_info_) {
		auto newLibrary = library;
		newLibrary.specimen_id_ = ids.specimens_.at(library.specimen_id_);
		newLibrary.panel_id_ = ids.panels_.at(library.panel_id_);
		if (hasId(newLibrary.sequencing_info_id_)) {
			newLibrary.sequencing_info_id_ = ids.sequencing_.at(newLibrary.sequencing_info_id_.value());
		}
		const auto [search, added] = libraryIds_.emplace(library.library_sample_name_, merged_.library_sample_info_.size());
		if (added) {
			merged_.library_sample_info_.emplace_back(newLibrary);
		} else {
			auto & current = merged_.library_sample_info_[search->second];
			const auto name = labelFor("library sample", library.library_sample_name_);
			//with the names rather than the ids of what's different
			if (current.specimen_id_ != newLibrary.specimen_id_) {
				throwConflict(name + " is from different specimens: " + merged_.specimen_info_[current.specimen_id_].specimen_name_ + " and "
						+ merged_.specimen_info_[newLibrary.specimen_id_].specimen_name_);
			}
			if (current.panel_id_ != newLibrary.panel_id_) {
				throwConflict(name + " is from different panels: " + merged_.panel_info_[current.panel_id_].panel_name_ + " and "
						+ merged_.panel_info_[newLibrary.panel_id_].panel_name_);
			}
			if (hasId(current.sequencing_info_id_) && hasId(newLibrary.sequencing_info_id_) && current.sequencing_info_id_ != newLibrary.sequencing_info_id_) {
				throwConflict(name + " has different sequencing_info: " + contentOf(merged_.sequencing_info_->at(current.sequencing_info_id_.value())) + " and "
						+ contentOf(merged_.sequencing_info_->at(newLibrary.sequencing_info_id_.value())));
			}
			mergeEntry(current, newLibrary, name);
		}
		ids.libraries_.emplace_back(search->second);
	}
}

void PmoMerger::addBioinformatics(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	if (pmoObj.bioinformatics_methods_info_.has_value()) {
		auto & allMethods = ensureSection(merged_.bioinformatics_methods_info_);
		for (const auto & methods : pmoObj.bioinformatics_methods_info_.value()) {
			const auto [search, added] = methodsIdsByContent_.emplace(contentOf(methods), allMethods.size());
			if (added) {
				allMethods.emplace_back(methods);
			}
			ids.methods_.emplace_back(search->second);
		}
	}
	if (pmoObj.bioinformatics_run_info_.has_value()) {
		auto & runs = ensureSection(merged_.bioinformatics_run_info_);
		for (const auto & run : pmoObj.bioinformatics_run_info_.value()) {
			auto newRun = run;
			newRun.bioinformatics_methods_id_ = ids.methods_.at(run.bioinformatics_methods_id_);
			const auto [search, added] = runIds_.emplace(run.bioinformatics_run_name_, runs.size());
			if (added) {
				runs.emplace_back(newRun);
			} else {
				auto & current = runs[search->second];
				const auto name = labelFor("bioinformatics run", run.bioinformatics_run_name_);
				//methods with the same content have the same id
				if (current.bioinformatics_methods_id_ != newRun.bioinformatics_methods_id_) {
					throwConflict(name + " has different bioinformatics_methods_info, different runs need different names");
				}
				mergeEntry(current, newRun, name);
			}
			ids.runs_.emplace_back(search->second);
		}
	}
	//in a PMO that mixes them, e.g. one that's been merged before, the results without a run aren't from its run
	const bool mixed = mixesRunIds(pmoObj.detected_microhaplotypes_)
			|| (pmoObj.read_counts_by_stage_.has_value() && mixesRunIds(pmoObj.read_counts_by_stage_.value()));
	if (1 == ids.runs_.size() && !mixed) {
		ids.runForMissing_ = ids.runs_.front();
	}
}

void PmoMerger::addRepresentatives(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids) {
	//a target gets one entry in representative_microhaplotypes, with one haplotype per sequence
	auto & allRepresentatives = merged_.representative_microhaplotypes_;
	mergeExtras(allRepresentatives.extras_, pmoObj.representative_microhaplotypes_.extras_, "representative_microhaplotypes");
	for (const auto & representatives : pmoObj.representative_microhaplotypes_.targets_) {
		const auto targetId = ids.targets_.at(representatives.target_id_);
		const auto & targetName = merged_.target_info_[targetId].target_name_;
		RepresentativeMicrohaplotypesForTarget targetFields;
		targetFields.target_id_ = targetId;
		targetFields.mhap_location_ = representatives.mhap_location_;
		targetFields.extras_ = representatives.extras_;
		ids.mapGenome(targetFields.mhap_location_);
		const auto [search, added] = repPosByTargetId_.emplace(targetId, allRepresentatives.targets_.size());
		if (added) {
			allRepresentatives.targets_.emplace_back(targetFields);
		} else {
			//without the haplotypes, they're merged below
			auto & current = allRepresentatives.targets_[search->second];
			RepresentativeMicrohaplotypesForTarget currentFields;
			currentFields.target_id_ = targetId;
			currentFields.mhap_location_ = current.mhap_location_;
			currentFields.extras_ = current.extras_;
			fillMissing(currentFields, targetFields, "representative_microhaplotypes", targetName);
			current.mhap_location_ = currentFields.mhap_location_;
			current.extras_ = currentFields.extras_;
		}
		ids.representatives_.emplace_back(search->second);
		auto & mhaps = allRepresentatives.targets_[search->second].microhaplotypes_;
		auto & known = mhapsByTargetId_[targetId];
		ids.mhaps_.emplace_back();
		for (const auto & mhap : representatives.microhaplotypes_) {
			auto newMhap = mhap;
			if (newMhap.pseudocigar_.has_value()) {
				ids.mapGenome(newMhap.pseudocigar_->ref_loc_);
			}
			if (newMhap.associated_protein_variants_.has_value()) {
				for (auto & variant : newMhap.associated_protein_variants_.value()) {
					ids.mapGenome(variant.protein_location_);
					ids.mapGenome(variant.codon_genomic_location_);
				}
			}
			if (newMhap.associated_seq_variants_.has_value()) {
				for (auto & variant : newMhap.associated_seq_variants_.value()) {
					ids.mapGenome(variant);
				}
			}
			const auto [seqSearch, newSeq] = known.idBySeq_.emplace(mhap.seq_, mhaps.size());
			const auto mhapId = seqSearch->second;
			if (newSeq) {
				//names from separate runs can be reused for different sequences, those are left unnamed
				if (newMhap.microhaplotype_name_.has_value() && !known.names_.emplace(newMhap.microhaplotype_name_.value()).second) {
					newMhap.microhaplotype_name_.reset();
					known.droppedNames_.emplace(mhapId);
				}
				mhaps.emplace_back(newMhap);
			} else {
				//the same sequence from another PMO, keep variants from both
				auto & current = mhaps[mhapId];
				addMissing(current.associated_protein_variants_, newMhap.associated_protein_variants_);
				addMissing(current.associated_seq_variants_, newMhap.associated_seq_variants_);
				addMissing(current.alt_annotations_, newMhap.alt_annotations_);
				//different names for the same sequence are expected from separate runs, the first one is used
				if (!current.microhaplotype_name_.has_value() && newMhap.microhaplotype_name_.has_value() && !njh::in(mhapId, known.droppedNames_)
						&& known.names_.emplace(newMhap.microhaplotype_name_.value()).second) {
					current.microhaplotype_name_ = newMhap.microhaplotype_name_;
				}
				if (newMhap.masking_.has_value() || newMhap.pseudocigar_.has_value() || newMhap.quality_.has_value() || !newMhap.extras_.empty()) {
					newMhap.associated_protein_variants_ = current.associated_protein_variants_;
					newMhap.associated_seq_variants_ = current.associated_seq_variants_;
					newMhap.alt_annotations_ = current.alt_annotations_;
					newMhap.microhaplotype_name_ = current.microhaplotype_name_;
					fillMissing(current, newMhap, "haplotype", targetName);
				}
			}
			ids.mhaps_.back().emplace_back(mhapId);
		}
	}
}

void PmoMerger::addDetected(const PortableMicrohaplotypeObject & pmoObj, const IdMaps & ids) {
	for (const auto & run : pmoObj.detected_microhaplotypes_) {
		const auto runId = ids.runFor(run.bioinformatics_run_id_);
		auto & current = detected_.get(runId);
		auto & samples = current.results_.library_samples_;
		mergeExtras(current.results_.extras_, run.extras_, "detected_microhaplotypes" + runName(runId));
		for (const auto & sampleResults : run.library_samples_) {
			const auto libraryId = ids.libraries_.at(sampleResults.library_sample_id_);
			const auto & libraryName = merged_.library_sample_info_[libraryId].library_sample_name_;
			const auto [search, added] = current.posByLibraryId_.emplace(libraryId, samples.size());
			if (added) {
				DetectedMicrohaplotypesForSample newSample;
				newSample.library_sample_id_ = libraryId;
				samples.emplace_back(newSample);
			}
			auto & currentSample = samples[search->second];
			mergeExtras(currentSample.extras_, sampleResults.extras_, "detected_microhaplotypes of library sample " + libraryName + runName(runId));
			for (const auto & results : sampleResults.target_results_) {
				auto newResults = results;
				newResults.mhaps_target_id_ = ids.representatives_.at(results.mhaps_target_id_);
				if (!current.targetsDoneByLibraryId_[libraryId].emplace(newResults.mhaps_target_id_).second) {
					throwConflict("library sample " + libraryName + " has results for target "
							+ merged_.target_info_[merged_.representative_microhaplotypes_.targets_[newResults.mhaps_target_id_].target_id_].target_name_ + " more than once" + runName(runId));
				}
				for (auto & mhap : newResults.mhaps_) {
					mhap.mhap_id_ = ids.mhaps_.at(results.mhaps_target_id_).at(mhap.mhap_id_);
				}
				currentSample.target_results_.emplace_back(newResults);
			}
		}
	}
}

void PmoMerger::addReadCounts(const PortableMicrohaplotypeObject & pmoObj, const IdMaps & ids) {
	if (!pmoObj.read_counts_by_stage_.has_value()) {
		return;
	}
	//filled in by finish, this keeps the section if it's empty in every PMO
	ensureSection(merged_.read_counts_by_stage_);
	for (const auto & counts : pmoObj.read_counts_by_stage_.value()) {
		const auto runId = ids.runFor(counts.bioinformatics_run_id_);
		auto & current = readCounts_.get(runId);
		auto & samples = current.results_.read_counts_by_library_sample_by_stage_;
		mergeExtras(current.results_.extras_, counts.extras_, "read_counts_by_stage" + runName(runId));
		for (const auto & libraryCounts : counts.read_counts_by_library_sample_by_stage_) {
			const auto libraryId = ids.libraries_.at(libraryCounts.library_sample_id_);
			const auto & libraryName = merged_.library_sample_info_[libraryId].library_sample_name_;
			const auto [search, added] = current.posByLibraryId_.emplace(libraryId, samples.size());
			if (added) {
				ReadCountsByStageForLibrarySample newCounts;
				newCounts.library_sample_id_ = libraryId;
				newCounts.total_raw_count_ = libraryCounts.total_raw_count_;
				samples.emplace_back(newCounts);
			}
			auto & currentCounts = samples[search->second];
			if (NA_ID == currentCounts.total_raw_count_) {
				currentCounts.total_raw_count_ = libraryCounts.total_raw_count_;
			} else if (NA_ID != libraryCounts.total_raw_count_ && currentCounts.total_raw_count_ != libraryCounts.total_raw_count_) {
				throwConflict(njh::pasteAsStr("library sample ", libraryName, " has conflicting values for total_raw_count: ", currentCounts.total_raw_count_, " and ",
						libraryCounts.total_raw_count_, runName(runId)));
			}
			mergeExtras(currentCounts.extras_, libraryCounts.extras_, "read counts of library sample " + libraryName + runName(runId));
			if (!libraryCounts.read_counts_for_targets_.has_value()) {
				continue;
			}
			auto & targets = ensureSection(currentCounts.read_counts_for_targets_);
			for (const auto & targetCounts : libraryCounts.read_counts_for_targets_.value()) {
				auto newCounts = targetCounts;
				newCounts.target_id_ = ids.targets_.at(targetCounts.target_id_);
				if (!current.targetsDoneByLibraryId_[libraryId].emplace(newCounts.target_id_).second) {
					throwConflict("library sample " + libraryName + " has read counts for target " + merged_.target_info_[newCounts.target_id_].target_name_ + " more than once" + runName(runId));
				}
				targets.emplace_back(newCounts);
			}
		}
	}
}

void PmoMerger::add(const PortableMicrohaplotypeObject & pmoObj) {
	//everything after this can rely on every id having an entry
	const auto problems = findPmoIdProblems(pmoObj);
	if (!problems.empty()) {
		const size_t maxShown = 10;
		std::string message = njh::conToStr(VecStr(problems.begin(), problems.begin() + std::min(maxShown, problems.size())), "; ");
		if (problems.size() > maxShown) {
			message += njh::pasteAsStr("; and ", problems.size() - maxShown, " more");
		}
		throwConflict("a PMO has ids without an entry: " + message);
	}
	for (const auto & section : pmoObj.extras_) {
		differences_["custom sections aren't carried over to the merged PMO"].emplace(section.first);
	}
	//sections come after the ones their ids refer to
	IdMaps ids;
	addGenomes(pmoObj, ids);
	addTargets(pmoObj, ids);
	addPanels(pmoObj, ids);
	addProjects(pmoObj, ids);
	addSequencing(pmoObj, ids);
	addSpecimens(pmoObj, ids);
	addLibrarySamples(pmoObj, ids);
	addBioinformatics(pmoObj, ids);
	addRepresentatives(pmoObj, ids);
	addDetected(pmoObj, ids);
	addReadCounts(pmoObj, ids);
}

PortableMicrohaplotypeObject PmoMerger::finish() {
	for (auto & run : detected_.runs_) {
		merged_.detected_microhaplotypes_.emplace_back(std::move(run.results_));
	}
	if (merged_.detected_microhaplotypes_.empty()) {
		merged_.detected_microhaplotypes_.emplace_back();
	}
	for (auto & run : readCounts_.runs_) {
		auto & libraryCounts = run.results_.read_counts_by_library_sample_by_stage_;
		std::sort(libraryCounts.begin(), libraryCounts.end(), [](const ReadCountsByStageForLibrarySample & a, const ReadCountsByStageForLibrarySample & b) {
			return a.library_sample_id_ < b.library_sample_id_;
		});
		merged_.read_counts_by_stage_->emplace_back(std::move(run.results_));
	}
	merged_.validate();
	return std::move(merged_);
}

VecStr PmoMerger::warnings() const {
	const size_t maxShown = 10;
	VecStr ret;
	for (const auto & difference : differences_) {
		VecStr names(difference.second.begin(), difference.second.end());
		std::string message = njh::pasteAsStr(difference.first, " (", names.size(), "): ");
		message += njh::conToStr(VecStr(names.begin(), names.begin() + std::min(maxShown, names.size())), ", ");
		if (names.size() > maxShown) {
			message += ", ...";
		}
		ret.emplace_back(message);
	}
	return ret;
}

PortableMicrohaplotypeObject mergePmos(const std::vector<PortableMicrohaplotypeObject> & pmos,
		const PmoGenerationMethod & generationMethod) {
	if (pmos.empty()) {
		throwConflict("no PMOs given to merge");
	}
	PmoMerger merger(generationMethod);
	for (const auto & pmoObj : pmos) {
		merger.add(pmoObj);
	}
	return merger.finish();
}

}  // namespace njhseq::pmo
