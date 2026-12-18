#pragma once
//
// Merging PMOs, from ones with only the required sections to ones with every optional section
//

#include "njhseq/objects/BioDataObject/pmo/pmo.hpp"
#include "njhseq/objects/dataContainers/tables/table.hpp"

namespace njhseq::pmo {

/**@brief Check that every id in a PMO refers to an entry that's in the PMO, e.g. a location's genome_id needs targeted_genomes with that genome
 *
 * This isn't part of the JSON schema, so PortableMicrohaplotypeObject::validate doesn't check it. Optional ids that are missing or NA are fine.
 *
 * @param pmoObj the PMO to check
 * @return a description of every id without an entry, empty if there are none
 */
[[nodiscard]] VecStr findPmoIdProblems(const PortableMicrohaplotypeObject & pmoObj);

/**@brief Merge PMOs one at a time so they don't all have to be in memory, entries with the same name become one and all ids are updated
 *
 * Any optional section can be in all, some or none of the PMOs, the merged PMO has every section at least one of them has.
 * This is for combining PMOs per target over the same samples as well as PMOs over different samples, projects and runs.
 * A missing field, or one that's NA, is filled in from the other PMO. When both have a value and they differ:
 *
 * - genomes (by name and version), projects, specimens, library samples and bioinformatics runs: add throws
 * - targets: add throws for different primers, the first value is kept for everything else and added to warnings
 * - panels, haplotypes (by sequence) and the location of a target's haplotypes: the first value is kept and added to warnings
 * - sequencing_info: both entries are kept, and added to warnings, as separate PMOs can use the same name for different sequencing
 *
 * bioinformatics_methods_info and sequencing_info with the same content become one. Markers of interest, target attributes, panel targets,
 * haplotype variants and alternate annotations are lists with the entries from every PMO. A haplotype name already used for another sequence
 * of the target is dropped.
 *
 * detected_microhaplotypes and read_counts_by_stage get one entry per bioinformatics run. A library sample can be in several runs, but only once per
 * target in each one. Results without a run id belong to the run of their PMO if it has exactly one and none of its sections have results both with
 * and without a run id, which is how a merged PMO has the results of PMOs without runs. All the other results without a run id stay together without one.
 *
 * Custom sections of the whole PMO aren't carried over, as they could have ids that would need updating, they're added to warnings.
 */
class PmoMerger {
public:
	/**
	 * @param generationMethod the program doing the merging
	 */
	explicit PmoMerger(const PmoGenerationMethod & generationMethod);

	/**@brief Add a PMO, throws if it has ids without an entry or if it conflicts with the PMOs already added, the merger shouldn't be used after that
	 *
	 * @param pmoObj the PMO to add
	 */
	void add(const PortableMicrohaplotypeObject & pmoObj);

	/**@brief Get the merged PMO, only warnings should be used after this
	 *
	 * @return the validated merged PMO
	 */
	[[nodiscard]] PortableMicrohaplotypeObject finish();

	/**@brief What was different between PMOs without being an error, one message per kind of difference
	 *
	 * @return the messages
	 */
	[[nodiscard]] VecStr warnings() const;

private:
	/**@brief The merged id for each id of the PMO being added
	 *
	 */
	struct IdMaps {
		std::vector<uint32_t> genomes_;
		std::vector<uint32_t> targets_;
		std::vector<uint32_t> panels_;
		std::vector<uint32_t> projects_;
		std::vector<uint32_t> sequencing_;
		std::vector<uint32_t> specimens_;
		std::vector<uint32_t> libraries_;
		std::vector<uint32_t> methods_;
		std::vector<uint32_t> runs_;
		std::vector<uint32_t> representatives_; /**< positions in representative_microhaplotypes*/
		std::vector<std::vector<uint32_t>> mhaps_; /**< per representative_microhaplotypes position*/
		std::optional<uint32_t> runForMissing_; /**< the run for results that don't have one*/

		void mapGenome(GenomicLocation & loc) const;
		void mapGenome(std::optional<GenomicLocation> & loc) const;
		/**@brief The merged run for results*/
		[[nodiscard]] std::optional<uint32_t> runFor(const std::optional<uint32_t> & runId) const;
	};
	/**@brief The haplotypes so far of a target
	 *
	 */
	struct TargetMhaps {
		std::unordered_map<std::string, uint32_t> idBySeq_;
		std::unordered_set<std::string> names_;
		std::unordered_set<uint32_t> droppedNames_; /**< ids of haplotypes whose name was already used for another sequence*/
	};
	/**@brief The results so far of one bioinformatics run, T is DetectedMicrohaplotypes or ReadCountsByStage
	 *
	 */
	template<typename T>
	struct RunResults {
		T results_;
		std::unordered_map<uint32_t, uint32_t> posByLibraryId_;
		std::unordered_map<uint32_t, std::set<uint32_t>> targetsDoneByLibraryId_;
	};
	/**@brief The results per bioinformatics run in the order the runs were first seen
	 *
	 */
	template<typename T>
	struct ResultsByRun {
		std::vector<RunResults<T>> runs_;
		std::map<std::optional<uint32_t>, uint32_t> posByRunId_;

		RunResults<T> & get(const std::optional<uint32_t> & runId);
	};

	void addGenomes(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addTargets(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addPanels(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addProjects(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addSequencing(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addSpecimens(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addLibrarySamples(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addBioinformatics(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addRepresentatives(const PortableMicrohaplotypeObject & pmoObj, IdMaps & ids);
	void addDetected(const PortableMicrohaplotypeObject & pmoObj, const IdMaps & ids);
	void addReadCounts(const PortableMicrohaplotypeObject & pmoObj, const IdMaps & ids);

	/**@brief Fill in the fields of current that only other has, the fields that differ stay as they are and are added to warnings
	 *
	 * @param current the merged entry
	 * @param other the entry to add
	 * @param what the kind of entry for the warnings
	 * @param name the name of the entry for the warnings
	 */
	template<typename T>
	void fillMissing(T & current, const T & other, const std::string & what, const std::string & name);

	[[nodiscard]] std::string runName(const std::optional<uint32_t> & runId) const;

	PortableMicrohaplotypeObject merged_;
	std::unordered_map<std::string, uint32_t> genomeIds_;
	std::unordered_map<std::string, uint32_t> targetIds_;
	std::unordered_map<std::string, uint32_t> panelIds_;
	std::unordered_map<std::string, uint32_t> projectIds_;
	std::unordered_map<std::string, uint32_t> sequencingIdsByContent_;
	std::unordered_set<std::string> sequencingNames_;
	std::unordered_map<std::string, uint32_t> specimenIds_;
	std::unordered_map<std::string, uint32_t> libraryIds_;
	std::unordered_map<std::string, uint32_t> methodsIdsByContent_;
	std::unordered_map<std::string, uint32_t> runIds_;
	std::unordered_map<uint32_t, uint32_t> repPosByTargetId_;
	std::unordered_map<uint32_t, TargetMhaps> mhapsByTargetId_;
	ResultsByRun<DetectedMicrohaplotypes> detected_;
	ResultsByRun<ReadCountsByStage> readCounts_;
	std::map<std::string, std::set<std::string>> differences_; /**< the names of the entries for each kind of difference*/
};

/**@brief The name from when only minimum PMOs could be merged, PmoMerger merges those too
 *
 */
using MinimumPmoMerger = PmoMerger;

/**@brief Merge PMOs, see PmoMerger
 *
 * @param pmos the PMOs to merge
 * @param generationMethod the program doing the merging
 * @return the validated merged PMO
 */
[[nodiscard]] PortableMicrohaplotypeObject mergePmos(const std::vector<PortableMicrohaplotypeObject> & pmos,
		const PmoGenerationMethod & generationMethod);

}  // namespace njhseq::pmo
