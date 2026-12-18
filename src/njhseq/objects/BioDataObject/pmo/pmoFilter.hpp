#pragma once
//
// Subsetting whole PMOs, ported from the PMOProcessor filters of pmotools-python
//
// Every filter takes the PMO by value (move it in when the original isn't needed) and returns a validated PMO
// with all the ids updated. Entries keep the order they had in the input.
//

#include "njhseq/objects/BioDataObject/pmo/pmo.hpp"
#include "njhseq/objects/dataContainers/tables/table.hpp"

namespace njhseq::pmo {

/**@brief Keep select library samples and the specimens they're from, targets, panels and haplotypes stay as they are
 *
 * @param pmoObj the PMO to filter
 * @param librarySampleNames the names to keep, throws if any aren't in the PMO
 * @return the filtered PMO
 */
[[nodiscard]] PortableMicrohaplotypeObject filterPmoByLibrarySampleNames(PortableMicrohaplotypeObject pmoObj, const std::set<std::string> & librarySampleNames);

/**@brief Keep select specimens and all of their library samples, specimens without library samples are kept too
 *
 * @param pmoObj the PMO to filter
 * @param specimenNames the names to keep, throws if any aren't in the PMO
 * @return the filtered PMO
 */
[[nodiscard]] PortableMicrohaplotypeObject filterPmoBySpecimenNames(PortableMicrohaplotypeObject pmoObj, const std::set<std::string> & specimenNames);

/**@brief Keep select targets, all specimens, library samples and panels are kept, reactions left without targets are dropped
 *
 * @param pmoObj the PMO to filter
 * @param targetNames the names to keep, throws if any aren't in the PMO
 * @return the filtered PMO
 */
[[nodiscard]] PortableMicrohaplotypeObject filterPmoByTargetNames(PortableMicrohaplotypeObject pmoObj, const std::set<std::string> & targetNames);

/**@brief Keep detected haplotypes with at least this many reads
 *
 * Targets, and then library samples, left without haplotypes are dropped from detected_microhaplotypes but stay in
 * library_sample_info. representative_microhaplotypes and read_counts_by_stage aren't changed.
 *
 * @param pmoObj the PMO to filter
 * @param minReads the minimum reads, inclusive
 * @return the filtered PMO
 */
[[nodiscard]] PortableMicrohaplotypeObject filterPmoByReads(PortableMicrohaplotypeObject pmoObj, double minReads);

/**@brief Groups of specimens by their meta, a specimen is in a group if it has one of the values for every field of the group
 *
 * keyed by group name and then field
 */
using SpecimenMetaGroups = std::map<std::string, std::map<std::string, std::set<std::string>>>;

/**@brief Read groups from a table or from the command line
 *
 * @param input a tab delimited file with the columns field, values (comma separated) and optionally group,
 * or field1=value1,value2:field2=value1;field1=value3 with groups separated by ; and named by their position
 * @return the groups
 */
[[nodiscard]] SpecimenMetaGroups parseSpecimenMetaGroups(const std::string & input);

/**@brief A filtered PMO and how many specimens were in each group
 *
 */
struct SpecimenMetaFilterResults {
	PortableMicrohaplotypeObject pmo_;
	std::map<std::string, uint32_t> specimensPerGroup_;
};

/**@brief Keep the specimens in any of the groups, see filterPmoBySpecimenNames
 *
 * @param pmoObj the PMO to filter
 * @param groups the groups, throws if a field isn't in any specimen
 * @return the filtered PMO and the specimens per group
 */
[[nodiscard]] SpecimenMetaFilterResults filterPmoBySpecimenMeta(PortableMicrohaplotypeObject pmoObj, const SpecimenMetaGroups & groups);

}  // namespace njhseq::pmo
