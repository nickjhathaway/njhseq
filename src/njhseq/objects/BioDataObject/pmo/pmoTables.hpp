#pragma once
//
// Counts and flat tables out of a PMO, ported from the PMOProcessor counts and PMOExporter of pmotools-python
//
// Missing values are NA. Where a table has a bioinformatics_run_id it's the id in the PMO, or
// detected_microhaplotypes_count_idx_<position> when the detected_microhaplotypes entry doesn't have one.
//

#include "njhseq/objects/BioDataObject/pmo/pmo.hpp"
#include "njhseq/objects/dataContainers/tables/table.hpp"

namespace njhseq::pmo {

/**@brief A PMO field as text for a table, lists of simple values are comma separated and objects are json
 *
 * @param value the value of the field
 * @return the text, tabs and new lines become spaces
 */
[[nodiscard]] std::string pmoFieldText(const nlohmann::json & value);

/**@brief Number of targets with at least this many reads for each library sample
 *
 * @return columns bioinformatics_run_id, library_sample_name, target_number
 */
[[nodiscard]] table countTargetsPerLibrarySample(const PortableMicrohaplotypeObject & pmoObj, double minReads = 0);

/**@brief Number of library samples with at least this many reads for each target, targets without any aren't in the table
 *
 * @param collapseAcrossRuns add up the counts of the bioinformatics runs
 * @return columns bioinformatics_run_id (when not collapsing), target_name, sample_count
 */
[[nodiscard]] table countLibrarySamplesPerTarget(const PortableMicrohaplotypeObject & pmoObj, double minReads = 0, bool collapseAcrossRuns = false);

/**@brief Number of different targets in each panel
 *
 * @return columns panel_name, panel_target_count
 */
[[nodiscard]] table countTargetsPerPanel(const PortableMicrohaplotypeObject & pmoObj);

/**@brief The fields specimens have and how many have them
 *
 * @return columns field, present_in_specimens_count, total_specimen_count
 */
[[nodiscard]] table countSpecimenMetaFields(const PortableMicrohaplotypeObject & pmoObj);

/**@brief Number of specimens with each combination of values of these fields
 *
 * @return the fields as columns and then specimens_count, specimens_freq, total_specimen_count
 */
[[nodiscard]] table countSpecimenMetaValues(const PortableMicrohaplotypeObject & pmoObj, const VecStr & fields);

/**@brief The library samples of each specimen
 *
 * @return columns specimen_name, library_sample_name, library_sample_count
 */
[[nodiscard]] table librarySamplesPerSpecimen(const PortableMicrohaplotypeObject & pmoObj);

/**@brief How many library samples each haplotype is in and its frequency out of all the haplotypes called for the target
 *
 * @return columns bioinformatics_run_id, target_name, mhap_id, count, freq, total_haps_per_target
 */
[[nodiscard]] table alleleFrequencies(const PortableMicrohaplotypeObject & pmoObj);

/**@brief Where each target insert of each panel is in its genome, sorted by location
 *
 * Throws if any of the targets in the panels don't have an insert_location.
 *
 * @return bed columns #chrom, start, end, target_id, length, strand, extra_info, ref_seq, ref_seq is empty if the PMO doesn't have it
 */
[[nodiscard]] table panelInserts(const PortableMicrohaplotypeObject & pmoObj);

/**@brief The sections of a PMO sectionTable can make a table of
 *
 */
[[nodiscard]] const VecStr & pmoTableSections();

/**@brief Whether a PMO has anything for the table of a section, some sections are optional
 *
 */
[[nodiscard]] bool hasSectionTable(const PortableMicrohaplotypeObject & pmoObj, const std::string & section);

/**@brief A section of a PMO as a table with a row per entry, fields with objects (e.g. parasite densities) are left out
 *
 * Ids are replaced by the names of what they refer to where that's in the PMO. panel_info has a row per target,
 * bioinformatics_methods_info a row per method, and specimen_travel_info a row per trip.
 *
 * @param section one of pmoTableSections(), throws if the PMO doesn't have it
 * @return the table
 */
[[nodiscard]] table sectionTable(const PortableMicrohaplotypeObject & pmoObj, const std::string & section);

/**@brief Columns for writeAlleleTable, fields that nothing in the PMO has are an error
 *
 */
struct AlleleTablePars {
	std::string librarySampleCol_{"library_sample_name"};
	std::string targetCol_{"target_name"};
	std::string seqCol_{"seq"};
	VecStr librarySampleFields_; /**< fields of library_sample_info to add*/
	VecStr specimenFields_; /**< fields of specimen_info to add*/
	VecStr mhapFields_; /**< fields of the detected haplotype to add, e.g. reads, umis, mhap_id*/
	VecStr representativeFields_; /**< fields of the representative haplotype to add, e.g. microhaplotype_name*/
};

/**@brief Write a tab delimited row for every detected haplotype of every library sample, for tools like dcifer and moire
 *
 * Written as it goes since this can have many more rows than fit in a table.
 */
void writeAlleleTable(const PortableMicrohaplotypeObject & pmoObj, const AlleleTablePars & pars, std::ostream & out);

}  // namespace njhseq::pmo
