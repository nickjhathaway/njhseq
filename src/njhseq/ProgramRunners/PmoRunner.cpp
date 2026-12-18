//
//  PmoRunner.cpp
//
//  Programs for working with whole PMO files, add as a ring to give a program these operations
//

#include "PmoRunner.hpp"
#include "njhseq/objects/BioDataObject/pmo/pmoFilter.hpp"
#include "njhseq/objects/BioDataObject/pmo/pmoTables.hpp"
#include "njhseq/objects/BioDataObject/pmo/pmoUtils.hpp"

namespace njhseq {

PmoRunner::PmoRunner() :
		njh::progutils::ProgramRunner(
				{ addFunc("mergePMOs", mergePmos, false),
					addFunc("mergeMinimumPMOs", mergePmos, true), //the name from when only minimum PMOs could be merged
					addFunc("addSpecimenMetaToPMO", addSpecimenMetaToPmo, false),
					addFunc("addTargetGenomeInfoToPMO", addTargetGenomeInfoToPmo, false),
					addFunc("validatePMO", validatePmo, false),
					addFunc("extractPMOWithSelectSpecimenNames", extractPmoWithSelectSpecimenNames, false),
					addFunc("extractPMOWithSelectLibrarySampleNames", extractPmoWithSelectLibrarySampleNames, false),
					addFunc("extractPMOWithSelectTargets", extractPmoWithSelectTargets, false),
					addFunc("extractPMOWithSelectedMeta", extractPmoWithSelectedMeta, false),
					addFunc("extractPMOWithReadFilter", extractPmoWithReadFilter, false),
					addFunc("listPMOSpecimenMetaFields", listPmoSpecimenMetaFields, false),
					addFunc("listPMOLibrarySamplesPerSpecimen", listPmoLibrarySamplesPerSpecimen, false),
					addFunc("countPMOSpecimenMeta", countPmoSpecimenMeta, false),
					addFunc("countPMOTargetsPerLibrarySample", countPmoTargetsPerLibrarySample, false),
					addFunc("countPMOLibrarySamplesPerTarget", countPmoLibrarySamplesPerTarget, false),
					addFunc("countPMOTargetsPerPanel", countPmoTargetsPerPanel, false),
					addFunc("extractPMOAlleleTable", extractPmoAlleleTable, false),
					addFunc("extractPMOPanelInserts", extractPmoPanelInserts, false),
					addFunc("exportPMOSectionTable", exportPmoSectionTable, false),
					addFunc("exportPMOToTables", exportPmoToTables, false),
				}, "ManipulatePMO", "1") {
}

int PmoRunner::mergePmos(const njh::progutils::CmdArgs & inputCommands) {
	VecStr pmoFnps;
	bfs::path directory = "./";
	std::string contains;
	bool recursive = false;
	std::string programVersion = inputCommands.runnerVersion_;
	OutOptions outOpts(bfs::path(""), ".json.gz");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Merge PMOs into one, for example PMOs per target over the same samples or PMOs from different projects, optional sections can be in all, some or none of the PMOs. Entries with the same name become one, it's an error if their information conflicts, except that sequencing entries with the same name are kept separate and the first value is kept for target, panel and haplotype annotations, with a warning. A library sample can be in several bioinformatics runs but only once per target in each one";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmos project1_PMO.json.gz,project2_PMO.json.gz --out merged");
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --contains _PMO.json.gz --out merged");
	setUp.setOption(pmoFnps, "--pmos", "A list of PMO files to merge", false);
	setUp.setOption(contains, "--contains", "Merge the PMO files in --directory with this in their name", pmoFnps.empty());
	setUp.setOption(directory, "--directory", "Directory to search for PMO files");
	setUp.setOption(recursive, "--recursive", "Search --directory recursively");
	setUp.setOption(programVersion, "--programVersion", "Version of this program to record in the merged PMO");
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	if (pmoFnps.empty()) {
		auto files = njh::files::listAllFiles(directory, recursive, VecStr{contains});
		for (const auto & file : files) {
			if (!file.second) {
				pmoFnps.emplace_back(file.first.string());
			}
		}
		if (pmoFnps.empty()) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, found no files containing " << contains << " in " << directory << "\n";
			throw std::runtime_error{ss.str()};
		}
	}
	njh::sort(pmoFnps);
	pmo::PmoGenerationMethod generationMethod;
	generationMethod.program_name_ = njh::pasteAsStr(setUp.commands_.runnerName_, " mergePMOs");
	generationMethod.program_version_ = programVersion;
	pmo::PmoMerger merger(generationMethod);
	for (const auto & pmoFnp : pmoFnps) {
		try {
			merger.add(pmo::readPmo(pmoFnp));
		} catch (const std::exception & e) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, adding " << pmoFnp << ": " << e.what() << "\n";
			throw std::runtime_error{ss.str()};
		}
	}
	pmo::writePmo(merger.finish(), outOpts);
	for (const auto & warning : merger.warnings()) {
		std::cerr << "warning, " << warning << std::endl;
	}
	return 0;
}

int PmoRunner::addSpecimenMetaToPmo(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	bfs::path metaFnp;
	std::string sampleCol = "sample";
	OutOptions outOpts(bfs::path(""), ".json.gz");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Add the columns of a table as specimen fields in a PMO, columns that aren't in the PMO schema are added as custom fields";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo merged_PMO.json.gz --meta meta.tsv --out withMeta");
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.setOption(metaFnp, "--meta", "A tab delimited table with a header", true);
	setUp.setOption(sampleCol, "--sampleCol", "The column with the library sample or specimen name");
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	auto pmoObj = pmo::readPmo(pmoFnp);
	table meta(metaFnp.string(), "\t", true);
	auto results = pmo::addSpecimenMeta(pmoObj, meta, sampleCol);
	std::cout << "specimens updated: " << results.specimensUpdated_ << std::endl;
	if (!results.metaSamplesNotInPmo_.empty()) {
		std::cerr << results.metaSamplesNotInPmo_.size() << " samples in " << metaFnp << " aren't in the PMO: " << njh::conToStr(results.metaSamplesNotInPmo_, ",") << std::endl;
	}
	pmo::writePmo(pmoObj, outOpts);
	return 0;
}

int PmoRunner::addTargetGenomeInfoToPmo(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	pmo::AddTargetGenomeInfoPars pars;
	OutOptions outOpts(bfs::path(""), ".json.gz");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Add each target's genome, insert and primer locations, and the genes its insert overlaps (gene_name as GENE_ID:GENE_NAME) to a PMO, from where SeekDeep genTargetInfoFromGenomes found the targets, targets can be in different genomes";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo allPMO.json.gz --locations genome_extraction/locationsByGenome --gffDir info/gff --genomeDir genomes --preferredGenomes Pf3D7 --out withGenomes");
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.setOption(pars.locationsDir_, "--locations", "The locationsByGenome directory of SeekDeep genTargetInfoFromGenomes", true);
	setUp.setOption(pars.gffDir_, "--gffDir", "Directory with <genome>.gff files for the genes the targets overlap");
	setUp.setOption(pars.genomeDir_, "--genomeDir", "Directory with <genome>.2bit files for the reference sequence of each target");
	setUp.setOption(pars.preferredGenomes_, "--preferredGenomes", "Genomes to use first, in order, for targets found in several genomes");
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	auto pmoObj = pmo::readPmo(pmoFnp);
	auto results = pmo::addTargetGenomeInfo(pmoObj, pars);
	for (const auto & genome : results.targetsPerGenome_) {
		std::cout << "targets in " << genome.first << ": " << genome.second << std::endl;
	}
	std::cout << "targets with genes: " << results.targetsWithGenes_ << std::endl;
	if (!results.targetsNotFound_.empty()) {
		std::cerr << results.targetsNotFound_.size() << " targets aren't in any genome in " << pars.locationsDir_ << ": " << njh::conToStr(results.targetsNotFound_, ",") << std::endl;
	}
	pmo::writePmo(pmoObj, outOpts);
	return 0;
}

int PmoRunner::validatePmo(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Check a PMO against the format and print what's in it";
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.finishSetUp(std::cout);

	auto pmoObj = pmo::readPmo(pmoFnp);
	uint32_t librariesWithResults = 0;
	for (const auto & run : pmoObj.detected_microhaplotypes_) {
		librariesWithResults += run.library_samples_.size();
	}
	std::cout << "pmo_version\t" << pmoObj.pmo_header_.pmo_version_ << std::endl;
	std::cout << "panels\t" << pmoObj.panel_info_.size() << std::endl;
	std::cout << "targets\t" << pmoObj.target_info_.size() << std::endl;
	std::cout << "specimens\t" << pmoObj.specimen_info_.size() << std::endl;
	std::cout << "library_samples\t" << pmoObj.library_sample_info_.size() << std::endl;
	std::cout << "library_samples_with_results\t" << librariesWithResults << std::endl;
	return 0;
}

namespace {
void writeTable(const table & tab, const OutOptions & outOpts) {
	OutputStream out(outOpts);
	tab.outPutContents(out, "\t");
}

//names from a comma separated list or a file with one per line
std::set<std::string> readNames(const std::string & input) {
	std::set<std::string> ret;
	for (const auto & name : getInputValues(input, ",")) {
		if (!name.empty()) {
			ret.emplace(name);
		}
	}
	return ret;
}

VecStr readFields(const std::string & input) {
	return input.empty() ? VecStr{} : getInputValues(input, ",");
}

using NamesFilter = std::function<pmo::PortableMicrohaplotypeObject(pmo::PortableMicrohaplotypeObject, const std::set<std::string> &)>;

int extractPmoByNames(const njh::progutils::CmdArgs & inputCommands, const std::string & what, const std::string & flag, const NamesFilter & filter) {
	bfs::path pmoFnp;
	std::string namesInput;
	OutOptions outOpts(bfs::path(""), ".json.gz");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write a PMO with just select " + what + " of another PMO";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz " + flag + " name1,name2 --out subset");
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz " + flag + " names.txt --out subset");
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.setOption(namesInput, flag, "The " + what + " to keep, comma separated or a file with one per line", true);
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	const auto names = readNames(namesInput);
	pmo::writePmo(filter(pmo::readPmo(pmoFnp), names), outOpts);
	return 0;
}

//programs that just read a PMO and write a table
int writePmoTable(const njh::progutils::CmdArgs & inputCommands, const std::string & description,
		const std::function<void(seqSetUp &)> & addOptions,
		const std::function<table(const pmo::PortableMicrohaplotypeObject &)> & makeTable) {
	bfs::path pmoFnp;
	OutOptions outOpts(bfs::path(""), ".tab.txt");
	seqSetUp setUp(inputCommands);
	setUp.description_ = description;
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	addOptions(setUp);
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);
	writeTable(makeTable(pmo::readPmo(pmoFnp)), outOpts);
	return 0;
}
}  // namespace

int PmoRunner::extractPmoWithSelectSpecimenNames(const njh::progutils::CmdArgs & inputCommands) {
	return extractPmoByNames(inputCommands, "specimens", "--specimenNames", pmo::filterPmoBySpecimenNames);
}

int PmoRunner::extractPmoWithSelectLibrarySampleNames(const njh::progutils::CmdArgs & inputCommands) {
	return extractPmoByNames(inputCommands, "library samples", "--librarySampleNames", pmo::filterPmoByLibrarySampleNames);
}

int PmoRunner::extractPmoWithSelectTargets(const njh::progutils::CmdArgs & inputCommands) {
	return extractPmoByNames(inputCommands, "targets", "--targets", pmo::filterPmoByTargetNames);
}

int PmoRunner::extractPmoWithSelectedMeta(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	std::string metaFieldsValues;
	OutOptions outOpts(bfs::path(""), ".json.gz");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write a PMO with just the specimens of another PMO that have select meta, specimens in any of the groups are kept";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz --metaFieldsValues \"collection_country=Uganda,Kenya:host_sex=female\" --out subset");
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz --metaFieldsValues groups.tab.txt --out subset");
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.setOption(metaFieldsValues, "--metaFieldsValues", "Either a table with the columns field, values (comma separated) and optionally group, or field1=value1,value2:field2=value1;field1=value3 where ; separates groups", true);
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	const auto groups = pmo::parseSpecimenMetaGroups(metaFieldsValues);
	const auto results = pmo::filterPmoBySpecimenMeta(pmo::readPmo(pmoFnp), groups);
	//to the error stream since the PMO goes to standard out without --out
	std::cerr << "group\tfields\tspecimens" << std::endl;
	for (const auto & group : groups) {
		VecStr fields;
		for (const auto & field : group.second) {
			fields.emplace_back(field.first + "=" + njh::conToStr(field.second, ","));
		}
		std::cerr << group.first << "\t" << njh::conToStr(fields, ":") << "\t" << results.specimensPerGroup_.at(group.first) << std::endl;
	}
	pmo::writePmo(results.pmo_, outOpts);
	return 0;
}

int PmoRunner::extractPmoWithReadFilter(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	double minReads = 0;
	OutOptions outOpts(bfs::path(""), ".json.gz");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write a PMO without the detected haplotypes that have fewer than a minimum number of reads";
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.setOption(minReads, "--minReads", "The minimum reads (inclusive) to keep a haplotype in a library sample", true);
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	pmo::writePmo(pmo::filterPmoByReads(pmo::readPmo(pmoFnp), minReads), outOpts);
	return 0;
}

int PmoRunner::listPmoSpecimenMetaFields(const njh::progutils::CmdArgs & inputCommands) {
	return writePmoTable(inputCommands, "List the fields of the specimens in a PMO and how many specimens have them",
			[](seqSetUp &) {}, pmo::countSpecimenMetaFields);
}

int PmoRunner::listPmoLibrarySamplesPerSpecimen(const njh::progutils::CmdArgs & inputCommands) {
	return writePmoTable(inputCommands, "List the library samples of each specimen in a PMO",
			[](seqSetUp &) {}, pmo::librarySamplesPerSpecimen);
}

int PmoRunner::countPmoSpecimenMeta(const njh::progutils::CmdArgs & inputCommands) {
	std::string metaFields;
	return writePmoTable(inputCommands, "Count the specimens in a PMO with each combination of values of select fields",
			[&metaFields](seqSetUp & setUp) {
				setUp.setOption(metaFields, "--metaFields", "The specimen fields to count the values of, comma separated or a file with one per line", true);
			}, [&metaFields](const pmo::PortableMicrohaplotypeObject & pmoObj) {
				return pmo::countSpecimenMetaValues(pmoObj, readFields(metaFields));
			});
}

int PmoRunner::countPmoTargetsPerLibrarySample(const njh::progutils::CmdArgs & inputCommands) {
	double minReads = 0;
	return writePmoTable(inputCommands, "Count the targets with results for each library sample in a PMO",
			[&minReads](seqSetUp & setUp) {
				setUp.setOption(minReads, "--minReads", "The minimum reads (inclusive) a target needs in a library sample to be counted");
			}, [&minReads](const pmo::PortableMicrohaplotypeObject & pmoObj) {
				return pmo::countTargetsPerLibrarySample(pmoObj, minReads);
			});
}

int PmoRunner::countPmoLibrarySamplesPerTarget(const njh::progutils::CmdArgs & inputCommands) {
	double minReads = 0;
	bool collapseAcrossRuns = false;
	return writePmoTable(inputCommands, "Count the library samples with results for each target in a PMO",
			[&minReads, &collapseAcrossRuns](seqSetUp & setUp) {
				setUp.setOption(minReads, "--minReads", "The minimum reads (inclusive) a target needs in a library sample to be counted");
				setUp.setOption(collapseAcrossRuns, "--collapseAcrossRuns", "Add up the counts of the bioinformatics runs");
			}, [&minReads, &collapseAcrossRuns](const pmo::PortableMicrohaplotypeObject & pmoObj) {
				return pmo::countLibrarySamplesPerTarget(pmoObj, minReads, collapseAcrossRuns);
			});
}

int PmoRunner::countPmoTargetsPerPanel(const njh::progutils::CmdArgs & inputCommands) {
	return writePmoTable(inputCommands, "Count the targets in each panel in a PMO",
			[](seqSetUp &) {}, pmo::countTargetsPerPanel);
}

int PmoRunner::extractPmoAlleleTable(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	pmo::AlleleTablePars pars;
	std::string specimenFields;
	std::string librarySampleFields;
	std::string mhapFields;
	std::string representativeFields;
	OutOptions outOpts(bfs::path(""), ".tab.txt");
	OutOptions freqOpts(bfs::path(""), ".tab.txt");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write a table with a row for each haplotype of each library sample in a PMO, for tools like dcifer and moire";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz --mhapFields reads --out alleles");
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz --mhapFields reads --specimenFields collection_country --representativeFields microhaplotype_name --alleleFreqsOut freqs.tab.txt --out alleles");
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.setOption(specimenFields, "--specimenFields", "Fields of specimen_info to add, comma separated or a file with one per line");
	setUp.setOption(librarySampleFields, "--librarySampleFields", "Fields of library_sample_info to add, comma separated or a file with one per line");
	setUp.setOption(mhapFields, "--mhapFields", "Fields of the detected haplotypes to add, e.g. reads,umis,mhap_id, comma separated or a file with one per line");
	setUp.setOption(representativeFields, "--representativeFields", "Fields of the representative haplotypes to add, e.g. microhaplotype_name, comma separated or a file with one per line");
	setUp.setOption(pars.librarySampleCol_, "--librarySampleCol", "The name to give the library sample column");
	setUp.setOption(pars.targetCol_, "--targetCol", "The name to give the target column");
	setUp.setOption(pars.seqCol_, "--seqCol", "The name to give the sequence column");
	setUp.setOption(freqOpts.outFilename_, "--alleleFreqsOut", "Also write the frequency of each haplotype for each target to this file");
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);
	freqOpts.transferOverwriteOpts(outOpts);

	pars.specimenFields_ = readFields(specimenFields);
	pars.librarySampleFields_ = readFields(librarySampleFields);
	pars.mhapFields_ = readFields(mhapFields);
	pars.representativeFields_ = readFields(representativeFields);
	const auto pmoObj = pmo::readPmo(pmoFnp);
	{
		OutputStream out(outOpts);
		pmo::writeAlleleTable(pmoObj, pars, out);
	}
	if (!freqOpts.outFilename_.empty()) {
		writeTable(pmo::alleleFrequencies(pmoObj), freqOpts);
	}
	return 0;
}

int PmoRunner::extractPmoPanelInserts(const njh::progutils::CmdArgs & inputCommands) {
	bool addRefSeqs = false;
	bool justRefSeqs = false;
	return writePmoTable(inputCommands, "Write where the insert of each target of the panels in a PMO is in its genome as a bed file",
			[&addRefSeqs, &justRefSeqs](seqSetUp & setUp) {
				setUp.setOption(addRefSeqs, "--addRefSeqs", "Add the reference sequences of the inserts as the last column, empty if the PMO doesn't have them");
				setUp.setOption(justRefSeqs, "--justRefSeqs", "Write just the target_id and ref_seq");
			}, [&addRefSeqs, &justRefSeqs](const pmo::PortableMicrohaplotypeObject & pmoObj) {
				const auto inserts = pmo::panelInserts(pmoObj);
				if (justRefSeqs) {
					return inserts.getColumns(VecStr{"target_id", "ref_seq"});
				}
				return addRefSeqs ? inserts : inserts.getColumns(VecStr{"#chrom", "start", "end", "target_id", "length", "strand", "extra_info"});
			});
}

int PmoRunner::exportPmoSectionTable(const njh::progutils::CmdArgs & inputCommands) {
	std::string section;
	return writePmoTable(inputCommands, "Write a section of a PMO as a table",
			[&section](seqSetUp & setUp) {
				setUp.setOption(section, "--section", "The section to write, options are " + njh::conToStr(pmo::pmoTableSections(), ","), true);
				if (!section.empty() && !njh::in(section, pmo::pmoTableSections())) {
					setUp.failed_ = true;
					setUp.addWarning("--section needs to be one of " + njh::conToStr(pmo::pmoTableSections(), ",") + ", not " + section);
				}
			}, [&section](const pmo::PortableMicrohaplotypeObject & pmoObj) {
				return pmo::sectionTable(pmoObj, section);
			});
}

int PmoRunner::exportPmoToTables(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path pmoFnp;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write every section of a PMO as a table in a directory, along with its haplotypes with their reads";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --pmo all_PMO.json.gz --dout all_PMO_tables");
	setUp.setOption(pmoFnp, "--pmo", "The PMO file", true);
	setUp.processDirectoryOutputName("pmoTables_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	const auto pmoObj = pmo::readPmo(pmoFnp);
	for (const auto & section : pmo::pmoTableSections()) {
		if (pmo::hasSectionTable(pmoObj, section)) {
			writeTable(pmo::sectionTable(pmoObj, section), OutOptions(njh::files::make_path(setUp.pars_.directoryName_, section + ".tab.txt")));
		}
	}
	pmo::AlleleTablePars pars;
	pars.mhapFields_ = VecStr{"reads"};
	OutputStream out(njh::files::make_path(setUp.pars_.directoryName_, "microhaplotypes.tab.txt.gz"));
	pmo::writeAlleleTable(pmoObj, pars, out);
	return 0;
}

}  // namespace njhseq
