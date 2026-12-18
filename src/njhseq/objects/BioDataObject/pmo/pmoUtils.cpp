//
// Operations on whole PMOs, pmo.hpp has the classes for the format itself
//

#include "pmoUtils.hpp"
#include "njhseq/objects/BioDataObject/BioDataFileIO.hpp"
#include "njhseq/objects/BioDataObject/GenomicRegion.hpp"
#include "njhseq/utils/urlUtils.hpp"
#include "njhseq/GenomeUtils/TargetGenomeAssignment.hpp"

namespace njhseq::pmo {

PortableMicrohaplotypeObject readPmo(const bfs::path & fnp) {
	InputStream in{InOptions(fnp)};
	auto ret = PortableMicrohaplotypeObject::from_json(nlohmann::json::parse(in));
	ret.validate();
	return ret;
}

void writePmo(const PortableMicrohaplotypeObject & pmoObj, const OutOptions & outOpts) {
	OutputStream out(outOpts);
	out << pmoObj.to_json().dump() << "\n";
}

AddSpecimenMetaResults addSpecimenMeta(PortableMicrohaplotypeObject & pmoObj, const table & meta, const std::string & sampleCol) {
	const auto sampleColPos = meta.getColPos(sampleCol);
	std::unordered_map<std::string, uint32_t> specimenBySample;
	for (const auto specimenId : iter::range(pmoObj.specimen_info_.size())) {
		specimenBySample[pmoObj.specimen_info_[specimenId].specimen_name_] = specimenId;
	}
	for (const auto & library : pmoObj.library_sample_info_) {
		specimenBySample[library.library_sample_name_] = library.specimen_id_;
	}
	AddSpecimenMetaResults ret;
	std::set<std::string> seenSamples;
	for (const auto & row : meta.content_) {
		const auto & sample = row[sampleColPos];
		if (!seenSamples.emplace(sample).second) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, sample " << sample << " is in the meta table more than once\n";
			throw std::runtime_error{ss.str()};
		}
		auto search = specimenBySample.find(sample);
		if (specimenBySample.end() == search) {
			ret.metaSamplesNotInPmo_.emplace_back(sample);
			continue;
		}
		auto specimenJson = pmoObj.specimen_info_[search->second].to_json();
		for (const auto colPos : iter::range(meta.columnNames_.size())) {
			if (colPos == sampleColPos || njh::in(row[colPos], PMO_NA_STRINGS())) {
				continue;
			}
			//schema fields can be numbers, booleans or lists rather than text
			const auto & colName = meta.columnNames_[colPos];
			auto candidate = specimenJson;
			candidate[colName] = row[colPos];
			bool added = false;
			std::string lastError;
			std::vector<std::function<nlohmann::json()>> asValues{
				[&row, &colPos]() {return nlohmann::json(row[colPos]);},
				[&row, &colPos]() {return nlohmann::json::parse(row[colPos]);},
				[&row, &colPos]() {return nlohmann::json::array({nlohmann::json::parse(row[colPos])});}};
			for (const auto & asValue : asValues) {
				try {
					candidate[colName] = asValue();
					SpecimenInfo::from_json(candidate);
					added = true;
					break;
				} catch (const std::exception & e) {
					lastError = e.what();
				}
			}
			if (!added) {
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error, " << row[colPos] << " isn't a valid value for specimen field " << colName << " for " << sample << ": " << lastError << "\n";
				throw std::runtime_error{ss.str()};
			}
			specimenJson = candidate;
		}
		pmoObj.specimen_info_[search->second] = SpecimenInfo::from_json(specimenJson);
		++ret.specimensUpdated_;
	}
	pmoObj.validate();
	return ret;
}

namespace {
//target_info gene_name has to match ^[A-z-._0-9:]+$, so other characters (e.g. the / of P48/45) become _
std::string schemaSafeGeneField(std::string field) {
	for (auto & letter : field) {
		if (!std::isalnum(static_cast<unsigned char>(letter)) && '-' != letter && '.' != letter && '_' != letter) {
			letter = '_';
		}
	}
	return field;
}

//the genes of a gff by chromosome, as GENE_ID:GENE_NAME
std::unordered_map<std::string, std::vector<std::pair<GenomicRegion, std::string>>> readGenes(const bfs::path & gffFnp) {
	std::unordered_map<std::string, std::vector<std::pair<GenomicRegion, std::string>>> ret;
	BioDataFileIO<GFFCore> reader{IoOptions(InOptions(gffFnp))};
	reader.openIn();
	std::string line;
	auto gRecord = reader.readNextRecord();
	while (nullptr != gRecord) {
		if ("gene" == gRecord->type_ || "pseudogene" == gRecord->type_ || njh::endsWith(gRecord->type_, "_gene")) {
			auto name = gRecord->hasAttr("Name") ? urldecode(gRecord->getAttr("Name")) : std::string("NA");
			if (name.empty()) {
				name = "NA";
			}
			ret[gRecord->seqid_].emplace_back(GenomicRegion(*gRecord),
					njh::pasteAsStr(schemaSafeGeneField(urldecode(gRecord->getAttr("ID"))), ":", schemaSafeGeneField(name)));
		}
		bool end = false;
		while ('#' == reader.inFile_->peek()) {
			if (njh::files::nextLineBeginsWith(*reader.inFile_, "##FASTA")) {
				end = true;
				break;
			}
			njh::files::crossPlatGetline(*reader.inFile_, line);
		}
		if (end) {
			break;
		}
		gRecord = reader.readNextRecord();
	}
	for (auto & chromGenes : ret) {
		std::stable_sort(chromGenes.second.begin(), chromGenes.second.end(), [](const auto & a, const auto & b) {
			return a.first.start_ < b.first.start_;
		});
	}
	return ret;
}
}  // namespace

AddTargetGenomeInfoResults addTargetGenomeInfo(PortableMicrohaplotypeObject & pmoObj, const AddTargetGenomeInfoPars & pars) {
	const auto locations = TargetGenomeLocations::read(pars.locationsDir_);
	TargetGenomeChoicePars choicePars;
	choicePars.preferredGenomes_ = pars.preferredGenomes_;
	const auto chosen = chooseTargetGenomes(locations, choicePars);
	std::unordered_map<std::string, std::unordered_map<std::string, std::vector<std::pair<GenomicRegion, std::string>>>> genesByGenome;
	std::unordered_map<std::string, std::unique_ptr<TwoBit::TwoBitFile>> twoBits;

	AddTargetGenomeInfoResults ret;
	for (auto & target : pmoObj.target_info_) {
		auto chosenSearch = chosen.find(locations.baseTarget(target.target_name_));
		if (chosen.end() == chosenSearch) {
			ret.targetsNotFound_.emplace_back(target.target_name_);
			continue;
		}
		const auto & hit = chosenSearch->second;

		if (!pmoObj.targeted_genomes_.has_value()) {
			pmoObj.targeted_genomes_ = std::vector<GenomeInfo>{};
		}
		auto & genomes = pmoObj.targeted_genomes_.value();
		auto genomeSearch = std::find_if(genomes.begin(), genomes.end(), [&hit](const GenomeInfo & genome) {
			return genome.name_ == hit.genome_;
		});
		if (genomes.end() == genomeSearch) {
			GenomeInfo genome;
			genome.name_ = hit.genome_;
			genome.genome_version_ = hit.genome_;
			genome.url_ = "NA";
			genome.validate();
			genomes.emplace_back(genome);
			genomeSearch = std::prev(genomes.end());
		}
		const uint32_t genomeId = std::distance(genomes.begin(), genomeSearch);
		auto genLocation = [&genomeId, &hit](uint32_t start, uint32_t end, char strand) {
			GenomicLocation loc;
			loc.genome_id_ = genomeId;
			loc.chrom_ = hit.chrom_;
			loc.start_ = start;
			loc.end_ = end;
			loc.strand_ = std::string(1, strand);
			return loc;
		};
		//mates analyzed as separate targets cover their own window of the insert
		uint32_t insertStart = hit.insertStart_;
		uint32_t insertEnd = hit.insertEnd_;
		char insertStrand = hit.strand_;
		if (target.target_name_ != chosenSearch->first) {
			const auto mateRegion = locations.innerRegion(target.target_name_, hit);
			if (nullptr != mateRegion) {
				insertStart = mateRegion->chromStart_;
				insertEnd = mateRegion->chromEnd_;
				insertStrand = mateRegion->strand_;
			}
		}
		const GenomicRegion insertRegion(target.target_name_, hit.chrom_, insertStart, insertEnd, '-' == insertStrand);
		auto insert = genLocation(insertStart, insertEnd, insertStrand);
		if (!pars.genomeDir_.empty()) {
			auto twoBitSearch = twoBits.find(hit.genome_);
			if (twoBits.end() == twoBitSearch) {
				auto twoBitFnp = njh::files::make_path(pars.genomeDir_, hit.genome_ + ".2bit");
				twoBitSearch = twoBits.emplace(hit.genome_, bfs::exists(twoBitFnp) ? std::make_unique<TwoBit::TwoBitFile>(twoBitFnp) : nullptr).first;
			}
			if (nullptr != twoBitSearch->second) {
				insert.ref_seq_ = insertRegion.extractSeq(*twoBitSearch->second).seq_;
			}
		}
		target.insert_location_ = insert;
		target.forward_primer_.location_ = genLocation(hit.fwdStart_, hit.fwdEnd_, hit.strand_);
		target.reverse_primer_.location_ = genLocation(hit.revStart_, hit.revEnd_, '+' == hit.strand_ ? '-' : '+');

		target.gene_name_.reset();
		if (!pars.gffDir_.empty()) {
			auto genesSearch = genesByGenome.find(hit.genome_);
			if (genesByGenome.end() == genesSearch) {
				auto gffFnp = njh::files::make_path(pars.gffDir_, hit.genome_ + ".gff");
				genesSearch = genesByGenome.emplace(hit.genome_, bfs::exists(gffFnp) ? readGenes(gffFnp)
						: std::unordered_map<std::string, std::vector<std::pair<GenomicRegion, std::string>>>{}).first;
			}
			VecStr geneNames;
			auto chromSearch = genesSearch->second.find(hit.chrom_);
			if (genesSearch->second.end() != chromSearch) {
				for (const auto & gene : chromSearch->second) {
					if (gene.first.overlaps(insertRegion) && !njh::in(gene.second, geneNames)) {
						geneNames.emplace_back(gene.second);
					}
				}
			}
			if (!geneNames.empty()) {
				//the schema's gene_name doesn't allow commas, :: joins genes since : already joins a gene's id and name
				target.gene_name_ = njh::conToStr(geneNames, "::");
				++ret.targetsWithGenes_;
			}
		}
		target.validate();
		++ret.targetsPerGenome_[hit.genome_];
	}
	pmoObj.validate();
	return ret;
}

}  // namespace njhseq::pmo
