#pragma once

/*
 * GeneFromGffs.hpp
 *
 *  Created on: Aug 7, 2017
 *      Author: nick
 */

#include "njhseq/objects/Gene/GeneSeqInfo.hpp"
#include <TwoBit.h>

namespace njhseq {

class GeneFromGffs {
public:
	GeneFromGffs(const std::vector<std::shared_ptr<GFFCore>> & geneRecords);

	std::shared_ptr<GFFCore> gene_ = nullptr;

	std::vector<std::shared_ptr<GFFCore>> mRNAs_;
	std::unordered_map<std::string, std::vector<std::shared_ptr<GFFCore>>> CDS_;
	std::unordered_map<std::string, std::vector<std::shared_ptr<GFFCore>>> exons_;
	std::unordered_map<std::string, std::vector<std::shared_ptr<GFFCore>>> polypeptides_;

  std::unordered_map<std::string, std::vector<std::shared_ptr<GFFCore>>> three_prime_UTRs_;
	std::unordered_map<std::string, std::vector<std::shared_ptr<GFFCore>>> five_prime_UTRs_;

	std::unordered_map<std::string, std::vector<std::shared_ptr<GFFCore>>> others_;

	std::unordered_map<std::string, std::string> getGeneDetailedName() const;

	std::string getOneGeneDetailedName() const;


	uint32_t numOfTranscripts() const;

	std::unordered_map<std::string, table> getIntronExonTables() const;

	std::unordered_map<std::string, std::vector<Bed6RecordCore>> getIntronExonBedLocs() const;

	std::unordered_map<std::string,std::shared_ptr<GeneSeqInfo>> generateGeneSeqInfo(TwoBit::TwoBitFile & tReader,
			bool oneBased) const;

	std::vector<Bed6RecordCore> writeOutGeneInfo(TwoBit::TwoBitFile & tReader, const OutOptions & outPrefix) const;

	/**@brief A transcript's location including the UTRs, the extra field is the gene's meta (TranscriptID, ID, feature, description, Name)
	 *
	 * @param transcript one of mRNAs_
	 * @return the bed record written to <outPrefix>_<TranscriptID>_withUTR.bed by writeOutGeneInfo()
	 */
	Bed6RecordCore genTranscriptBedRecord(const GFFCore & transcript) const;

	/**@brief A transcript's coding region, from the start of its first CDS to the end of its last, named <coords>_<TranscriptID>
	 *
	 * @param transcript one of mRNAs_
	 * @return the bed record written to <outPrefix>_<TranscriptID>.bed by writeOutGeneInfo()
	 */
	Bed6RecordCore genTranscriptCodingBedRecord(const GFFCore & transcript) const;

	/**@brief Write only the coding region bed of each transcript, <outPrefix>_<TranscriptID>.bed, the same file writeOutGeneInfo() writes
	 *
	 * @param outPrefix the output prefix
	 * @return the coding region of each transcript
	 */
	std::vector<Bed6RecordCore> writeOutTranscriptCodingBeds(const OutOptions & outPrefix) const;
	void writeGffRecords(std::ostream & out) const;

	static std::unordered_map<std::string, std::shared_ptr<GeneFromGffs>> getGenesFromGffForIds(const bfs::path & gffFnp, const std::set<std::string> & ids);
	static std::unordered_map<std::string, std::shared_ptr<GeneFromGffs>> getGenesFromGffForTranscriptIds(const bfs::path & gffFnp, const std::set<std::string> & ids);
	static std::unordered_map<std::string, std::shared_ptr<GeneFromGffs>> getGenesFromGffForGuessedTranscriptOrGeneIds(const bfs::path & gffFnp, const std::set<std::string> & ids);

	struct gffRecordIDsToGeneInfoPars{
		bfs::path inputFile = "";
		bfs::path twoBitFnp = "";
		OutOptions outOpts{bfs::path("out"), ".tab.txt"};
		std::set<std::string> ids;

	};

	static void gffRecordIDsToGeneInfo(const gffRecordIDsToGeneInfoPars & pars);

};


} /* namespace njhseq */

