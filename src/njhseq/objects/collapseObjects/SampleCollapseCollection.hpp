#pragma once
/*
 * SampleCollapseCollection.hpp
 *
 *  Created on: Jul 24, 2016
 *      Author: nick
 */

// njhseq - A library for analyzing sequence data
// Copyright (C) 2012-2018 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
//
// This file is part of njhseq.
//
// njhseq is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// njhseq is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with njhseq.  If not, see <http://www.gnu.org/licenses/>.
//


#include "njhseq/objects/collapseObjects/sampleCollapse.hpp"
#include "njhseq/objects/collapseObjects/populationCollapse.hpp"
#include "njhseq/objects/collapseObjects/SampleCollapseCollectionUtils.h"



namespace njhseq {
namespace pmo {
class PortableMicrohaplotypeObject;
}  // namespace pmo

namespace collapse {






class SampleCollapseCollection {
public:
	static std::unordered_map<std::string, double> processCustomCutOffs(
			const bfs::path &customCutOffsFnp, const VecStr &allSamples,
			double defaultFracCutOff);




	class RepFile {
	public:
		RepFile(const std::string & repName, const bfs::path & repFnp) :
				repName_(repName), repFnp_(repFnp) {
		}
		std::string repName_;
		bfs::path repFnp_;
		bool reNameInput_ = true;
	};
	class RepSeqs {
	public:
		RepSeqs(const std::string & repName, const std::vector<seqInfo> & repSeqs) :
				repName_(repName), repSeqs_(repSeqs) {
		}
		RepSeqs(const std::string & repName, const std::vector<seqInfo> & repSeqs, bool reNameInput) :
						repName_(repName), repSeqs_(repSeqs), reNameInput_(reNameInput){
		}
		std::string repName_;
		std::vector<seqInfo> repSeqs_;
		bool reNameInput_ = true;
	};

	struct PreFilteringCutOffs{

		PreFilteringCutOffs();
		PreFilteringCutOffs(const Json::Value & val);

		uint32_t clusterSizeCutOff{3};
		uint32_t sampleMinReadCount{0};
		uint32_t replicateMinReadCount{0};

		Json::Value toJson() const;
	};

	SampleCollapseCollection(SeqIOOptions inputOptions,
			const bfs::path & inputDir,
			const bfs::path & outputDir,
			const PopNamesInfo & popNames,
			PreFilteringCutOffs preFiltCutOffs);

	SampleCollapseCollection(const Json::Value & coreJson);

	SeqIOOptions inputOptions_;
	bfs::path masterInputDir_;
	bfs::path masterOutputDir_;

private:
	bfs::path samplesOutputDir_;
	bfs::path populationOutputDir_;
	std::mutex mut_;
	SampleStateStore sampleStates_;
public:
	PopNamesInfo popNames_{"", VecStr{}, VecStr{}};
	bool keepSampleInfoInMemory_{false};
	bool storeSampleStatesInMemory_{false}; /**< dumpSample keeps the sample's files in memory, writeSampleStatesToDisk() writes them*/
	bool development_{false};
	bool popRepFromMembers_{true}; /**< set each population haplotype's sequence to one of its member sample haplotypes (see setPopRepsFromMembers) instead of the unweighted consensus*/
	VecStr passingSamples_;
	VecStr lowRepCntSamples_;

	/**@brief rows from collapser::scoreChimeras collected in setUpSample when chiOpts.scoreOpts_.use_ (with a replicate column) */
	table chimeraScores_;
	/**@brief write chimeraScores_ (nothing when no sample was scored) */
	void writeChimeraScores(const bfs::path & fnp, bool overWrite) const;
	//samples left out of population clustering for any other reason, sample -> the Exclude reason reported for its clusters
	std::map<std::string, std::string> otherExcludedSamples_;

	/**@brief leave a sample out of population clustering, its clusters are reported with the reason
	 * @param sampleName the sample
	 * @param reason the reason, should start with Exclude so it reads like the cluster exclusion reasons
	 */
	void excludeSample(const std::string & sampleName, const std::string & reason);

	/**@brief why a sample is left out of population clustering
	 * @param sampleName the sample, has to be set up
	 * @return the reason, empty if it isn't left out
	 */
	std::string getSampleExcludedReason(const std::string & sampleName) const;
	PreFilteringCutOffs preFiltCutOffs_;
	std::unordered_map<std::string, std::unordered_map<std::string, std::string>> oututSampClusToOldNameKey_;
	std::map<std::string, std::shared_ptr<collapse::sampleCollapse>> sampleCollapses_;

	/**@brief Thread safe lookup of a sample's collapse, sampleCollapses_ can be inserted into by other threads during setUpSample
	 */
	std::shared_ptr<collapse::sampleCollapse> getSampleCollapse(const std::string & sampleName);
	std::unique_ptr<populationCollapse> popCollapse_;
	std::unique_ptr<MultipleGroupMetaData> groupMetaData_;
	std::unique_ptr<AllGroupDataPaths> groupDataPaths_;



	void addGroupMetaData(const bfs::path & groupingsFile);
	void createGroupInfoFiles();
	bool groupMetaLoaded() const;

	void setUpSample(const std::string & sampleName,
			const std::vector<RepFile> & analysisFiles,
			aligner & alignerObj,
			const collapser & collapserObj, const ChimeraOpts & chiOpts);

	void setUpSample(const std::string & sampleName,
			const std::unordered_map<std::string, RepSeqs> & analysisFiles,
			aligner & alignerObj,
			const collapser & collapserObj, const ChimeraOpts & chiOpts);


	void setUpSample(const std::string & sampleName,
			aligner & alignerObj,
			const collapser & collapserObj,
			const ChimeraOpts & chiOpts);

	void setUpSampleFromPrevious(const std::string & sampleName);

	void clusterSample(const std::string & sampleName, aligner & alignerObj,
			const collapser & collapserObj, const CollapseIterations & colIters);

	void collapseLowFreqOneOffsSample(const std::string & sampleName, aligner & alignerObj,
			const collapser & collapserObj,double lowFreqMultiplier);

	void dumpSample(const std::string & sampleName);

	/**@brief Write out the samplesOutput/<sample>/ files for all samples dumped while storeSampleStatesInMemory_ was on
	 *
	 */
	void writeSampleStatesToDisk() const;

	/**@brief the in memory sample states
	 *
	 * @return the store
	 */
	const SampleStateStore & sampleStates() const;

	void clearSample(const std::string & sampleName);
	void clearSamples(const VecStr & sampleNames);

private:
	/**@brief Serialize a sample to the text that is written to samplesOutput/<sample>/
	 *
	 * @param samp the sample
	 * @return the serialized state
	 */
	SampleState createSampleState(const sampleCollapse & samp) const;
	/**@brief Write the state of a sample to samplesOutput/<sample>/, replacing the directory
	 *
	 * @param sampleName the sample
	 * @param state the state to write
	 */
	void writeSampleState(const std::string & sampleName, const SampleState & state) const;
	SampleState readSampleStateFromDisk(const std::string & sampleName) const;
	/**@brief The serialized state of a sample from wherever it currently is, in memory as a sample, in the store, or on disk
	 *
	 * @param sampleName the sample
	 * @return the state, empty if the sample has no state anywhere
	 */
	SampleState getCurrentSampleState(const std::string & sampleName);
	/**@brief Rebuild a sample from its serialized state and put it in sampleCollapses_
	 *
	 * @param sampleName the sample
	 * @param state the state
	 */
	void loadSampleState(const std::string & sampleName, const SampleState & state);
public:

	bfs::path getSampleFinalHapsPath(const std::string & sampleName) const;
	bfs::path getPopFinalHapsPath() const;

	bfs::path getPopInfoPath() const;
	bfs::path getSampInfoPath() const;
	bfs::path getHapIdTabPath() const;
	bfs::path getFinalSampHapsPath(const std::string & sample) const;

	uint32_t numOfSamples() const;

	bool hasSample(const std::string & sampleName) const;

	void checkForSampleThrow(const std::string & funcName, const std::string & sampleName) const;


	std::vector<sampleCluster> createPopInput();

	void setPassingSamples();

	void doPopulationClustering(const std::vector<sampleCluster> & input,
			aligner & alignerObj, const collapser & collapserObj,
			const CollapseIterations & popColIters);

	/**@brief set each population cluster's sequence to one of its member sample haplotype sequences
	 *
	 * Only members that match the current sequence for at least endFlank bases at both ends are candidates.
	 * When a candidate differs from the current sequence only in homopolymer lengths, the longest such member found in at least
	 * hpMinSamps samples and hpMinSampFrac of the cluster's samples is used, otherwise the member found in the most samples.
	 * Ties go to more samples, then more reads.
	 *
	 * @param endFlank bases at both ends a candidate has to share with the current sequence
	 * @param hpMinSampFrac fraction of the cluster's samples a homopolymer length variant has to be in
	 * @param hpMinSamps number of samples a homopolymer length variant has to be in
	 */
	void setPopRepsFromMembers(uint32_t endFlank = 10, double hpMinSampFrac = 0.2, uint32_t hpMinSamps = 2);

	void dumpPopulation(bool dumpTable = true);
	void dumpPopulation(const bfs::path& outputPopDir, bool dumpTable = true);

	void loadInPreviousPop();
	void loadInPreviousPop(const std::set<std::string> & samples);
	void loadInPreviousPop(const std::set<std::string> & samples, const bfs::path& outputPopDir);

	void renamePopWithSeqs(const std::vector<readObject> & otherPopSeqs, comparison allowableErrors = comparison());
	void addRefMetaToName(const std::vector<readObject> & otherPopSeqs, comparison allowableErrors = comparison());

	void comparePopToRefSeqs(const std::vector<readObject> & expectedSeqs,
			aligner & alignerObj);


	void checkForPopCollapseThrow(const std::string & funcName) const;

	void printPopulationCollapseInfo(const bfs::path& fileName) const;
	table genPopulationCollapseInfo() const;

	/**@brief Write the selected clusters info table
	 *
	 * @param fileName the file to write
	 * @param indexBySample if the file is gzipped, write each sample's rows as its own gzip member and index them so a sample can be read on its own (see njh::BlockGzipOutputStream)
	 */
	void printSampleCollapseInfo(const bfs::path& fileName, bool indexBySample = false);
	table genSampleCollapseInfo(const std::set<std::string> & samples);

	/**@brief Write a table of every sample's final and excluded clusters with their sequences and qualities, each sample's rows a separate indexed gzip member.
	 * Clusters of samples left out of population clustering (all replicates or the sample's total read count under the read count cut offs) have the status sampleExcluded instead of final, and every row of those samples has the reason in c_excludedReasons
	 *
	 * @param fileName the gzipped file to write
	 */
	void printSampleClustersInfo(const bfs::path& fileName);

	/**@brief What a minimum PMO needs that isn't known from the clustering
	 *
	 */
	struct MinimumPmoPars {
		std::string forwardPrimer_;
		std::string reversePrimer_;
		bool fakePrimers_{false}; /**< the primers aren't real, e.g. taken from a reference, marked in target_attributes*/
		std::string panelName_; /**< defaults to the population name if empty*/
		std::string programName_;
		std::string programVersion_;
	};

	/**@brief Generate a PMO with only the required fields, one panel with this population as its target, from selectedClustersInfo.tab.txt.gz
	 *
	 * Every sample is listed as a specimen and a library sample, only samples with final haplotypes are in detected_microhaplotypes.
	 *
	 * @param pars the primers and names to use
	 * @return the validated PMO
	 */
	[[nodiscard]] pmo::PortableMicrohaplotypeObject genMinimumPMO(const MinimumPmoPars & pars) const;

	/**@brief Write the PMO from genMinimumPMO
	 *
	 * @param fileName the file to write, gzipped if it ends in .gz
	 * @param pars the primers and names to use
	 */
	void writeMinimumPMO(const bfs::path & fileName, const MinimumPmoPars & pars) const;

	/**@brief Write the sub clusters (the per replicate input clusters) of every sample's final and excluded clusters, named with TopClusterName of the cluster they belong to, each sample a separate indexed gzip member
	 *
	 * @param fileName the gzipped file to write
	 */
	void printSampleInputClusters(const bfs::path& fileName);

	void printAllSubClusterInfo(const OutOptions& outOpts, bool skipExcludeReadCntCutOff = true);


	void symlinkInSampleFinals() const;

	table genHapIdTable();
	table genHapIdTable(const std::set<std::string> & samples);

	void outputRepAgreementInfo();

	double estimateNumberOfStrains(const std::set<std::string> & samples);

	double calculatePIE(const std::set<std::string> & samples);

	Json::Value toJsonCore() const;

	void createCoreJsonFile() const;

	std::vector<seqInfo> genOutPopSeqsPerSample() const;

	void excludeOnFrac(const std::string & sampleName,
			const std::unordered_map<std::string, double> & customCutOffsMap,
			bool fracExcludeOnlyInFinalAverageFrac);

	bool excludeCommonlyLowFreqHaps(double lowFreqCutOff = 0.01);

	bool excludeOneSampOnlyOneOffHaps(double fracCutOff, aligner & alignerObj);
	bool excludeOneSampOnlyHaps(double fracCutOff);

	struct conductResuceOperationsPars {

		bool rescueExcludedChimericHaplotypes { false };
		bool rescueExcludedOneOffLowFreqHaplotypes { false };
		bool rescueExcludedLowFreqHaplotypes { false };
		bool rescueExcludedKmerContainedHaplotypes { false }; //!< haplotypes excluded with ExcludeFailedLowFreqKmerContained or ExcludeFailedLowFreqKmerChimera
		bool rescueExcludedRepeatVariantHaplotypes { false }; //!< haplotypes excluded with ExcludeFailedLowFreqRepeatVariant
		bool performResuce() const {
			return rescueExcludedChimericHaplotypes || rescueExcludedLowFreqHaplotypes
					|| rescueExcludedOneOffLowFreqHaplotypes || rescueExcludedKmerContainedHaplotypes
					|| rescueExcludedRepeatVariantHaplotypes;
		}
		double majorHaplotypeFracForRescue_ { 0.10 };
		bool debug_ { false };
	};
	bool conductResuceOperations(const conductResuceOperationsPars & pars, aligner & alignerObj,
			const collapser & collapserObj, const CollapseIterations & popColIters);


	struct performLowLevelFiltersPars{
		bool removeCommonlyLowFreqHaplotypes_{false};
		double lowFreqHaplotypeFracCutOff_ = 0.01; //remove haplotypes that on average appear below this fraction (0.01 == 1%)

		bool removeOneSampOnlyOneOffHaps_{false};
	  double oneSampOnlyOneOffHapsFrac_ = 0.25;

		bool removeOneSampOnlyHaps_{false};
	  double oneSampOnlyHapsFrac_ = 0.25;

	};
	bool performLowLevelFilters(const performLowLevelFiltersPars & filtPars, aligner & alignerObj,
			const collapser & collapserObj, const CollapseIterations & popColIters);

	template<typename T>
	bool rescueMatchingSeqs(const std::vector<T> & expectedSeqs, aligner & alignerObj,
			const collapser & collapserObj, const CollapseIterations & popColIters){
		bool rescuedHaplotypes = false;
		for(const auto & sampleName : passingSamples_){
			if(!keepSampleInfoInMemory_){
				setUpSampleFromPrevious(sampleName);
			}
			auto sampPtr = getSampleCollapse(sampleName);
			std::vector<uint32_t> toBeRescued;
			//iterator over haplotypes, determine if they should be considered for rescue, if they should be then check to see if they match a major haplotype
			for(const auto excludedPos : iter::range(sampPtr->excluded_.clusters_.size())){
				const auto & excluded = sampPtr->excluded_.clusters_[excludedPos];
				if(excluded.nameHasMetaData()){
					MetaDataInName excludedMeta(excluded.seqBase_.name_);
					std::set<std::string> otherExcludedCriteria;
					bool chimeriaExcludedRescue = false;
					bool oneOffExcludedRescue = false;
					bool commonlyLowExcludedRescue = false;
					bool lowFreqExcludedRescue = false;

					for(const auto & excMeta : excludedMeta.meta_){
						if(njh::beginsWith(excMeta.first, "Exclude") ){
							bool other = true;
							if("ExcludeIsChimeric" == excMeta.first){
								chimeriaExcludedRescue = true;
								other = false;
							}
							if("ExcludeFailedLowFreqOneOff" == excMeta.first){
								oneOffExcludedRescue = true;
								other = false;
							}
							if("ExcludeCommonlyLowFreq" == excMeta.first){
								commonlyLowExcludedRescue = true;
								other = false;
							}
							if("ExcludeFailedFracCutOff" == excMeta.first){
								lowFreqExcludedRescue = true;
								other = false;
							}
							if(other){
								otherExcludedCriteria.emplace(excMeta.first);
							}
						}
					}
					//check if it should be considered for resuce
					if((chimeriaExcludedRescue || oneOffExcludedRescue || commonlyLowExcludedRescue || lowFreqExcludedRescue) && otherExcludedCriteria.empty()){
						//see if it matches a major haplotype
						bool rescue = false;
						for(const auto & expectedHap : expectedSeqs){
							if(getSeqBase(expectedHap).seq_ == excluded.seqBase_.seq_){
								rescue = true;
								break;
							}
						}
						if(rescue){
							toBeRescued.emplace_back(excludedPos);
						}
					}
				}
			}
			if(!toBeRescued.empty()){
				rescuedHaplotypes = true;
				std::sort(toBeRescued.rbegin(), toBeRescued.rend());
				for(const auto toRescue : toBeRescued){
					MetaDataInName excludedMeta(sampPtr->excluded_.clusters_[toRescue].seqBase_.name_);
					excludedMeta.addMeta("rescue", "TRUE");
					excludedMeta.resetMetaInName(sampPtr->excluded_.clusters_[toRescue].seqBase_.name_);
					//unmarking so as not to mess up chimera numbers
					sampPtr->excluded_.clusters_[toRescue].seqBase_.unmarkAsChimeric();
					for (auto & subRead : sampPtr->excluded_.clusters_[toRescue].reads_) {
						subRead->seqBase_.unmarkAsChimeric();
					}
					sampPtr->collapsed_.clusters_.emplace_back(sampPtr->excluded_.clusters_[toRescue]);
					sampPtr->excluded_.clusters_.erase(sampPtr->excluded_.clusters_.begin() + toRescue);
				}
				sampPtr->updateAfterExclustion();
				sampPtr->renameClusters("fraction");
			}
			if(!keepSampleInfoInMemory_){
				dumpSample(sampleName);
			}
		}
		if(rescuedHaplotypes){
			//if excluded run pop clustering again
			doPopulationClustering(createPopInput(),
					alignerObj, collapserObj, popColIters);
		}
		return rescuedHaplotypes;
	}


};

}  // namespace collapse
}  // namespace njhseq

