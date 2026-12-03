/*
 * SampleCollapseCollection.cpp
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


#include "SampleCollapseCollection.hpp"
#include <njhcpp/IO/BlockGzip.hpp>
#include "njhseq/objects/BioDataObject/pmo.h"
#include "njhseq/objects/dataContainers/tables/TableReader.hpp"
#include "njhseq/objects/seqObjects/Clusters/clusterUtils.hpp"


namespace njhseq {

namespace collapse {


Json::Value SampleCollapseCollection::PreFilteringCutOffs::toJson() const{
	Json::Value ret;
	ret["class"] = njh::json::toJson(njh::getTypeName(*this));
	ret["clusterSizeCutOff"] = njh::json::toJson(clusterSizeCutOff );
	ret["sampleMinReadCount"] = njh::json::toJson(sampleMinReadCount );
	ret["replicateMinReadCount"] = njh::json::toJson(replicateMinReadCount );

	return ret;
}


std::unordered_map<std::string, double> SampleCollapseCollection::processCustomCutOffs(
		const bfs::path &customCutOffsFnp, const VecStr &allSamples,
		double defaultFracCutOff) {
	std::unordered_map<std::string, double> ret;
	if ("" != customCutOffsFnp.string()) {
		table customCutOffsTab(customCutOffsFnp.string(), "\t", true);
		customCutOffsTab.checkForColumnsThrow(VecStr { "sample", "cutOff" },
				__PRETTY_FUNCTION__);
		for (const auto rowPos : iter::range(customCutOffsTab.content_.size())) {
			ret[customCutOffsTab.content_[rowPos][customCutOffsTab.getColPos("sample")]] =
					njh::lexical_cast<double>(
							customCutOffsTab.content_[rowPos][customCutOffsTab.getColPos(
									"cutOff")]);
		}
	}
	for (const auto &samp : allSamples) {
		if (!njh::in(samp, ret)) {
			ret[samp] = defaultFracCutOff;
		}
	}
	return ret;
}



SampleCollapseCollection::PreFilteringCutOffs::PreFilteringCutOffs() {
}
SampleCollapseCollection::PreFilteringCutOffs::PreFilteringCutOffs(
		const Json::Value & coreJson) {
	njh::json::MemberChecker checker(coreJson);

	checker.failMemberCheckThrow(VecStr {"clusterSizeCutOff", "sampleMinReadCount",
			"replicateMinReadCount"}, __PRETTY_FUNCTION__);
	clusterSizeCutOff = coreJson["clusterSizeCutOff"].asUInt();
	sampleMinReadCount = coreJson["sampleMinReadCount"].asUInt();
	replicateMinReadCount = coreJson["replicateMinReadCount"].asUInt();

}

SampleCollapseCollection::SampleCollapseCollection(SeqIOOptions inputOptions,
		const bfs::path & inputDir,
		const bfs::path & outputDir,
		const PopNamesInfo & popNames,
		PreFilteringCutOffs preFiltCutOffs) :
		inputOptions_(inputOptions),
		masterInputDir_(inputDir),
		masterOutputDir_(outputDir),
		popNames_(popNames),
		preFiltCutOffs_(preFiltCutOffs){
	samplesOutputDir_ = njh::files::make_path(masterOutputDir_, "samplesOutput");
	populationOutputDir_ = njh::files::make_path(masterOutputDir_, "population");
	njh::files::makeDir(njh::files::MkdirPar(samplesOutputDir_.string(), true));

}

SampleCollapseCollection::SampleCollapseCollection(const Json::Value & coreJson){

	njh::json::MemberChecker checker(coreJson);

	checker.failMemberCheckThrow(VecStr {"preFiltCutOffs_", "inputOptions_",
			"masterInputDir_", "masterOutputDir_", "popNames_",
			"populationOutputDir_", "samplesOutputDir_", "lowRepCntSamples_" }, __PRETTY_FUNCTION__);

	inputOptions_ = SeqIOOptions(coreJson["inputOptions_"].toStyledString());
	masterInputDir_ = coreJson["masterInputDir_"].asString();
	masterOutputDir_ = coreJson["masterOutputDir_"].asString();
	std::set<std::string> controlSamples;//this is for an update so older directories don't error out
	if(coreJson["popNames_"].isMember("controlSamples_")){
		controlSamples = njh::json::jsonArrayToSet<std::string>(
				coreJson["popNames_"]["controlSamples_"], [](const Json::Value &val) {
					return val.asString();
				});
	}
	popNames_ = PopNamesInfo(coreJson["popNames_"]["populationName_"].asString(),
			njh::json::jsonArrayToSet<std::string>(coreJson["popNames_"]["samples_"],
					[](const Json::Value &val) {
						return val.asString();
					})
			,
			controlSamples);
	preFiltCutOffs_ = PreFilteringCutOffs(coreJson["preFiltCutOffs_"]);

	populationOutputDir_ = coreJson["populationOutputDir_"].asString();
	samplesOutputDir_ = coreJson["samplesOutputDir_"].asString();
	passingSamples_ = njh::json::jsonArrayToVec<std::string>(coreJson["passingSamples_"],
			[](const Json::Value & val){ return val.asString();});
	lowRepCntSamples_ = njh::json::jsonArrayToVec<std::string>(coreJson["lowRepCntSamples_"],
				[](const Json::Value & val){ return val.asString();});
	//older directories don't have this
	if (coreJson.isMember("otherExcludedSamples_")) {
		for (const auto & samp : coreJson["otherExcludedSamples_"].getMemberNames()) {
			otherExcludedSamples_[samp] = coreJson["otherExcludedSamples_"][samp].asString();
		}
	}

	//load in group meta data if it is available
	if(bfs::exists(njh::files::make_path(masterOutputDir_, "groups", "groupMetaData.json"))){
		groupMetaData_ = std::make_unique<MultipleGroupMetaData>(
				MultipleGroupMetaData::fromJson(
						njh::json::parseFile(
								njh::files::make_path(masterOutputDir_, "groups",
										"groupMetaData.json").string())));

		groupDataPaths_ = std::make_unique<AllGroupDataPaths>(
				njh::files::make_path(njh::files::normalize(masterOutputDir_), "groups"),
				groupMetaData_);
	}
}


void SampleCollapseCollection::addGroupMetaData(
		const bfs::path & groupingsFile) {

	groupMetaData_ = std::make_unique<MultipleGroupMetaData>(njh::files::normalize(groupingsFile), popNames_.samples_);
//	std::cout << __FILE__ << " " << __LINE__ << std::endl;
//	std::cout << njh::conToStr(popNames_.samples_) << std::endl;
//	std::cout << __FILE__ << " " << __LINE__ << std::endl;
//	std::cout << njh::conToStr(groupMetaData_->samples_) << std::endl;
	//std::cout << njh::conToStr(groupMetaData_->missingSamples_) << std::endl;


	/**@todo add some output to output directory that states the samples missing and missing meta*/
	groupDataPaths_ = std::make_unique<AllGroupDataPaths>(
			njh::files::make_path(njh::files::normalize(masterOutputDir_), "groups"),
			groupMetaData_);
}

uint32_t SampleCollapseCollection::numOfSamples() const {
	return popNames_.samples_.size();
}

bool SampleCollapseCollection::hasSample(const std::string & sampleName) const {
	return popNames_.hasSample(sampleName);
}

void SampleCollapseCollection::checkForSampleThrow(const std::string & funcName,
		const std::string & sampleName) const {
	if (!hasSample(sampleName)) {
		std::stringstream ss;
		ss << funcName << ": error, sample " << sampleName << " isn't in samples_" << "\n";
		ss << "Options are: " << njh::conToStr(popNames_.samples_, ",") << "\n";
		throw std::runtime_error { ss.str() };
	}
}

void SampleCollapseCollection::setUpSample(const std::string & sampleName,
		aligner & alignerObj, const collapser & collapserObj,
		const ChimeraOpts & chiOpts) {
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	auto sampleDir = njh::files::make_path(masterInputDir_, sampleName);
	auto analysisFiles = njh::files::listAllFiles(sampleDir.string(), true, {
			std::regex { "^" + inputOptions_.firstName_.string() + "$" } }, 2);
	std::vector<RepFile> repFiles;
	for (const auto & af : analysisFiles) {
		auto fileToks = njh::tokenizeString(
				bfs::relative(af.first, sampleDir).string(), "/");
		if (2 != fileToks.size()) {
			std::stringstream ss;
			ss << sampleDir << std::endl;
			ss << "File path should be two levels deep, not " << fileToks.size()
					<< " for " << bfs::relative(af.first, sampleDir).string()
					<< std::endl;
			throw std::runtime_error { ss.str() };
		}
		repFiles.emplace_back(fileToks[0], af.first);
	}
	return setUpSample(sampleName, repFiles, alignerObj, collapserObj, chiOpts);
}


void SampleCollapseCollection::setUpSample(const std::string & sampleName,
		const std::unordered_map<std::string, RepSeqs> & seqsByRep,
		aligner & alignerObj,
		const collapser & collapserObj, const ChimeraOpts & chiOpts){
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);

	std::vector<std::vector<cluster>> inputClusters;
	std::vector<std::vector<cluster>> lowCntInputClusters;
	for (const auto & rep : seqsByRep) {

		std::vector<cluster> clusters = baseCluster::convertVectorToClusterVector<cluster>(rep.second.repSeqs_);


		readVecSorter::sortReadVector(clusters, "totalCount");
		// consider adding the sample name in the name as well
		if(rep.second.reNameInput_){
			renameReadNamesNewClusters(clusters, rep.second.repName_, true, true, false);
		}
		if (chiOpts.checkChimeras_) {
			for(auto & clus : clusters){
				clus.seqBase_.unmarkAsChimeric();
			}
			if (chiOpts.scoreOpts_.use_) {
				auto scores = collapserObj.scoreChimeras(clusters, chiOpts, sampleName);
				if (!scores.content_.empty()) {
					scores.addColumn(VecStr { rep.second.repName_ }, "replicate");
					std::lock_guard<std::mutex> lock(mut_);
					if (chimeraScores_.columnNames_.empty()) {
						chimeraScores_ = scores;
					} else {
						chimeraScores_.rbind(scores, false);
					}
				}
			} else {
				collapserObj.markChimeras(clusters, alignerObj, chiOpts);
			}
		}
		clusterVec::allSetFractionClusters(clusters);
		if(rep.second.reNameInput_){
			readVec::allUpdateName(clusters);
		}
		double totalCount = readVec::getTotalReadCount(clusters);
		if (preFiltCutOffs_.replicateMinReadCount > 0
				&& totalCount < preFiltCutOffs_.replicateMinReadCount) {
			lowCntInputClusters.emplace_back(clusters);
		} else {
			inputClusters.emplace_back(clusters);
		}
	}
	if(!inputClusters.empty()){
		std::lock_guard<std::mutex> lock(mut_);
		if (njh::in(sampleName, sampleCollapses_)) {
			sampleCollapses_[sampleName] = std::make_shared<sampleCollapse>(
					inputClusters, sampleName, preFiltCutOffs_.clusterSizeCutOff);
		} else {
			sampleCollapses_.emplace(sampleName,
					std::make_shared<sampleCollapse>(inputClusters, sampleName,
							preFiltCutOffs_.clusterSizeCutOff));
		}
	} else {
		std::lock_guard<std::mutex> lock(mut_);
		if (njh::in(sampleName, sampleCollapses_)) {
			sampleCollapses_[sampleName] = std::make_shared<sampleCollapse>(
					lowCntInputClusters, sampleName, preFiltCutOffs_.clusterSizeCutOff);
		} else {
			sampleCollapses_.emplace(sampleName,
					std::make_shared<sampleCollapse>(lowCntInputClusters, sampleName,
							preFiltCutOffs_.clusterSizeCutOff));
		}
		lowRepCntSamples_.emplace_back(sampleName);
	}
}

void SampleCollapseCollection::setUpSample(const std::string & sampleName,
		const std::vector<RepFile> & analysisFiles,
		aligner & alignerObj,
		const collapser & collapserObj,
		const ChimeraOpts & chiOpts){
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	std::unordered_map<std::string, RepSeqs> allRepSeqs;
	for (const auto & repf : analysisFiles) {
		auto sampleOpts = inputOptions_;
		sampleOpts.firstName_ = repf.repFnp_.string();
		SeqInput reader(sampleOpts);

		if(njh::in(repf.repName_, allRepSeqs)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << "already have replicate name: " << repf.repName_ << "\n";
			throw std::runtime_error{ss.str()};
		}
		allRepSeqs.emplace(repf.repName_, RepSeqs(repf.repName_, reader.readAllReads<seqInfo>(), repf.reNameInput_));
	}
	return setUpSample(sampleName, allRepSeqs, alignerObj, collapserObj, chiOpts);
}

bfs::path SampleCollapseCollection::getSampleFinalHapsPath(
		const std::string & sampleName) const {
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	return njh::files::make_path(samplesOutputDir_, sampleName, "final",
			sampleName + inputOptions_.getOutExtension());
}

bfs::path SampleCollapseCollection::getPopFinalHapsPath() const {
	return njh::files::make_path(populationOutputDir_,
			"PopSeqs" + inputOptions_.getOutExtension());

}


bfs::path SampleCollapseCollection::getPopInfoPath() const {
	return njh::files::make_path(populationOutputDir_,
			"populationCluster.tab.txt.gz");
}


bfs::path SampleCollapseCollection::getFinalSampHapsPath(const std::string & sample) const {
	checkForSampleThrow(sample, __PRETTY_FUNCTION__);
	return njh::files::make_path(masterOutputDir_, "final", sample + inputOptions_.getOutExtension());
}

bfs::path SampleCollapseCollection::getSampInfoPath() const {
	/**@todo need to make this standard, currently set by SeekDeep processClusters*/
	return njh::files::make_path(masterOutputDir_, "selectedClustersInfo.tab.txt.gz");
}

bfs::path SampleCollapseCollection::getHapIdTabPath() const {
	return njh::files::make_path(masterOutputDir_,
			"hapIdTable.tab.txt.gz");
}



void SampleCollapseCollection::setUpSampleFromPrevious(
		const std::string & sampleName) {
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	std::optional<SampleState> stored;
	if (storeSampleStatesInMemory_) {
		stored = sampleStates_.get(sampleName);
	}
	if (stored) {
		loadSampleState(sampleName, *stored);
	} else {
		loadSampleState(sampleName, readSampleStateFromDisk(sampleName));
	}
}

SampleState SampleCollapseCollection::readSampleStateFromDisk(
		const std::string & sampleName) const {
	auto sampleDir = njh::files::make_path(masterOutputDir_, "samplesOutput",
			sampleName);
	auto slurp = [](const bfs::path & fnp) {
		InputStream in { InOptions(fnp) };
		std::stringstream ss;
		ss << in.rdbuf();
		return ss.str();
	};
	SampleState state;
	auto readSeqFile = [this, &slurp](const bfs::path & fnp, std::optional<std::string> & text) {
		auto opts = SeqIOOptions(fnp, inputOptions_.inFormat_, true);
		if (opts.inExists()) {
			text = slurp(opts.firstName_);
		}
	};
	readSeqFile(njh::files::make_path(sampleDir, "final/clusters/inputClusters" + inputOptions_.getOutExtension()), state.finalInputClusters_);
	readSeqFile(njh::files::make_path(sampleDir, "excluded/clusters/inputClusters" + inputOptions_.getOutExtension()), state.excludedInputClusters_);
	readSeqFile(njh::files::make_path(sampleDir, "final/", sampleName + inputOptions_.getOutExtension()), state.final_);
	readSeqFile(njh::files::make_path(sampleDir, "excluded/", sampleName + inputOptions_.getOutExtension()), state.excluded_);
	auto refCompFnp = njh::files::join(sampleDir.string(), "refCompInfos.tab.txt");
	if (bfs::exists(refCompFnp)) {
		state.refCompInfos_ = slurp(refCompFnp);
	}
	auto refCompExcludedFnp = njh::files::join(sampleDir.string(), "refCompInfosExcluded.tab.txt");
	if (bfs::exists(refCompExcludedFnp)) {
		state.refCompInfosExcluded_ = slurp(refCompExcludedFnp);
	}
	return state;
}

void SampleCollapseCollection::loadSampleState(const std::string & sampleName,
		const SampleState & state) {
	auto sampPtr = std::make_shared<sampleCollapse>(sampleName);
	auto & samp = *sampPtr;

	//only used for its stream parsing, reads the same way SeqInput reads the files
	SeqInput parser(SeqIOOptions(bfs::path(""), inputOptions_.inFormat_, true));
	auto readNextSeq = [this, &parser](std::istream & in, seqInfo & seq) {
		switch (inputOptions_.inFormat_) {
		case SeqIOOptions::inFormats::FASTQ:
		case SeqIOOptions::inFormats::FASTQGZ:
			return parser.readNextFastqStream(in, SangerQualOffset, seq, true);
		case SeqIOOptions::inFormats::FASTA:
		case SeqIOOptions::inFormats::FASTAGZ:
			return parser.readNextFastaStream(in, seq, true);
		default: {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, sample states can only be read for fasta or fastq formats" << "\n";
			throw std::runtime_error { ss.str() };
		}
		}
	};

	std::map<std::string, double> allSampCounts;
	std::map<std::string, sampInfo> allSampInfos;

	std::map<std::string, double> finalSampCounts;
	std::map<std::string, sampInfo> finalSampInfos;

	seqInfo seq;
	std::unordered_map<std::string, std::vector<seqInfo>> finalClusterInputClusters;
	if(state.finalInputClusters_){
		std::istringstream in(*state.finalInputClusters_);
		while (readNextSeq(in, seq)) {
			allSampCounts[seq.getOwnSampName()] += seq.cnt_;
			finalSampCounts[seq.getOwnSampName()] += seq.cnt_;
			MetaDataInName seqMeta(seq.name_);
			auto topClusterName = seqMeta.getMeta("TopClusterName");
			seqMeta.removeMeta("TopClusterName");
			if(seqMeta.meta_.empty()){
				MetaDataInName::removeMetaDataInName(seq.name_);
			}else{
				seqMeta.resetMetaInName(seq.name_);
			}
			finalClusterInputClusters[topClusterName].emplace_back(seq);
		}
	}
	auto readRefComp = [](const std::string & text) {
		MapStrStr ret;
		std::istringstream in(text);
		table refCompTab(in, "\t", true);
		for (const auto & row : refCompTab.content_) {
			ret[row[refCompTab.getColPos("read")]] =
					row[refCompTab.getColPos("bestExpected")];
		}
		return ret;
	};
	MapStrStr refCompInfosCollapsed;
	MapStrStr refCompInfosExcluded;
	if (state.refCompInfos_) {
		refCompInfosCollapsed = readRefComp(*state.refCompInfos_);
	}
	if (state.refCompInfosExcluded_) {
		refCompInfosExcluded = readRefComp(*state.refCompInfosExcluded_);
	}
	std::unordered_map<std::string, std::vector<seqInfo>> excludedInputClusters;
	if (state.excludedInputClusters_) {
		std::istringstream in(*state.excludedInputClusters_);
		while (readNextSeq(in, seq)) {
			allSampCounts[seq.getOwnSampName()] += seq.cnt_;
			MetaDataInName seqMeta(seq.name_);
			auto topClusterName = seqMeta.getMeta("TopClusterName");
			seqMeta.removeMeta("TopClusterName");
			if(seqMeta.meta_.empty()){
				MetaDataInName::removeMetaDataInName(seq.name_);
			}else{
				seqMeta.resetMetaInName(seq.name_);
			}
			excludedInputClusters[topClusterName].emplace_back(seq);
		}
	}

	for (const auto & sCount : allSampCounts) {
		allSampInfos[sCount.first] = sampInfo(sCount.first, sCount.second);
	}

	for (const auto & sCount : finalSampCounts) {
		finalSampInfos[sCount.first] = sampInfo(sCount.first, sCount.second);
	}

	for(const auto & info : allSampInfos) {
		if(njh::notIn(info.first, finalSampInfos)) {
			finalSampInfos[info.first] = sampInfo(info.first, info.second.runReadCnt_);
		}
	}

	if(state.final_){
		std::istringstream in(*state.final_);
		while (readNextSeq(in, seq)) {
			samp.collapsed_.clusters_.emplace_back(
					sampleCluster(seq, finalClusterInputClusters.at(seq.name_), finalSampInfos));
			samp.collapsed_.clusters_.back().expectsString =
					refCompInfosCollapsed[samp.collapsed_.clusters_.back().seqBase_.name_];
			for (const auto & subRead : finalClusterInputClusters.at(seq.name_)) {
				samp.input_.clusters_.emplace_back(
						sampleCluster(subRead, allSampInfos));
			}
		}
	}
	if(state.excluded_){
		std::istringstream in(*state.excluded_);
		while (readNextSeq(in, seq)) {
			samp.excluded_.clusters_.emplace_back(
					sampleCluster(seq, excludedInputClusters.at(seq.name_), allSampInfos));
			samp.excluded_.clusters_.back().expectsString =
					refCompInfosExcluded[samp.excluded_.clusters_.back().seqBase_.name_];
			for (const auto & subRead : excludedInputClusters.at(seq.name_)) {
				samp.input_.clusters_.emplace_back(
						sampleCluster(subRead, allSampInfos));
			}
		}
	}

	samp.updateExclusionInfos();
	samp.updateInitialInfos();
	samp.updateCollapsedInfos();

	std::lock_guard<std::mutex> lock(mut_);
	sampleCollapses_[sampleName] = sampPtr;
}

void SampleCollapseCollection::clusterSample(const std::string & sampleName,
		aligner & alignerObj, const collapser & collapserObj,
		const CollapseIterations & colIters) {
	std::string sortBy = "fraction";
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);

	auto samp = getSampleCollapse(sampleName);
	samp->cluster(collapserObj, colIters, sortBy, alignerObj);

	samp->updateCollapsedInfos();
	samp->updateExclusionInfos();
	samp->renameClusters(sortBy);
}

void SampleCollapseCollection::collapseLowFreqOneOffsSample(
		const std::string & sampleName, aligner & alignerObj,
		const collapser & collapserObj, double lowFreqMultiplier) {

	std::string sortBy = "fraction";
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);

	auto samp = getSampleCollapse(sampleName);
	samp->collapseLowFreqOneOffs(lowFreqMultiplier, alignerObj, collapserObj);

	samp->updateCollapsedInfos();
	samp->updateExclusionInfos();
	samp->renameClusters(sortBy);
}

void SampleCollapseCollection::dumpSample(const std::string & sampleName) {
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	auto samp = getSampleCollapse(sampleName);
	auto state = createSampleState(*samp);
	if (storeSampleStatesInMemory_) {
		sampleStates_.set(sampleName, std::move(state));
	} else {
		writeSampleState(sampleName, state);
	}
	if(!keepSampleInfoInMemory_){
		clearSample(sampleName);
	}
}

SampleState SampleCollapseCollection::createSampleState(
		const sampleCollapse & samp) const {
	auto writeSeq = [this](std::ostream & out, const seqInfo & seq) {
		switch (inputOptions_.outFormat_) {
		case SeqIOOptions::outFormats::FASTQ:
		case SeqIOOptions::outFormats::FASTQGZ:
			seq.outPutFastq(out);
			break;
		case SeqIOOptions::outFormats::FASTA:
		case SeqIOOptions::outFormats::FASTAGZ:
			seq.outPutSeq(out);
			break;
		default: {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, sample states can only be written for fasta or fastq formats" << "\n";
			throw std::runtime_error { ss.str() };
		}
		}
	};
	//the clusters and their sub clusters marked with the name of the cluster they belong to
	auto serializeClusters = [&writeSeq](const std::vector<sampleCluster> & clusters,
			std::optional<std::string> & clustersText, std::optional<std::string> & inputClustersText) {
		if (clusters.empty()) {
			return;
		}
		std::stringstream clustersOut;
		std::stringstream inputClustersOut;
		for (const auto & clus : clusters) {
			writeSeq(clustersOut, clus.seqBase_);
			for(auto & subClus : clus.reads_){
				MetaDataInName subClusMeta;
				bool hadMeta = false;
				if(MetaDataInName::nameHasMetaData(subClus->seqBase_.name_)){
					subClusMeta.processNameForMeta(subClus->seqBase_.name_, true);
					hadMeta = true;
				}
				auto writeCluster = subClus->seqBase_;
				subClusMeta.addMeta("TopClusterName", clus.seqBase_.name_);
				if(hadMeta){
					subClusMeta.resetMetaInName(writeCluster.name_);
				}else{
					subClusMeta.resetMetaInName(writeCluster.name_, writeCluster.name_.rfind("_t"));
				}
				writeSeq(inputClustersOut, writeCluster);
			}
		}
		clustersText = clustersOut.str();
		inputClustersText = inputClustersOut.str();
	};
	SampleState state;
	serializeClusters(samp.collapsed_.clusters_, state.final_, state.finalInputClusters_);
	serializeClusters(samp.excluded_.clusters_, state.excluded_, state.excludedInputClusters_);

	if (!samp.collapsed_.clusters_.empty()
			&& "" != samp.collapsed_.clusters_.front().expectsString) {
		auto refCompText = [](const std::vector<sampleCluster> & clusters) {
			std::map<std::string, std::string> refCompInfos;
			for (const auto & clus : clusters) {
				refCompInfos[clus.seqBase_.name_] = clus.expectsString;
			}
			table refCompTab(refCompInfos, VecStr { "read", "bestExpected" });
			std::stringstream out;
			refCompTab.outPutContents(out, "\t");
			return out.str();
		};
		state.refCompInfos_ = refCompText(samp.collapsed_.clusters_);
		state.refCompInfosExcluded_ = refCompText(samp.excluded_.clusters_);
	}
	return state;
}

void SampleCollapseCollection::writeSampleState(const std::string & sampleName,
		const SampleState & state) const {
	auto sampDir = njh::files::make_path(masterOutputDir_, "samplesOutput",
			sampleName);
	auto finalDir = njh::files::make_path(masterOutputDir_, "samplesOutput",
			sampleName, "final");
	auto finalClustersDir = njh::files::make_path(masterOutputDir_,
			"samplesOutput", sampleName, "final", "clusters");
	auto excludedDir = njh::files::make_path(masterOutputDir_, "samplesOutput",
			sampleName, "excluded");
	auto excludedClusteredDir = njh::files::make_path(masterOutputDir_,
			"samplesOutput", sampleName, "excluded", "clusters");

	njh::files::makeDir(njh::files::MkdirPar(sampDir.string(), true));
	njh::files::makeDirP(njh::files::MkdirPar(finalClustersDir.string()));
	njh::files::makeDirP(njh::files::MkdirPar(excludedClusteredDir.string()));

	auto writeSeqText = [this](const std::string & fnp, const std::string & text, bool overWrite) {
		SeqIOOptions outOpts(fnp, inputOptions_.outFormat_);
		outOpts.out_.overWriteFile_ = overWrite;
		SeqOutput writer(outOpts);
		writer.openOut();
		if (!text.empty()) {
			//writeNoCheck adds the final new line back
			writer.writeNoCheck(text.substr(0, text.size() - 1));
		}
	};
	if (state.final_) {
		writeSeqText(njh::files::join(finalDir.string(), sampleName).string() + inputOptions_.getOutExtension(),
				*state.final_, false);
		writeSeqText(njh::files::make_path(finalClustersDir.string(), "inputClusters").string() + inputOptions_.getOutExtension(),
				*state.finalInputClusters_, true);
	}
	if (state.excluded_) {
		writeSeqText(njh::files::join(excludedDir.string(), sampleName).string() + inputOptions_.getOutExtension(),
				*state.excluded_, false);
		writeSeqText(njh::files::make_path(excludedClusteredDir.string(), "inputClusters").string() + inputOptions_.getOutExtension(),
				*state.excludedInputClusters_, true);
	}
	if (state.refCompInfos_) {
		OutputStream out(OutOptions(njh::files::join(sampDir.string(), "refCompInfos.tab.txt")));
		out << *state.refCompInfos_;
	}
	if (state.refCompInfosExcluded_) {
		OutputStream out(OutOptions(njh::files::join(sampDir.string(), "refCompInfosExcluded.tab.txt")));
		out << *state.refCompInfosExcluded_;
	}
}

void SampleCollapseCollection::writeSampleStatesToDisk() const {
	for (const auto & sampleName : sampleStates_.samples()) {
		writeSampleState(sampleName, *sampleStates_.get(sampleName));
	}
}

const SampleStateStore & SampleCollapseCollection::sampleStates() const {
	return sampleStates_;
}

std::shared_ptr<collapse::sampleCollapse> SampleCollapseCollection::getSampleCollapse(const std::string & sampleName) {
	std::lock_guard<std::mutex> lock(mut_);
	return sampleCollapses_.at(sampleName);
}

void SampleCollapseCollection::clearSample(const std::string & sampleName) {
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	std::lock_guard<std::mutex> lock(mut_);
	sampleCollapses_.at(sampleName) = nullptr;
}

void SampleCollapseCollection::clearSamples(const VecStr & sampleNames) {
	for (const auto & sampleName : sampleNames) {
		clearSample(sampleName);
	}
}


void SampleCollapseCollection::excludeSample(const std::string & sampleName, const std::string & reason){
	std::lock_guard<std::mutex> lock(mut_);
	otherExcludedSamples_[sampleName] = reason;
}

std::string SampleCollapseCollection::getSampleExcludedReason(const std::string & sampleName) const {
	if (njh::in(sampleName, lowRepCntSamples_)) {
		return "ExcludeSampleReplicatesBelowMinReadCount";
	}
	if (sampleCollapses_.at(sampleName)->collapsed_.info_.totalReadCount_ < preFiltCutOffs_.sampleMinReadCount) {
		return "ExcludeSampleBelowMinReadCount";
	}
	auto other = otherExcludedSamples_.find(sampleName);
	if (otherExcludedSamples_.end() != other) {
		return other->second;
	}
	return "";
}

void SampleCollapseCollection::setPassingSamples(){
	passingSamples_.clear();
	for (const auto & sampleName : popNames_.samples_) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampleName);
		}
		if(getSampleExcludedReason(sampleName).empty()){
			passingSamples_.emplace_back(sampleName);
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampleName);
		}
	}
}

std::vector<sampleCluster> SampleCollapseCollection::createPopInput() {
	passingSamples_.clear();
	oututSampClusToOldNameKey_.clear();
	std::vector<sampleCluster> output;
//	std::cout << __FILE__ << " " << __LINE__ << std::endl;
	for (const auto & sampleName : popNames_.samples_) {
		if(!keepSampleInfoInMemory_){
//			std::cout << __FILE__ << " " << __LINE__ << std::endl;
			setUpSampleFromPrevious(sampleName);
		}


		if (!getSampleExcludedReason(sampleName).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(sampleName);
			}
			continue;
		}

//		std::cout << __FILE__ << " " << __LINE__ << std::endl;
		passingSamples_.emplace_back(sampleName);
		double totalReadCnt = 0;
		for (const auto &out : sampleCollapses_[sampleName]->collapsed_.clusters_) {
			totalReadCnt += out.seqBase_.cnt_;
		}
		std::map<std::string, sampInfo> outSampInfos { { sampleName, sampInfo(sampleName, totalReadCnt) } };
		for (const auto &out : sampleCollapses_[sampleName]->collapsed_.clusters_) {
			output.emplace_back(sampleCluster(out.seqBase_, outSampInfos));
			//output.emplace_back(sampleCluster(out.createRead(), outSampInfos));
			std::string oldName = output.back().seqBase_.name_;
			output.back().updateName();
			oututSampClusToOldNameKey_[sampleName][oldName] = output.back().seqBase_.name_;
			output.back().reads_.front()->seqBase_.name_ = output.back().seqBase_.name_;
			output.back().noWeightConsensus_ = true;
		}
		if(!keepSampleInfoInMemory_){
//			std::cout << __FILE__ << " " << __LINE__ << std::endl;
			clearSample(sampleName);
		}
	}



//	std::cout << "size of sample Cluster" << sizeof(sampleCluster) << std::endl;
//
//	std::cout << __FILE__ << " " << __LINE__ << std::endl;
	return output;
}

void SampleCollapseCollection::doPopulationClustering(
		const std::vector<sampleCluster> & input, aligner & alignerObj,
		const collapser & collapserObj, const CollapseIterations & popColIters) {

	//release the previous population first so the old and new populations aren't in memory at the same time
	popCollapse_ = nullptr;
	popCollapse_ = std::make_unique<collapse::populationCollapse>(input, popNames_.populationName_);

	popCollapse_->popCluster(collapserObj, popColIters, "fraction", alignerObj);
	if(popRepFromMembers_){
		setPopRepsFromMembers();
	}

	std::unordered_map<std::string, uint32_t> clusterTotals;
	for (const auto & clus : popCollapse_->collapsed_.clusters_) {
		for (const auto & subClus : clus.reads_) {
			++clusterTotals[subClus->getOwnSampName()];
		}
	}
	popCollapse_->collapsed_.info_.cois_.clear();
	for(const auto & sampleCounts :clusterTotals){
		popCollapse_->collapsed_.info_.updateCoi(sampleCounts.second);
	}
}

void SampleCollapseCollection::setPopRepsFromMembers(uint32_t endFlank, double hpMinSampFrac, uint32_t hpMinSamps){
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	//true when the sequences share at least endFlank bases at both ends, so they differ only inside the sequence
	auto differOnlyInside = [endFlank](const std::string & seq1, const std::string & seq2){
		const size_t minLen = std::min(seq1.size(), seq2.size());
		size_t prefix = 0;
		while(prefix < minLen && seq1[prefix] == seq2[prefix]){
			++prefix;
		}
		size_t suffix = 0;
		while(suffix < minLen - prefix && seq1[seq1.size() - 1 - suffix] == seq2[seq2.size() - 1 - suffix]){
			++suffix;
		}
		return prefix >= endFlank && suffix >= endFlank;
	};
	//the sequence with every homopolymer run reduced to one base
	auto condense = [](const std::string & seq){
		std::string ret;
		for(const auto base : seq){
			if(ret.empty() || ret.back() != base){
				ret.push_back(base);
			}
		}
		return ret;
	};
	struct MemberSeqCounts {
		double reads_{0};
		std::set<std::string> samples_;
		uint32_t firstPos_{0};
	};
	for(auto & clus : popCollapse_->collapsed_.clusters_){
		if(clus.reads_.size() <= 1){
			continue;
		}
		std::map<std::string, MemberSeqCounts> counts;
		std::set<std::string> allSamples;
		for(const auto pos : iter::range(clus.reads_.size())){
			const auto & sub = clus.reads_[pos]->seqBase_;
			auto search = counts.find(sub.seq_);
			if(counts.end() == search){
				search = counts.emplace(sub.seq_, MemberSeqCounts{}).first;
				search->second.firstPos_ = pos;
			}
			search->second.reads_ += sub.cnt_;
			search->second.samples_.emplace(sub.getOwnSampName());
			allSamples.emplace(sub.getOwnSampName());
		}
		if(counts.size() <= 1){
			continue;
		}
		const std::string & current = clus.seqBase_.seq_;
		const std::string currentCondensed = condense(current);
		//candidates differ from the current sequence only away from the ends, read-end length differences are left to the consensus
		std::vector<std::map<std::string, MemberSeqCounts>::const_iterator> near;
		std::vector<std::map<std::string, MemberSeqCounts>::const_iterator> homopolymerOnly;
		for(auto it = counts.cbegin(); it != counts.cend(); ++it){
			if(it->first == current || differOnlyInside(it->first, current)){
				near.emplace_back(it);
				if(condense(it->first) == currentCondensed){
					homopolymerOnly.emplace_back(it);
				}
			}
		}
		bool hasHomopolymerVariant = false;
		for(const auto & it : homopolymerOnly){
			if(it->first != current){
				hasHomopolymerVariant = true;
			}
		}
		std::map<std::string, MemberSeqCounts>::const_iterator best = counts.cend();
		//more samples, then more reads, then the lexically smaller sequence
		auto moreSupport = [](const std::map<std::string, MemberSeqCounts>::const_iterator & a,
				const std::map<std::string, MemberSeqCounts>::const_iterator & b){
			if(a->second.samples_.size() != b->second.samples_.size()){
				return a->second.samples_.size() > b->second.samples_.size();
			}
			if(a->second.reads_ != b->second.reads_){
				return a->second.reads_ > b->second.reads_;
			}
			return a->first < b->first;
		};
		if(hasHomopolymerVariant){
			//members that differ only in homopolymer lengths: the longest with enough samples, as nanopore tends to call homopolymers short
			const double minSamps = std::max<double>(hpMinSamps, hpMinSampFrac * allSamples.size());
			for(const auto & it : homopolymerOnly){
				if(it->first != current && it->second.samples_.size() < minSamps){
					continue;
				}
				if(counts.cend() == best
						|| it->first.size() > best->first.size()
						|| (it->first.size() == best->first.size() && moreSupport(it, best))){
					best = it;
				}
			}
		}else{
			//otherwise the member in the most samples
			for(const auto & it : near){
				if(counts.cend() == best || moreSupport(it, best)){
					best = it;
				}
			}
		}
		if(counts.cend() != best && best->first != current){
			const auto & chosen = clus.reads_[best->second.firstPos_]->seqBase_;
			clus.seqBase_.seq_ = chosen.seq_;
			clus.seqBase_.qual_ = chosen.qual_;
		}
	}
}

bool SampleCollapseCollection::excludeCommonlyLowFreqHaps(double lowFreqCutOff){
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	std::vector<uint32_t> lowFreqHaps;
	for(const auto clusPos : iter::range(popCollapse_->collapsed_.clusters_.size())){
		const auto & clus = popCollapse_->collapsed_.clusters_[clusPos];
		auto avgFrac = clus.getCumulativeFrac()/clus.sampInfos().size();
		//std::cout << clus.seqBase_.name_ << " avgFrac: " << avgFrac << std::endl;
		if(avgFrac < lowFreqCutOff){
			bool save = false;
			for(const auto & subClus : clus.reads_){
				if(subClus->seqBase_.frac_ > 2 * lowFreqCutOff){
					save = true;
				}
			}
			if(!save){
				lowFreqHaps.emplace_back(clusPos);
			}
		}
	}
	if(lowFreqHaps.empty()){
		return false;
	}
	std::unordered_map<std::string, std::vector<std::string>> hapsToBeRemovePerSample;
	for(const auto & lowFreqHap : lowFreqHaps){
		for(const auto & clus : popCollapse_->collapsed_.clusters_[lowFreqHap].reads_){
			hapsToBeRemovePerSample[clus->getOwnSampName()].emplace_back(oututSampClusToOldNameKey_[clus->getOwnSampName()][clus->seqBase_.name_]);
		}
	}
	for(const auto & sampClusters : hapsToBeRemovePerSample){
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampClusters.first);
		}
		std::vector<uint32_t> toBeExcluded;
		for(const auto clusPos : iter::range(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.size())){
			if(njh::in(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[clusPos].seqBase_.name_, sampClusters.second)){
				toBeExcluded.push_back(clusPos);
			}
		}
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for(const auto exclude : toBeExcluded){
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeCommonlyLowFreq", "TRUE");
			if (sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);

			sampleCollapses_.at(sampClusters.first)->excluded_.clusters_.emplace_back(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude]);
			sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.erase(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.begin() + exclude);
		}
		sampleCollapses_.at(sampClusters.first)->updateAfterExclustion();
		sampleCollapses_.at(sampClusters.first)->renameClusters("fraction");

		if(!keepSampleInfoInMemory_){
			dumpSample(sampClusters.first);
		}
	}
	return true;
}


bool SampleCollapseCollection::excludeOneSampOnlyHaps(double fracCutOff){
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	std::vector<uint32_t> lowFreqHaps;
	std::unordered_map<std::string, VecStr> samplesWithUniqHaps;
	for(const auto & popClus : popCollapse_->collapsed_.clusters_){
		if(1 == popClus.sampleClusters().size()){
			//auto avgFrac = popClus.getCumulativeFrac()/popClus.sampInfos().size();
			auto avgFrac = popClus.getCumulativeFrac();
			if(avgFrac < fracCutOff){
				//this should just be one anyways
				for(const auto & clus : popClus.reads_){
					samplesWithUniqHaps[clus->getOwnSampName()].emplace_back(oututSampClusToOldNameKey_[clus->getOwnSampName()][clus->seqBase_.name_]);
				}
			}
		}
	}
	if(samplesWithUniqHaps.empty()){
		return false;
	}

	for(const auto & sampClusters : samplesWithUniqHaps){
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampClusters.first);
		}
		std::vector<uint32_t> toBeExcluded;
		for(const auto clusPos : iter::range(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.size())){
			if(njh::in(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[clusPos].seqBase_.name_, sampClusters.second)){
				toBeExcluded.push_back(clusPos);
			}
		}
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for(const auto exclude : toBeExcluded){
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeOneSampOnly", "TRUE");
			if (sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);

			sampleCollapses_.at(sampClusters.first)->excluded_.clusters_.emplace_back(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude]);
			sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.erase(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.begin() + exclude);
		}
		sampleCollapses_.at(sampClusters.first)->updateAfterExclustion();
		sampleCollapses_.at(sampClusters.first)->renameClusters("fraction");
		if(!keepSampleInfoInMemory_){
			dumpSample(sampClusters.first);
		}
	}
	return true;
}

bool SampleCollapseCollection::excludeOneSampOnlyOneOffHaps(double fracCutOff, aligner & alignerObj){
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	std::vector<uint32_t> lowFreqHaps;
	std::unordered_map<std::string, VecStr> samplesWithUniqHaps;
	for(const auto & popClus : popCollapse_->collapsed_.clusters_){
		if(1 == popClus.sampleClusters().size()){
			//auto avgFrac = popClus.getCumulativeFrac()/popClus.sampInfos().size();
			auto avgFrac = popClus.getCumulativeFrac();
			if(avgFrac < fracCutOff){
				//this should just be one anyways
				for(const auto & clus : popClus.reads_){
					samplesWithUniqHaps[clus->getOwnSampName()].emplace_back(oututSampClusToOldNameKey_[clus->getOwnSampName()][clus->seqBase_.name_]);
				}
			}
		}
	}
	if(samplesWithUniqHaps.empty()){
		return false;
	}

	for(const auto & sampClusters : samplesWithUniqHaps){
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampClusters.first);
		}
		std::vector<uint32_t> toBeExcluded;
		for(const auto clusPos : iter::range(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.size())){
			if(njh::in(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[clusPos].seqBase_.name_, sampClusters.second)){
				bool oneOffAnother = false;
				for(const auto otherPos : iter::range(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.size())){
					//don't compare to itself, which would always be 0 events
					if(otherPos == clusPos){
						continue;
					}
					const auto & clus = sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[otherPos];
					alignerObj.alignCacheGlobal(clus, sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[clusPos]);
					alignerObj.profileAlignment(clus, sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[clusPos],
							false, false, false);
					if(alignerObj.comp_.distances_.getNumOfEvents(true) <=1){
						oneOffAnother = true;
						break;
					}
				}
				if(oneOffAnother){
					toBeExcluded.push_back(clusPos);
				}
			}
		}
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for(const auto exclude : toBeExcluded){
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeOneSampOnlyOneOffAnother", "TRUE");
			if (sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);

			sampleCollapses_.at(sampClusters.first)->excluded_.clusters_.emplace_back(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_[exclude]);
			sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.erase(sampleCollapses_.at(sampClusters.first)->collapsed_.clusters_.begin() + exclude);
		}
		sampleCollapses_.at(sampClusters.first)->updateAfterExclustion();
		sampleCollapses_.at(sampClusters.first)->renameClusters("fraction");
		if(!keepSampleInfoInMemory_){
			dumpSample(sampClusters.first);
		}
	}
	return true;
}

void SampleCollapseCollection::dumpPopulation(const bfs::path & popDir, bool dumpTable) {
	if (popCollapse_) {
		auto popSubClusDir = njh::files::make_path(popDir, "clusters");
		//clear previous population dir or create if for the first time
		njh::files::makeDir(njh::files::MkdirPar(popDir.string(), true));
		njh::files::makeDir(njh::files::MkdirPar(popSubClusDir.string(), true));
		SeqIOOptions popOutOpts(
				njh::files::make_path(popDir,
						"PopSeqs" + inputOptions_.getOutExtension()),
				inputOptions_.outFormat_);

		SeqOutput::write(popCollapse_->collapsed_.clusters_, popOutOpts);
		if (!popCollapse_->collapsed_.clusters_.empty()
				&& "" != popCollapse_->collapsed_.clusters_.front().expectsString) {
			MapStrStr refCompInfos;
			for (const auto & clus : popCollapse_->collapsed_.clusters_) {
				refCompInfos[clus.seqBase_.name_] = clus.expectsString;
			}
			table refCompTab(refCompInfos, VecStr { "read", "bestExpected" });
			refCompTab.outPutContents(
					TableIOOpts(
							OutOptions(
									njh::files::join(popDir.string(), "refCompInfos.tab.txt")),
							"\t", true));

			MapStrStr aaTypedInfos;
			for (const auto & clus : popCollapse_->collapsed_.clusters_) {
				std::string h_aaTyped = "";
				if(clus.meta_.containsMeta("h_AATyped")){
					h_aaTyped = clus.meta_.getMeta("h_AATyped");
				}
				aaTypedInfos[clus.seqBase_.seq_] = h_aaTyped;
			}
			table aaTypedTab(aaTypedInfos, VecStr { "seq", "h_AATyped" });
			aaTypedTab.outPutContents(
					TableIOOpts(
							OutOptions(
									njh::files::join(popDir.string(), "aaTyped.tab.txt")),
							"\t", true));


		}
		std::unordered_map<std::string, double> readTotals;
		SeqIOOptions inputPopClustersOpts(
									njh::files::join(popSubClusDir.string(), "inputClusters").string()
											+ inputOptions_.getOutExtension(), inputOptions_.outFormat_);
		inputPopClustersOpts.out_.overWriteFile_ = true;
		SeqOutput inputPopClusWriter(inputPopClustersOpts);

		inputPopClusWriter.openOut();
		for (const auto & clus : popCollapse_->collapsed_.clusters_) {
			for (const auto & subClus : clus.reads_) {
				readTotals[subClus->getOwnSampName()] += subClus->seqBase_.cnt_;

				MetaDataInName subClusMeta;
				bool hadMeta = false;
				if(MetaDataInName::nameHasMetaData(subClus->seqBase_.name_)){
					subClusMeta.processNameForMeta(subClus->seqBase_.name_, true);
					hadMeta = true;
				}
				auto writeCluster = subClus->seqBase_;
				subClusMeta.addMeta("TopClusterName", clus.seqBase_.name_);
				if(hadMeta){
					subClusMeta.resetMetaInName(writeCluster.name_);
				}else{
					subClusMeta.resetMetaInName(writeCluster.name_, writeCluster.name_.rfind("_f"));
				}
				inputPopClusWriter.write(writeCluster);
			}
		}
		table readNumsTab(readTotals, VecStr { "sample", "readTotal" });
		readNumsTab.sortTable("sample", false);
		readNumsTab.outPutContents(
				TableIOOpts(
						OutOptions(njh::files::join(popDir.string(), "readTotals.tab.txt")),
						"\t", true));
		if(dumpTable){
			printPopulationCollapseInfo(njh::files::make_path(popDir, "populationCluster.tab.txt.gz"));
		}
		popCollapse_ = nullptr;
	}
}

std::vector<seqInfo> SampleCollapseCollection::genOutPopSeqsPerSample() const{
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	std::vector<seqInfo> outseqs;
	for(const auto & seq : popCollapse_->collapsed_.clusters_){
		for(const auto & subSeq : seq.reads_){
			auto topSeqCopy = seq.seqBase_;
			topSeqCopy.name_ = subSeq->seqBase_.name_;
			//auto subSeqCopy = subSeq->seqBase_;
			auto sample = topSeqCopy.getOwnSampName();
			MetaDataInName subseqMeta;
			subseqMeta.addMeta("PopUID", seq.getStubName(true));
			subseqMeta.addMeta("sample", sample);
			subseqMeta.addMeta("readCount", subSeq->seqBase_.cnt_);
			subseqMeta.addMeta("p_name", popNames_.populationName_);
			if(nullptr != groupMetaData_){
				auto sampMeta = groupMetaData_->getMetaForSample(sample, getVectorOfMapKeys(groupMetaData_->groupData_));
				subseqMeta.addMeta(sampMeta, false);
			}
			subseqMeta.resetMetaInName(topSeqCopy.name_, topSeqCopy.name_.rfind("_f"));
			outseqs.emplace_back(topSeqCopy);
		}
	}
	return outseqs;
}

void SampleCollapseCollection::dumpPopulation(bool dumpTable) {
	dumpPopulation(populationOutputDir_, dumpTable);
}

void SampleCollapseCollection::loadInPreviousPop() {
	loadInPreviousPop(popNames_.samples_, populationOutputDir_);
}

void SampleCollapseCollection::loadInPreviousPop(const std::set<std::string> & samples){
	loadInPreviousPop(samples, populationOutputDir_);
}

void SampleCollapseCollection::loadInPreviousPop(const std::set<std::string> & samples, const bfs::path & popDir) {


	popCollapse_ = std::make_unique<collapse::populationCollapse>(
			popNames_.populationName_);

	table readNumsTab(
			njh::files::make_path(popDir,
					"readTotals.tab.txt").string(), "\t", true);
	std::unordered_map<std::string, sampInfo> sampInfos;
	for (const auto & row : readNumsTab.content_) {
		auto sampName = row[readNumsTab.getColPos("sample")];
		sampInfos[sampName] = sampInfo(sampName,
				njh::lexical_cast<double>(row[readNumsTab.getColPos("readTotal")]));
	}

	MapStrStr aaTyped;
	if (bfs::exists(njh::files::join(popDir.string(), "aaTyped.tab.txt"))) {
		table aaTypedTab(njh::files::join(popDir.string(), "aaTyped.tab.txt"),
				"\t", true);
		for (const auto & row : aaTypedTab.content_) {
			aaTyped[row[aaTypedTab.getColPos("seq")]] =
					row[aaTypedTab.getColPos("h_AATyped")];
		}
	}

	MapStrStr refCompInfos;
	if (bfs::exists(njh::files::join(popDir.string(), "refCompInfos.tab.txt"))) {
		table refCompTab(njh::files::join(popDir.string(), "refCompInfos.tab.txt"),
				"\t", true);
		for (const auto & row : refCompTab.content_) {
			refCompInfos[row[refCompTab.getColPos("read")]] =
					row[refCompTab.getColPos("bestExpected")];
		}
	}


	auto popInputClustersOpts = SeqIOOptions(
			njh::files::make_path(popDir,
					"clusters/inputClusters" + inputOptions_.getOutExtension()),
			inputOptions_.inFormat_, true);
	SeqInput inputReader(popInputClustersOpts);
	inputReader.openIn();
	std::unordered_map<std::string, std::vector<seqInfo>> inputPopClusters;
	seqInfo inputSeq;
	while(inputReader.readNextRead(inputSeq)){
		MetaDataInName inputMeta(inputSeq.name_);
		auto topClusterName = inputMeta.getMeta("TopClusterName");
		inputMeta.removeMeta("TopClusterName");
		if(inputMeta.meta_.size() == 0){
			MetaDataInName::removeMetaDataInName(inputSeq.name_);
		}else{
			inputMeta.resetMetaInName(inputSeq.name_);
		}
		inputPopClusters[topClusterName].emplace_back(inputSeq);
	}

	SeqIOOptions popInOpts = SeqIOOptions(getPopFinalHapsPath().string(),
			inputOptions_.inFormat_, true);
	SeqInput reader(popInOpts);
	reader.openIn();
	seqInfo seq;
	std::vector<sampleCluster> input;
	while (reader.readNextRead(seq)) {
		std::vector<seqInfo> subSeqs;
		std::set<std::string> subSamples;
//		auto subClustersPath = njh::files::make_path(popSubClusDir,
//				seq.name_ + inputOptions_.getOutExtension());
//		SeqIOOptions subClusInOpts = SeqIOOptions(subClustersPath.string(),
//				inputOptions_.inFormat_, true);
//		SeqInput subReader(subClusInOpts);
//		subReader.openIn();
//		seqInfo subSeq;
//		while (subReader.readNextRead(subSeq)) {
		for(auto & subSeq : inputPopClusters.at(seq.name_)){
			//a little hacky but has to be done for certain pipeline;
			std::string inputSampleName = subSeq.getOwnSampName();
			if(MetaDataInName::nameHasMetaData(subSeq.name_)){
				MetaDataInName meta(subSeq.name_);
				if(meta.containsMeta("samp")){
					inputSampleName = meta.getMeta("samp");
				}
			}
			if (njh::in(inputSampleName, samples)) {
				subSeq.cnt_ = subSeq.frac_
						* sampInfos.at(subSeq.getOwnSampName()).runReadCnt_;
				subSeqs.emplace_back(subSeq);
				subSamples.insert(subSeq.getOwnSampName());
				std::map<std::string, sampInfo> currentInfo { { subSeq.getOwnSampName(),
						sampInfos.at(subSeq.getOwnSampName()) } };
				input.emplace_back(sampleCluster(subSeq, currentInfo));
			}
		}
		if (!subSeqs.empty()) {
			std::map<std::string, sampInfo> currentInfos;
			for (const auto & samp : subSamples) {
				currentInfos[samp] = sampInfos[samp];
			}
			popCollapse_->collapsed_.clusters_.emplace_back(seq, subSeqs,
					currentInfos);
			popCollapse_->collapsed_.clusters_.back().updateSampInfosFracs();
			popCollapse_->collapsed_.clusters_.back().expectsString =
					refCompInfos[popCollapse_->collapsed_.clusters_.back().seqBase_.name_];
		}
	}
	popCollapse_->addInput(input);
	popCollapse_->updateCollapsedInfos();
	std::unordered_map<std::string, uint32_t> clusterTotals;
	for (const auto & clus : popCollapse_->collapsed_.clusters_) {
		for (const auto & subClus : clus.reads_) {
			++clusterTotals[subClus->getOwnSampName()];
		}
	}
	popCollapse_->collapsed_.info_.cois_.clear();
	for(const auto & sampleCounts :clusterTotals){
		popCollapse_->collapsed_.info_.updateCoi(sampleCounts.second);
	}

	for(auto & clus : popCollapse_->collapsed_.clusters_){
		clus.addMeta("h_AATyped", aaTyped[clus.seqBase_.seq_], true);
	}
}

void SampleCollapseCollection::renamePopWithSeqs(
		const std::vector<readObject> & otherPopSeqs, comparison allowableErrors) {
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	popCollapse_->renameToOtherPopNames(otherPopSeqs, allowableErrors);
}

void SampleCollapseCollection::addRefMetaToName(
		const std::vector<readObject> & otherPopSeqs, comparison allowableErrors) {
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	popCollapse_->addRefMetaToName(otherPopSeqs, allowableErrors);
}

void SampleCollapseCollection::comparePopToRefSeqs(
		const std::vector<readObject> & expectedSeqs, aligner & alignerObj) {
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	popCollapse_->collapsed_.checkAgainstExpected(expectedSeqs, alignerObj, false);
}


void SampleCollapseCollection::checkForPopCollapseThrow(
		const std::string & funcName) const {
	if (nullptr == popCollapse_) {
		std::stringstream ss;
		ss << funcName << ", error popCollapse_ not loaded\n";
		throw std::runtime_error { ss.str() };
	}
}


void SampleCollapseCollection::printPopulationCollapseInfo(const bfs::path& fileName)const {
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	auto popTab = genPopulationCollapseInfo();
	bool zip = njh::endsWith(fileName.string(), ".gz");
	popTab.outPutContents(TableIOOpts(OutOptions(fileName.string(), zip ? ".gz" : ".txt"), "\t", true));
}

table SampleCollapseCollection::genPopulationCollapseInfo() const {
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	VecStr header = toVecStr("h_popUID",
			populationCollapse::getPopInfoHeaderVec());
	//add gorup meta data if loaded
	if (groupMetaLoaded()) {
		for (const auto & group : groupMetaData_->groupData_) {
			addOtherVec(header,
					toVecStr("g_" + group.first + "_subGroupCounts",
							"g_" + group.first + "_subGroupFracs"));
		}
	}
	addOtherVec(header, toVecStr(
			sampleCluster::getPopHapInfoHeaderVec(), "bestExpected"));
	table ret(header);
	for (const auto& clus : popCollapse_->collapsed_.clusters_) {
		auto row = toVecStr(clus.getStubName(false),
				popCollapse_->getPopInfoVec());
		//add gorup meta data if loaded
		if(nullptr != groupMetaData_){
			std::vector<std::string> currentSamples;
			for(const auto & samp : clus.sampInfos()){;
				if(samp.second.numberOfClusters_ > 0){
					currentSamples.emplace_back(samp.first);
				}
			}
			auto groupPopInfos = groupMetaData_->getGroupPopInfos(currentSamples);
			for(const auto & info : groupPopInfos){
				addOtherVec(row, toVecStr(info.groupCountsStr(), info.groupFracsStr()));
			}
		}
		addOtherVec(row,toVecStr(clus.getPopHapInfoVec(popCollapse_->collapsed_.info_.totalReadCount_,
						popCollapse_->collapsed_.numOfReps()),
				clus.expectsString) );
		ret.addRow(row);
	}
	return ret;
}

void SampleCollapseCollection::printSampleCollapseInfo(const bfs::path& fileName, bool indexBySample){
	auto sampTab = genSampleCollapseInfo(popNames_.samples_);
	bool zip = njh::endsWith(fileName.string(), ".gz");
	if (zip && indexBySample) {
		//rows are already grouped by sample, the first column
		njh::BlockGzipOutputStream writer(fileName, false);
		writer << vectorToString(sampTab.columnNames_, "\t") << "\n";
		auto sampleCol = sampTab.getColPos("s_Sample");
		std::string currentSample;
		for (const auto & row : sampTab.content_) {
			if (row[sampleCol] != currentSample) {
				if (!currentSample.empty()) {
					writer.endBlock();
				}
				currentSample = row[sampleCol];
				writer.startBlock(currentSample);
			}
			writer << vectorToString(row, "\t") << "\n";
		}
		writer.closeBlocks();
	} else {
		sampTab.outPutContents(TableIOOpts(OutOptions(fileName.string(), zip ? ".gz" : ".txt"), "\t", true));
	}
}

void SampleCollapseCollection::printSampleClustersInfo(const bfs::path& fileName){
	njh::BlockGzipOutputStream writer(fileName, false);
	writer << njh::conToStr(VecStr{"s_Sample", "p_name", "c_status", "c_name", "c_ReadCnt", "c_frac", "c_RepCnt", "c_excludedReasons", "c_seq", "c_qual"}, "\t") << "\n";
	for (const auto & sampName : popNames_.samples_) {
		if(!keepSampleInfoInMemory_){
			if (sampleStates_.has(sampName) || bfs::exists(njh::files::make_path(masterOutputDir_, "samplesOutput", sampName))) {
				setUpSampleFromPrevious(sampName);
			} else {
				continue;
			}
		}
		std::shared_ptr<sampleCollapse> sampPtr;
		{
			std::lock_guard<std::mutex> lock(mut_);
			auto search = sampleCollapses_.find(sampName);
			if (sampleCollapses_.end() != search) {
				sampPtr = search->second;
			}
		}
		if (nullptr == sampPtr) {
			continue;
		}
		//samples left out of population clustering (as in genSampleCollapseInfo) have every row marked with why
		std::string sampleExcludedReason = getSampleExcludedReason(sampName);
		std::stringstream block;
		auto addRows = [&block, &sampName, &sampleExcludedReason, this](const std::vector<sampleCluster> & clusters, const std::string & status) {
			for (const auto & clus : clusters) {
				VecStr excludedReasons;
				if (clus.seqBase_.nameHasMetaData()) {
					MetaDataInName meta(clus.seqBase_.name_);
					for (const auto & m : meta.meta_) {
						if (njh::beginsWith(m.first, "Exclude")) {
							excludedReasons.emplace_back(m.first);
						}
					}
				}
				if (!sampleExcludedReason.empty()) {
					excludedReasons.emplace_back(sampleExcludedReason);
				}
				block << sampName
						<< "\t" << popNames_.populationName_
						<< "\t" << ("final" == status && !sampleExcludedReason.empty() ? std::string("sampleExcluded") : status)
						<< "\t" << clus.seqBase_.name_
						<< "\t" << clus.seqBase_.cnt_
						<< "\t" << clus.seqBase_.frac_
						<< "\t" << clus.numberOfRuns()
						<< "\t" << njh::conToStr(excludedReasons, ",")
						<< "\t" << clus.seqBase_.seq_
						<< "\t" << clus.seqBase_.getFastqQualString(SangerQualOffset) << "\n";
			}
		};
		addRows(sampPtr->collapsed_.clusters_, "final");
		addRows(sampPtr->excluded_.clusters_, "excluded");
		if (!block.str().empty()) {
			writer.writeBlock(sampName, block.str());
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampName);
		}
	}
	writer.closeBlocks();
}

pmo::PortableMicrohaplotypeObject SampleCollapseCollection::genMinimumPMO(const MinimumPmoPars & pars) const {
	TableReader reader(TableIOOpts(InOptions(getSampInfoPath()), "\t", true));
	const auto sampleCol = reader.header_.getColPos("s_Sample");
	const auto popUidCol = reader.header_.getColPos("h_popUID");
	const auto seqCol = reader.header_.getColPos("h_Consensus");
	const auto readCntCol = reader.header_.getColPos("c_ReadCnt");

	std::map<std::string, std::string> seqByPopUid;
	std::map<std::string, std::map<std::string, double>> readsBySampleBySeq;
	VecStr row;
	while (reader.getNextRow(row)) {
		seqByPopUid[row[popUidCol]] = row[seqCol];
		readsBySampleBySeq[row[sampleCol]][row[seqCol]] += njh::StrToNumConverter::stoToNum<double>(row[readCntCol]);
	}

	pmo::PortableMicrohaplotypeObject ret;
	auto today = njh::getCurrentDate();
	ret.pmo_header_.pmo_version_ = pmo::PMO_SCHEMA_VERSION;
	ret.pmo_header_.creation_date_ = today.substr(0, today.find('_'));
	pmo::PmoGenerationMethod generationMethod;
	generationMethod.program_name_ = pars.programName_;
	generationMethod.program_version_ = pars.programVersion_;
	ret.pmo_header_.generation_method_ = generationMethod;

	pmo::TargetInfo target;
	target.target_name_ = popNames_.populationName_;
	target.forward_primer_.seq_ = pars.forwardPrimer_;
	target.reverse_primer_.seq_ = pars.reversePrimer_;
	if (pars.fakePrimers_) {
		target.target_attributes_ = VecStr{pmo::PMO_FAKE_PRIMERS_ATTRIBUTE};
	}
	ret.target_info_.emplace_back(target);

	pmo::ReactionInfo reaction;
	reaction.reaction_name_ = "full";
	reaction.panel_targets_.emplace_back(0);
	pmo::PanelInfo panel;
	panel.panel_name_ = pars.panelName_.empty() ? popNames_.populationName_ : pars.panelName_;
	panel.reactions_.emplace_back(reaction);
	ret.panel_info_.emplace_back(panel);

	//one representative per sequence, in population order
	pmo::RepresentativeMicrohaplotypesForTarget representatives;
	representatives.target_id_ = 0;
	std::unordered_map<std::string, uint32_t> mhapIdBySeq;
	for (const auto & popUid : seqByPopUid) {
		if (!njh::in(popUid.second, mhapIdBySeq)) {
			mhapIdBySeq[popUid.second] = representatives.microhaplotypes_.size();
			pmo::RepresentativeMicrohaplotype mhap;
			mhap.seq_ = popUid.second;
			mhap.microhaplotype_name_ = popUid.first;
			representatives.microhaplotypes_.emplace_back(mhap);
		}
	}
	ret.representative_microhaplotypes_.targets_.emplace_back(representatives);

	pmo::DetectedMicrohaplotypes detected;
	for (const auto & sample : popNames_.samples_) {
		const uint32_t sampleId = ret.library_sample_info_.size();
		pmo::SpecimenInfo specimen;
		specimen.specimen_name_ = sample;
		ret.specimen_info_.emplace_back(specimen);
		pmo::LibrarySampleInfo library;
		library.library_sample_name_ = sample;
		library.specimen_id_ = sampleId;
		library.panel_id_ = 0;
		ret.library_sample_info_.emplace_back(library);

		auto sampleReads = readsBySampleBySeq.find(sample);
		if (readsBySampleBySeq.end() == sampleReads) {
			continue;
		}
		std::map<uint32_t, uint32_t> readsByMhapId;
		for (const auto & seqReads : sampleReads->second) {
			readsByMhapId[mhapIdBySeq.at(seqReads.first)] = static_cast<uint32_t>(std::round(seqReads.second));
		}
		pmo::DetectedMicrohaplotypesForTarget targetResult;
		targetResult.mhaps_target_id_ = 0;
		for (const auto & mhapReads : readsByMhapId) {
			pmo::MicrohaplotypeForTarget mhap;
			mhap.mhap_id_ = mhapReads.first;
			mhap.reads_ = mhapReads.second;
			targetResult.mhaps_.emplace_back(mhap);
		}
		pmo::DetectedMicrohaplotypesForSample sampleResult;
		sampleResult.library_sample_id_ = sampleId;
		sampleResult.target_results_.emplace_back(targetResult);
		detected.library_samples_.emplace_back(sampleResult);
	}
	ret.detected_microhaplotypes_.emplace_back(detected);
	ret.validate();
	return ret;
}

void SampleCollapseCollection::writeMinimumPMO(const bfs::path & fileName, const MinimumPmoPars & pars) const {
	OutOptions outOpts(fileName, njh::endsWith(fileName.string(), ".gz") ? ".gz" : ".json");
	outOpts.overWriteFile_ = true;
	pmo::writePmo(genMinimumPMO(pars), outOpts);
}

void SampleCollapseCollection::printSampleInputClusters(const bfs::path& fileName){
	njh::BlockGzipOutputStream writer(fileName, false);
	for (const auto & sampName : popNames_.samples_) {
		auto state = getCurrentSampleState(sampName);
		std::string text;
		if (state.finalInputClusters_) {
			text += *state.finalInputClusters_;
		}
		if (state.excludedInputClusters_) {
			text += *state.excludedInputClusters_;
		}
		if (!text.empty()) {
			writer.writeBlock(sampName, text);
		}
	}
	writer.closeBlocks();
}

SampleState SampleCollapseCollection::getCurrentSampleState(const std::string & sampleName) {
	if (keepSampleInfoInMemory_) {
		std::shared_ptr<sampleCollapse> sampPtr;
		{
			std::lock_guard<std::mutex> lock(mut_);
			auto search = sampleCollapses_.find(sampleName);
			if (sampleCollapses_.end() != search) {
				sampPtr = search->second;
			}
		}
		return nullptr == sampPtr ? SampleState{} : createSampleState(*sampPtr);
	}
	if (storeSampleStatesInMemory_) {
		auto stored = sampleStates_.get(sampleName);
		if (stored) {
			return *stored;
		}
	}
	return readSampleStateFromDisk(sampleName);
}




void SampleCollapseCollection::printAllSubClusterInfo(const OutOptions& outOpts, bool skipExcludeReadCntCutOff) {
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	OutputStream allSubClusterInfo(outOpts);
	uint32_t maxRunCount = 0;
	std::set<std::string> allMetaFields;
	for (const auto & sampName : popNames_.samples_) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampName);
		}
		if (!getSampleExcludedReason(sampName).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(sampName);
			}
			continue;
		}
		for(const auto & excluded : sampleCollapses_.at(sampName)->excluded_.clusters_){
			if(MetaDataInName::nameHasMetaData(excluded.seqBase_.name_)){
				MetaDataInName excmeta(excluded.seqBase_.name_);
				for(const auto & mf : excmeta.meta_){
					allMetaFields.emplace(mf.first);
				}
			}
		}
		for(const auto & collapsed : sampleCollapses_.at(sampName)->collapsed_.clusters_){
			if(MetaDataInName::nameHasMetaData(collapsed.seqBase_.name_)){
				MetaDataInName excmeta(collapsed.seqBase_.name_);
				for(const auto & mf : excmeta.meta_){
					allMetaFields.emplace(mf.first);
				}
			}
		}
		if (maxRunCount
				< sampleCollapses_.at(sampName)->collapsed_.info_.infos_.size()) {
			maxRunCount =
					sampleCollapses_.at(sampName)->collapsed_.info_.infos_.size();
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampName);
		}
	}
	std::string delim = "\t";
	allSubClusterInfo << "s_name";
	allSubClusterInfo << delim << "h_PopUID";
	allSubClusterInfo << delim << "c_Name";
	allSubClusterInfo << delim << "c_ReadCnt";
	allSubClusterInfo << delim << "c_RunCnt";
	allSubClusterInfo << delim << "c_seq";
	allSubClusterInfo << delim << "c_ClusterCnt";
	allSubClusterInfo << delim << "c_IncludedInFinalAnalysis";
	allSubClusterInfo << delim << "c_bestExpected";

	for(const auto & mf : allMetaFields){
		allSubClusterInfo << delim << "c_" << mf;
	}
	for(const auto runNum : iter::range<uint32_t>(1, maxRunCount + 1)){
		allSubClusterInfo << delim << "R" << runNum << "_Name";
		allSubClusterInfo << delim << "R" << runNum << "_ReadCnt";
		allSubClusterInfo << delim << "R" << runNum << "_RepTotalCnt";
	}

	allSubClusterInfo << std::endl;
	for (const auto& sampName : popNames_.samples_) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampName);
		}
		if (!getSampleExcludedReason(sampName).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(sampName);
			}
			continue;
		}
		auto sampPtr = sampleCollapses_.at(sampName);
		for (const auto clusPos : iter::range(sampPtr->collapsed_.clusters_.size())) {
			const auto & clus = sampPtr->collapsed_.clusters_[clusPos];
			allSubClusterInfo  << sampName
					<< delim << popCollapse_->collapsed_.clusters_[popCollapse_->collapsed_.subClustersPositions_.at(
							clus.getStubName(true))].seqBase_.name_;
			allSubClusterInfo
						<< delim << clus.seqBase_.name_
						<< delim << clus.seqBase_.cnt_
						<< delim << clus.numberOfRuns()
						<< delim << clus.seqBase_.seq_
						<< delim << clus.reads_.size();
			allSubClusterInfo << delim << "TRUE";
			allSubClusterInfo << delim << clus.expectsString;
			MetaDataInName seqMeta;
			if(MetaDataInName::nameHasMetaData(clus.seqBase_.name_)){
				seqMeta = MetaDataInName(clus.seqBase_.name_);
			}
			for(const auto & mField : allMetaFields){
				allSubClusterInfo << delim;
				if(seqMeta.containsMeta(mField)){
					allSubClusterInfo << seqMeta.getMeta(mField);
				}else{
					allSubClusterInfo << "NA";
				}
			}
			for (const auto &info : sampPtr->input_.info_.infos_) {
				allSubClusterInfo << delim;
				auto search = clus.sampInfos().find(info.first);
				if (search == clus.sampInfos().end() || search->second.readCnt_ == 0) {
					allSubClusterInfo << info.first;
					allSubClusterInfo << delim << 0;
					allSubClusterInfo << delim << info.second.runReadCnt_;
				} else {
					allSubClusterInfo << info.first;
					allSubClusterInfo << delim << clus.sampInfos().at(info.first).readCnt_;
					allSubClusterInfo << delim << info.second.runReadCnt_;
				}
			}
			if(clus.sampInfos().size() < maxRunCount){
				for(uint32_t i = 0; i < maxRunCount - clus.sampInfos().size(); ++i){
					allSubClusterInfo << delim << delim << delim;
				}
			}
			allSubClusterInfo << std::endl;
		}
		for (const auto clusPos : iter::range(sampPtr->excluded_.clusters_.size())) {
			const auto & clus = sampPtr->excluded_.clusters_[clusPos];

			{
				MetaDataInName seqMeta;
				if(MetaDataInName::nameHasMetaData(clus.seqBase_.name_)){
					seqMeta = MetaDataInName(clus.seqBase_.name_);
				}
				if(skipExcludeReadCntCutOff && seqMeta.containsMeta("ExcludeFailedReadCutOff")){
					continue;
				}
			}
			allSubClusterInfo  << sampName
					;
			std::string matchingPopName;
			for(const auto & pop : popCollapse_->collapsed_.clusters_){
				if(pop.seqBase_.seq_ == clus.seqBase_.seq_){
					matchingPopName = pop.seqBase_.name_;
				}
			}
			allSubClusterInfo << delim << matchingPopName;

			allSubClusterInfo
						<< delim << clus.seqBase_.name_
						<< delim << clus.seqBase_.cnt_
						<< delim << clus.numberOfRuns()
						<< delim << clus.seqBase_.seq_
						<< delim << clus.reads_.size();
			allSubClusterInfo << delim << "FALSE";
			allSubClusterInfo << delim << clus.expectsString;
			MetaDataInName seqMeta;
			if(MetaDataInName::nameHasMetaData(clus.seqBase_.name_)){
				seqMeta = MetaDataInName(clus.seqBase_.name_);
			}
			for(const auto & mField : allMetaFields){
				allSubClusterInfo << delim;
				if(seqMeta.containsMeta(mField)){
					allSubClusterInfo << seqMeta.getMeta(mField);
				}else{
					allSubClusterInfo << "NA";
				}
			}
			for (const auto &info : sampPtr->input_.info_.infos_) {
				allSubClusterInfo << delim;
				auto search = clus.sampInfos().find(info.first);
				if (search == clus.sampInfos().end() || search->second.readCnt_ == 0) {
					allSubClusterInfo << info.first;
					allSubClusterInfo << delim << 0;
					allSubClusterInfo << delim << info.second.runReadCnt_;
				} else {
					allSubClusterInfo << info.first;
					allSubClusterInfo << delim << clus.sampInfos().at(info.first).readCnt_;
					allSubClusterInfo << delim << info.second.runReadCnt_;
				}
			}
			if(clus.sampInfos().size() < maxRunCount){
				for(uint32_t i = 0; i < maxRunCount - clus.sampInfos().size(); ++i){
					allSubClusterInfo << delim << delim << delim;
				}
			}
			allSubClusterInfo << std::endl;
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampName);
		}
	}
}

table SampleCollapseCollection::genSampleCollapseInfo(
		const std::set<std::string> & samples) {
	/**@todo currently a hot mess below, still needs to be redone, just left over code from the old days
	 *
	 */
	checkForPopCollapseThrow(__PRETTY_FUNCTION__);
	std::string delim = "\t";
	bool checkingExpected = true;
	uint32_t maxRunCount = 1;
	std::vector<VecStr> rows;
	for (const auto& sampName : samples) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampName);
		}
		if (!getSampleExcludedReason(sampName).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(sampName);
			}
			continue;
		}
		if (maxRunCount
				< sampleCollapses_.at(sampName)->collapsed_.info_.infos_.size()) {
			maxRunCount =
					sampleCollapses_.at(sampName)->collapsed_.info_.infos_.size();
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampName);
		}
	}

	//the population cluster columns are the same for every sample cluster in a population cluster, so they're made once per population cluster
	std::unordered_map<uint32_t, std::string> popInfoByPopPos;
	for (const auto& sampName : samples) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampName);
		}
		if (!getSampleExcludedReason(sampName).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(sampName);
			}
			continue;
		}
		for (const auto clusPos : iter::range(
				sampleCollapses_.at(sampName)->collapsed_.clusters_.size())) {

			const auto & clus =
					sampleCollapses_.at(sampName)->collapsed_.clusters_[clusPos];

			auto popPos = popCollapse_->collapsed_.subClustersPositions_.at(clus.getStubName(true));
			auto popInfo = popInfoByPopPos.find(popPos);
			if (popInfoByPopPos.end() == popInfo) {
				popInfo = popInfoByPopPos.emplace(popPos,
						popCollapse_->collapsed_.clusters_[popPos].getPopInfo(
								popCollapse_->collapsed_.info_.totalReadCount_,
								popCollapse_->collapsed_.info_.numberOfClusters_,
								popCollapse_->collapsed_.info_.infos_.size(), delim)).first;
			}

			std::stringstream rowStream;
			rowStream  << sampName
					<< delim << popCollapse_->populationName_
					<< delim << popInfo->second
							<< delim << sampleCollapses_.at(sampName)->getSimpleSampInfo(delim);
			if(nullptr != groupMetaData_){
				for(const auto & group : groupMetaData_->groupData_){
					rowStream << delim << group.second->getGroupForSample(sampName);
				}
			}

			rowStream << delim << clusPos
							<< delim << clus.seqBase_.name_
							<< delim << clus.getClusterInfo(delim)
							<< delim << clus.getRepsInfo(
							sampleCollapses_.at(sampName)->input_.info_.infos_,
							sampleCollapses_.at(sampName)->excluded_.info_.infos_,
							sampleCollapses_.at(sampName)->collapsed_.info_.infos_,
							maxRunCount,
							checkingExpected, delim);
			// std::cout << __FILE__ << " " << __LINE__ << std::endl;

			// std::cout << __FILE__ << " " << __LINE__ << std::endl;
			rows.emplace_back(tokenizeString(rowStream.str(), delim, true));
			// std::cout << __PRETTY_FUNCTION__ << " " << __FILE__ << " " << __LINE__ << std::endl;
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampName);
		}
	}
	std::stringstream headerStream;
	headerStream << "s_Sample"
			<< delim << "p_name"
			<< delim << sampleCluster::getPopInfoHeader(delim)
			<< delim << collapse::sampleCollapse::getSimpleSampInfoHeader(delim);
	if(nullptr != groupMetaData_){
		for(const auto & group : groupMetaData_->groupData_){
			headerStream << delim << "s_" << group.first;
		}
	}
	headerStream << delim << "c_clusterID"
			<< delim << "c_name"
			<< delim << sampleCluster::getClusterInfoHeader(delim) << delim
			<< sampleCluster::getRepsInfoHeader(maxRunCount, checkingExpected, delim);

	// std::cout << __PRETTY_FUNCTION__ << " " << __FILE__ << " " << __LINE__ << std::endl;
	table ret(tokenizeString(headerStream.str(), delim));
	// std::cout << __PRETTY_FUNCTION__ << " " << __FILE__ << " " << __LINE__ << std::endl;

	ret.addRows(rows);
	// std::cout << __PRETTY_FUNCTION__ << " " << __FILE__ << " " << __LINE__ << std::endl;

	return ret;
}

void SampleCollapseCollection::symlinkInSampleFinals() const {
	auto finalDir = njh::files::make_path(masterOutputDir_, "final");
	njh::files::makeDir(njh::files::MkdirPar(finalDir.string(), true));
	for (const auto & samp : popNames_.samples_) {
		auto sampFinalHapFile = getSampleFinalHapsPath(samp);
		if(bfs::exists(sampFinalHapFile)){
			bfs::create_symlink(bfs::relative(sampFinalHapFile, finalDir), njh::files::make_path(finalDir, sampFinalHapFile.filename()));
		}
	}
}

bool SampleCollapseCollection::groupMetaLoaded() const{
	return nullptr != groupMetaData_;
}

void SampleCollapseCollection::createGroupInfoFiles(){
	if(nullptr != groupMetaData_){
		auto groupsTopDir = njh::files::make_path(masterOutputDir_, "groups");
		njh::files::makeDir(njh::files::MkdirPar(groupsTopDir.string(), true));
		std::ofstream groupMetaJsonFile;
		openTextFile(groupMetaJsonFile,
				njh::files::make_path(groupsTopDir, "groupMetaData.json").string(),
				".json", false, true);
		groupMetaJsonFile << groupMetaData_->toJson() << std::endl;
		for(const auto & group : groupMetaData_->groupData_){
			auto mainGroupDir = njh::files::make_path(groupsTopDir, group.first);
			njh::files::makeDir(njh::files::MkdirPar(mainGroupDir.string(), true));
			std::unordered_map<std::string, table> popTabs;
			std::unordered_map<std::string, table> sampTabs;
			std::unordered_map<std::string, table> hapIdTabs;


			for(const auto & subGroup : group.second->subGroupToSamples_){
				loadInPreviousPop(subGroup.second);
				popTabs[subGroup.first] = genPopulationCollapseInfo();
				sampTabs[subGroup.first] = genSampleCollapseInfo(subGroup.second);
				hapIdTabs[subGroup.first] = genHapIdTable(subGroup.second);
				popCollapse_ = nullptr;
			}

			std::unordered_map<std::string, VecStr> popUids;
			for(const auto & pop : popTabs){
				popUids[pop.first] = pop.second.getColumnLevels("h_popUID");
			}
			std::unordered_map<std::string, VecStr> uniquePopUids;
			for(const auto & popUid : popUids){
				for(const auto & uid : popUid.second){
					bool unique = true;
					for(const auto & otherUid : popUids){
						if(popUid.first != otherUid.first){
							if(njh::in(uid, otherUid.second)){
								unique = false;
								break;
							}
						}
					}
					if(unique){
						uniquePopUids[popUid.first].emplace_back(uid);
					}
				}
			}
			for(auto & popTab : popTabs){
				popTab.second.addColumn({group.first + ":" + popTab.first}, "g_GroupName");
				popTab.second.addColumn({njh::conToStr(uniquePopUids[popTab.first])}, "g_hapsFoundOnlyInThisGroup");
				popTab.second.addColumn({estd::to_string(uniquePopUids[popTab.first].size())}, "p_TotalUniqueHaplotypes");
			}
			for(auto & sampTab : sampTabs){
				auto currentHeader = sampTab.second.columnNames_;
				sampTab.second.addColumn({group.first + ":" + sampTab.first}, "g_GroupName");
				removeElement(currentHeader, std::string("s_Sample"));
				VecStr outHeader{"s_Sample", "g_GroupName"};
				addOtherVec(outHeader, currentHeader);
				sampTab.second = sampTab.second.getColumns(outHeader);
			}
			VecStr groupInfoColNames { "g_GroupName", "p_TotalInputReadCnt",
					"p_TotalInputClusterCnt", "p_TotalPopulationSampCnt",
					"p_TotalHaplotypes", "p_TotalUniqueHaplotypes", "p_ExpectedHeterozygosity",
					"p_meanCoi", "p_medianCoi", "p_minCoi",
					"p_maxCoi", "g_hapsFoundOnlyInThisGroup"};
			//info on all the sub groups
			table outTab(groupInfoColNames);

			for(const auto & popTab : popTabs){
				auto subGroupDir = njh::files::make_path(mainGroupDir, popTab.first);
				njh::files::makeDir(njh::files::MkdirPar(subGroupDir.string()));
				popTab.second.outPutContents(TableIOOpts(OutOptions(njh::files::make_path(subGroupDir,"popFile.tab.txt.gz")), "\t", true));
				sampTabs.at(popTab.first).outPutContents(TableIOOpts(OutOptions(njh::files::make_path(subGroupDir,"sampFile.tab.txt.gz")), "\t", true));
				hapIdTabs.at(popTab.first).outPutContents(TableIOOpts(OutOptions(njh::files::make_path(subGroupDir,"hapIdTable.tab.txt.gz")), "\t", true));
				std::ofstream subGroupMetaJsonFile;
				openTextFile(subGroupMetaJsonFile,
						njh::files::make_path(subGroupDir, "subGroupNamesData.json").string(),
						".json", false, true);
				auto popNames = popTab.second.getColumn("h_popUID");
				auto sampNames = sampTabs.at(popTab.first).getColumnLevels("s_Name");
				Json::Value nameMetaData;
				nameMetaData["popUIDs"] = njh::json::toJson(popNames);
				nameMetaData["sampNames"] = njh::json::toJson(sampNames);
				subGroupMetaJsonFile << nameMetaData << std::endl;
				outTab.rbind(popTab.second.getColumns(groupInfoColNames), false);
			}
			outTab = outTab.getUniqueRows();
			outTab.sortTable("g_GroupName", false);
			outTab.outPutContents(TableIOOpts(OutOptions(njh::files::make_path(mainGroupDir,"groupInfo.tab.txt.gz")), "\t", true));
		}

		bool verbose = false;
		if(verbose){
			std::cout << "Missing meta data for the following samples:" << std::endl;
			std::cout << njh::conToStr(groupMetaData_->missingMetaForSamples_, "\n") << std::endl;
			std::cout << "Missing clustering data for the following samples:" << std::endl;
			std::cout << njh::conToStr(groupMetaData_->missingSamples_, "\n") << std::endl;
		}
	}
}

void SampleCollapseCollection::outputRepAgreementInfo() {
	bfs::path sampRepInfoDir = njh::files::makeDir(masterOutputDir_.string(),
			njh::files::MkdirPar("sampRepAgreementInfo", true));
	table rmseTab(VecStr { "sampleName", "RMSE" });
	table repInfoTab(
			VecStr { "sampleName", "clusterName", "repName", "fraction" });
	for (const auto & sampleName : popNames_.samples_) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(sampleName);
		}
		if (!getSampleExcludedReason(sampleName).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(sampleName);
			}
			continue;
		}
		auto & samp = *(sampleCollapses_.at(sampleName));
		auto repInfoforSample = samp.collapsed_.getReplicateInfo();
		for (const auto & row : repInfoforSample.content_) {
			VecStr addingRow { sampleName };
			addOtherVec(addingRow, row);
			repInfoTab.content_.emplace_back(addingRow);
		}
		if (!samp.collapsed_.clusters_.empty()) {
			rmseTab.content_.emplace_back(
					toVecStr(sampleName, samp.collapsed_.getRMSE()));
		}
		if(!keepSampleInfoInMemory_){
			clearSample(sampleName);
		}
	}
	repInfoTab.outPutContents(
			TableIOOpts(
					OutOptions(sampRepInfoDir.string() + "replicatesFractions", ".tab.txt"), "\t",
					repInfoTab.hasHeader_));
	rmseTab.sortTable("RMSE", true);
	rmseTab.outPutContents(
			TableIOOpts(OutOptions(sampRepInfoDir.string() + "RMSE.tab.txt", ".tab.txt"), "\t",
					rmseTab.hasHeader_));
}


double SampleCollapseCollection::estimateNumberOfStrains(const std::set<std::string> & samples){
	/**@todo check to see if previous pop has already been loaded with these samples, can avoid loading again */

	loadInPreviousPop(samples);
	uint32_t numOfSingletons = 0;
	uint32_t numOfDoublets = 0;
	double totalNum = popCollapse_->collapsed_.clusters_.size();
	for(const auto & clus : popCollapse_->collapsed_.clusters_){
		if(1 == clus.numberOfRuns()){
			++numOfSingletons;
		}else if (2 == clus.numberOfRuns()){
			++numOfDoublets;
		}
	}
	if(0 == numOfSingletons){
		numOfSingletons = 1;
	}
	if(0 == numOfDoublets){
		numOfDoublets = 1;
	}
	//double variance = numOfDoublets * (std::pow(numOfSingletons/(numOfDoublets * 4.0), 4) + std::pow(numOfSingletons/(numOfDoublets), 3),std::pow(numOfSingletons/(numOfDoublets * 2.0), 2) );
	return totalNum + std::pow(numOfSingletons,2.0)/(2.0 * numOfDoublets);
}

double SampleCollapseCollection::calculatePIE(const std::set<std::string> & samples){
	/**@todo check to see if previous pop has already been loaded with these samples, can avoid loading again */
	loadInPreviousPop(samples);
	double sum = 0;
	for(const auto & clus : popCollapse_->collapsed_.clusters_){
		sum += clus.numberOfRuns() * (clus.numberOfRuns() - 1);
	}
	//original measure of dominace
	//double numOfSamples = len(samples);
	double dominance = sum/(len(samples) * (len(samples ) - 1));
	return 1 - dominance;
}


void SampleCollapseCollection::createCoreJsonFile() const{
	auto coreJson = toJsonCore();
	std::ofstream outCoreJsonFile;
	OutOptions outOpts(njh::files::make_path(masterOutputDir_, "coreInfo.json"));
	outOpts.overWriteFile_ = true;
	openTextFile(outCoreJsonFile, outOpts);
	outCoreJsonFile << coreJson << std::endl;
}

Json::Value SampleCollapseCollection::toJsonCore() const{
	Json::Value ret;
	ret["inputOptions_"] = njh::json::toJson(inputOptions_);
	ret["masterInputDir_"] = njh::json::toJson(njh::files::normalize(masterInputDir_));
	ret["masterOutputDir_"] = njh::json::toJson(njh::files::normalize(masterOutputDir_));
	ret["samplesOutputDir_"] = njh::json::toJson(njh::files::normalize(samplesOutputDir_));
	ret["populationOutputDir_"] = njh::json::toJson(njh::files::normalize(populationOutputDir_));
	ret["popNames_"] = njh::json::toJson(popNames_);
	ret["passingSamples_"] = njh::json::toJson(passingSamples_);
	ret["lowRepCntSamples_"] = njh::json::toJson(lowRepCntSamples_);
	ret["otherExcludedSamples_"] = njh::json::toJson(otherExcludedSamples_);
	ret["preFiltCutOffs_"] = njh::json::toJson(preFiltCutOffs_);
	return ret;
}


table SampleCollapseCollection::genHapIdTable(){
	return genHapIdTable(popNames_.samples_);
}

table SampleCollapseCollection::genHapIdTable(const std::set<std::string> & samples){

	if(nullptr == popCollapse_){
		loadInPreviousPop(samples);
	}
	VecStr popUidNames;
	for(const auto & clus : popCollapse_->collapsed_.clusters_){
		popUidNames.emplace_back(clus.getStubName(true));
	}
	njh::sort(popUidNames);
	std::vector<std::vector<std::string>> inputContent = std::vector<std::vector<std::string>>{popUidNames.size(), std::vector<std::string>{}};
	for(const auto popPos : iter::range(popUidNames.size())){
		inputContent[popPos].emplace_back(popUidNames[popPos]);
	}
	table ret(inputContent, VecStr{"#PopUID"});
	for (const auto & samp : samples) {
		if(!keepSampleInfoInMemory_){
			setUpSampleFromPrevious(samp);
		}
		if (!getSampleExcludedReason(samp).empty()) {
			if(!keepSampleInfoInMemory_){
				clearSample(samp);
			}
			continue;
		}
		std::unordered_map<std::string, double> popUidToFrac;
		for (const auto clusPos : iter::range(
				sampleCollapses_.at(samp)->collapsed_.clusters_.size())) {
			const auto & clus =
					sampleCollapses_.at(samp)->collapsed_.clusters_[clusPos];
			auto popUid = popCollapse_->collapsed_.clusters_[popCollapse_->collapsed_.subClustersPositions_.at(
										clus.getStubName(true))].getStubName(true);
			popUidToFrac[popUid] = clus.seqBase_.frac_;
		}
		VecStr addingCol;
		for(const auto & pop : popUidNames){
			auto search = popUidToFrac.find(pop);
			if(popUidToFrac.end() != search){
				addingCol.emplace_back(estd::to_string(search->second));
			}else{
				addingCol.emplace_back("0");
			}
		}
		ret.addColumn(addingCol, samp);
		if(!keepSampleInfoInMemory_){
			clearSample(samp);
		}
	}
	return ret;
}

void SampleCollapseCollection::excludeOnFrac(const std::string & sampleName,
		const std::unordered_map<std::string, double> & customCutOffsMap,
		bool fracExcludeOnlyInFinalAverageFrac) {
	checkForSampleThrow(__PRETTY_FUNCTION__, sampleName);
	if (fracExcludeOnlyInFinalAverageFrac) {
		getSampleCollapse(sampleName)->excludeFraction(
				customCutOffsMap.at(sampleName), true);
	} else {
		getSampleCollapse(sampleName)->excludeFractionAnyRep(
				customCutOffsMap.at(sampleName), true);
	}
}

void SampleCollapseCollection::writeChimeraScores(const bfs::path & fnp, bool overWrite) const {
	if (chimeraScores_.columnNames_.empty()) {
		return;
	}
	auto outOpts = TableIOOpts::genTabFileOut(fnp, true);
	outOpts.out_.overWriteFile_ = overWrite;
	chimeraScores_.outPutContents(outOpts);
}

}  // namespace collapse
}  // namespace njhseq
