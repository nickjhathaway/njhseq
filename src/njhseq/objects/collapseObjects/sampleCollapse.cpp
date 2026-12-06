
//
//  sampleCollapse.cpp
//
//  Created by Nicholas Hathaway on 12/31/13.
//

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

#include "sampleCollapse.hpp"
#include <unordered_set>

namespace njhseq {
namespace collapse {



sampleCollapse::sampleCollapse(const std::vector<std::vector<njhseq::cluster>> &inputClusters,
               const std::string &sampName, uint32_t freqCutOff): sampName_(sampName) {
  // uint32_t lowFreqCount = 0;
  std::map<std::string, double> allSampCounts;
  for (auto &reads : inputClusters) {
  	//clusterVec::allSetFractionClusters(reads);
    for(const auto & read : reads){
    	allSampCounts[read.getOwnSampName()] += read.seqBase_.cnt_;
    }
  }
  std::map<std::string, sampInfo> allSampInfos;
  for(const auto & sCount : allSampCounts){
  	allSampInfos[sCount.first] = sampInfo(sCount.first, sCount.second);
  }

	std::vector<sampleCluster> sampleClusterReads;

  for (const auto &reads : inputClusters) {
  	for(const auto & read : reads){
  		sampleClusterReads.emplace_back(read,allSampInfos);
  	}
  }

	addOtherVec(input_.clusters_, sampleClusterReads);

	for (auto & seq : sampleClusterReads) {
		if (seq.seqBase_.cnt_ > freqCutOff) {
			collapsed_.clusters_.emplace_back(seq);
		} else {
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(seq.seqBase_.name_)){
				filteredMeta = MetaDataInName(seq.seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeFailedReadCutOff", "TRUE");
			if (seq.seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			seq.seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(seq);
			// ++lowFreqCount;
		}
	}
	updateInitialInfos();
	updateCollapsedInfos();
}

void sampleCollapse::updateExclusionInfos() {
	excluded_.setSetInfo();
	sampleCluster::updateAllClusters(excluded_.clusters_, input_.info_.infos_);
}
// update the initial infos
void sampleCollapse::updateInitialInfos() {
  input_.setSetInfo();
}
// update the collapsed infos
void sampleCollapse::updateCollapsedInfos() {
	// std::cout << __FILE__ << " " << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
  collapsed_.setSetInfo();
  // std::cout << __FILE__ << " " << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
  sampleCluster::updateAllClusters(collapsed_.clusters_, collapsed_.info_.infos_);
	// std::cout << __FILE__ << " " << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
}

void sampleCollapse::updateAfterExclustion() {
	// std::cout << __FILE__ << " " << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
	updateExclusionInfos();
	// std::cout << __FILE__ << " " << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
	updateCollapsedInfos();
	// std::cout << __FILE__ << " " << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;

}


void sampleCollapse::cluster(const collapser &collapserObj,
		CollapseIterations iteratorMap, const std::string &sortBy,
		aligner &alignerObj) {
	// std::cout <<"clus 1 " << std::endl;
	collapsed_.clusters_ = collapserObj.runClustering(collapsed_.clusters_,
			iteratorMap, alignerObj);
	// std::cout <<"clus 2 " << std::endl;
}

void sampleCollapse::collapseLowFreqOneOffs(double lowFreqMultiplier,
		aligner &alignerObj, const collapser &collapserObj) {
	collapsed_.clusters_ = collapserObj.collapseLowFreqOneOffs(collapsed_.clusters_,
			lowFreqMultiplier, alignerObj);
}




// excludes
void sampleCollapse::excludeChimeras(bool update) {
  for (auto &clus : collapsed_.clusters_) {
    if (clus.isClusterAtLeastHalfChimeric()) {
      clus.seqBase_.markAsChimeric();
      clus.remove = true;
    }
  }

  uint32_t chimeraNum = 0;
  //collapsed_.clusters_ = readVecSplitter::splitVectorOnRemoveAdd(
  //    collapsed_.clusters_, excluded_.clusters_, chimeraNum, "none", false);
	std::function<bool(const sampleCluster&)> check_if_chimeric_func = [](const sampleCluster & clus){ return clus.seqBase_.isChimeric();};
  collapsed_.clusters_ = readVecSplitter::splitVectorWithExclusionCriteriaAdd(

        collapsed_.clusters_, check_if_chimeric_func, "is_chimeric", excluded_.clusters_, chimeraNum, false);
  if (update) {
    updateAfterExclustion();
  }
}

void sampleCollapse::sampleCollapse::excludeLowFreqOneOffs(bool update,
		double lowFreqMultiplier,
		aligner &alignerObj,
		bool skipChimeras,
		double lowFreqCutOff){
	std::vector<uint64_t> positions(collapsed_.clusters_.size());
	njh::iota<uint64_t>(positions, 0);
	uint32_t sizeOfReadVector = 0;
	for (const auto & pos : positions) {
		if (!collapsed_.clusters_[pos].remove) {
			++sizeOfReadVector;
		}
	}
	if (sizeOfReadVector > 1) {
		std::vector<uint32_t> toBeExcluded;
		// uint32_t clusterCounter = 0;
		// size_t amountAdded = 0;
		for (const auto &reverseReadPos : iter::reversed(positions)) {
			auto & reverseRead = collapsed_.clusters_[reverseReadPos];
			if (reverseRead.remove) {
				continue;
			} else {
				// ++clusterCounter;
			}
			if(skipChimeras && reverseRead.seqBase_.isChimeric()){
				continue;
			}
			// uint32_t count = 0;
		  for (const auto &clusPos : positions) {
		    if (collapsed_.clusters_[clusPos].remove) {
		      continue;
		    }
		  	const auto & clus = collapsed_.clusters_[clusPos];
		    if (clus.seqBase_.name_ == reverseRead.seqBase_.name_) {
		      continue;
		    }
		  	if (clus.seqBase_.frac_ <= reverseRead.seqBase_.frac_ * lowFreqMultiplier) {
		      continue;
		    }

		    // ++count;
		    comparison comp = clus.getComparison(reverseRead, alignerObj, false);
		    //can only get here if clus.seqBase_.frac >  reverseRead.seqBase_.frac_ * lowFreqMultiplier so can just check if only diffs by 1 mismatch
	//	    bool matching = ((comp.hqMismatches_ + comp.lqMismatches_ + comp.lowKmerMismatches_) <=1

		    bool matching = ((comp.hqMismatches_) <=1
		    		&& comp.largeBaseIndel_ == 0
						&& comp.twoBaseIndel_ == 0
						&& comp.oneBaseIndel_ == 0);
		    //also add if only different by one 1 base indel
		    if(!matching){
		    	if(comp.distances_.alignmentGaps_.size() == 1
		    			&& comp.distances_.alignmentGaps_.begin()->second.size_ == 1
							&& comp.largeBaseIndel_ == 0
							&& comp.twoBaseIndel_ == 0 &&
							(comp.hqMismatches_ + comp.lqMismatches_ + comp.lowKmerMismatches_) == 0){
		    		matching = true;
		    	}
		    }
				if (matching) {
	        // ++amountAdded;
	        toBeExcluded.push_back(reverseReadPos);
	        reverseRead.remove = true;
	        break;
		    }
		  }
		}
		if(!toBeExcluded.empty()){
			std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
			for(const auto toExcludePos : toBeExcluded){
				MetaDataInName filteredMeta;
				if(MetaDataInName::nameHasMetaData(collapsed_.clusters_[toExcludePos].seqBase_.name_)){
					filteredMeta = MetaDataInName(collapsed_.clusters_[toExcludePos].seqBase_.name_);
				}
				filteredMeta.addMeta("ExcludeFailedLowFreqOneOff", "TRUE");
				if (collapsed_.clusters_[toExcludePos].seqBase_.isChimeric()) {
					filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
				}
				if(collapsed_.clusters_[toExcludePos].seqBase_.frac_ < lowFreqCutOff){
					filteredMeta.addMeta("ExcludeFailedFracCutOff", "TRUE", true);
				}
				collapsed_.clusters_[toExcludePos].seqBase_.resetMetaInName(filteredMeta);
				excluded_.clusters_.emplace_back(collapsed_.clusters_[toExcludePos]);
				collapsed_.clusters_.erase(collapsed_.clusters_.begin() + toExcludePos);
			}
		  if (update) {
		    updateAfterExclustion();
		  }
		}
	}
}

void sampleCollapse::excludeLowFreqKmerContained(bool update,
		double lowFreqMultiplier,
		uint32_t kLength,
		bool allowTwoParents,
		bool skipChimeras,
		double lowFreqCutOff){
	if (0 == kLength) {
		return;
	}
	//the k-mers of every haplotype not already marked for removal, haplotypes shorter than kLength get none and are never tested or used as parents
	std::vector<std::unordered_set<std::string>> kmers(collapsed_.clusters_.size());
	uint32_t sizeOfReadVector = 0;
	for (const auto pos : iter::range(collapsed_.clusters_.size())) {
		const auto & seq = collapsed_.clusters_[pos].seqBase_.seq_;
		if (collapsed_.clusters_[pos].remove || seq.size() < kLength) {
			continue;
		}
		++sizeOfReadVector;
		for (const auto kPos : iter::range(seq.size() - kLength + 1)) {
			kmers[pos].emplace(seq.substr(kPos, kLength));
		}
	}
	if (sizeOfReadVector < 2) {
		return;
	}
	//the haplotype's ends have to be the ends of a parent, so a haplotype whose sequence stops inside a repeat (e.g. a read clustered without its mate)
	//isn't taken as a repeat length change of a parent that stops elsewhere
	auto frontKmer = [this, kLength](uint64_t pos) {
		return collapsed_.clusters_[pos].seqBase_.seq_.substr(0, kLength);
	};
	auto backKmer = [this, kLength](uint64_t pos) {
		const auto & seq = collapsed_.clusters_[pos].seqBase_.seq_;
		return seq.substr(seq.size() - kLength);
	};
	std::vector<uint64_t> toBeExcluded;
	std::unordered_map<uint64_t, std::string> excludeReason;
	//go from the least frequent haplotype up so a haplotype that is excluded is not used as a parent for the ones above it
	std::vector<uint64_t> byFrac(collapsed_.clusters_.size());
	njh::iota<uint64_t>(byFrac, 0);
	std::stable_sort(byFrac.begin(), byFrac.end(), [this](uint64_t a, uint64_t b) {
		return collapsed_.clusters_[a].seqBase_.frac_ < collapsed_.clusters_[b].seqBase_.frac_;
	});
	for (const auto pos : byFrac) {
		auto & clus = collapsed_.clusters_[pos];
		if (clus.remove || kmers[pos].empty()) {
			continue;
		}
		if (skipChimeras && clus.seqBase_.isChimeric()) {
			continue;
		}
		std::string reason;
		for (const auto parentPos : iter::range(collapsed_.clusters_.size())) {
			const auto & parent = collapsed_.clusters_[parentPos];
			if (parentPos == pos || parent.remove || kmers[parentPos].empty() ||
					parent.seqBase_.frac_ < clus.seqBase_.frac_ * lowFreqMultiplier) {
				continue;
			}
			//k-mers of the haplotype not found in the parent
			std::vector<const std::string*> notInParent;
			for (const auto & k : kmers[pos]) {
				if (0 == kmers[parentPos].count(k)) {
					notInParent.emplace_back(&k);
				}
			}
			if (notInParent.empty() && frontKmer(pos) == frontKmer(parentPos) && backKmer(pos) == backKmer(parentPos)) {
				reason = "ExcludeFailedLowFreqKmerContained";
				break;
			}
			if (allowTwoParents) {
				for (const auto otherPos : iter::range(collapsed_.clusters_.size())) {
					const auto & other = collapsed_.clusters_[otherPos];
					if (otherPos == pos || otherPos == parentPos || other.remove || kmers[otherPos].empty() ||
							other.seqBase_.frac_ <= clus.seqBase_.frac_) {
						continue;
					}
					//each end of the haplotype has to be the same end of the parent or of the other haplotype
					if ((frontKmer(pos) != frontKmer(parentPos) && frontKmer(pos) != frontKmer(otherPos)) ||
							(backKmer(pos) != backKmer(parentPos) && backKmer(pos) != backKmer(otherPos))) {
						continue;
					}
					bool allInOther = true;
					for (const auto & k : notInParent) {
						if (0 == kmers[otherPos].count(*k)) {
							allInOther = false;
							break;
						}
					}
					if (allInOther) {
						reason = "ExcludeFailedLowFreqKmerChimera";
						break;
					}
				}
				if (!reason.empty()) {
					break;
				}
			}
		}
		if (!reason.empty()) {
			clus.remove = true;
			toBeExcluded.emplace_back(pos);
			excludeReason[pos] = reason;
		}
	}
	if (!toBeExcluded.empty()) {
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto toExcludePos : toBeExcluded) {
			MetaDataInName filteredMeta;
			if (MetaDataInName::nameHasMetaData(collapsed_.clusters_[toExcludePos].seqBase_.name_)) {
				filteredMeta = MetaDataInName(collapsed_.clusters_[toExcludePos].seqBase_.name_);
			}
			filteredMeta.addMeta(excludeReason.at(toExcludePos), "TRUE");
			if (collapsed_.clusters_[toExcludePos].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			if (collapsed_.clusters_[toExcludePos].seqBase_.frac_ < lowFreqCutOff) {
				filteredMeta.addMeta("ExcludeFailedFracCutOff", "TRUE", true);
			}
			collapsed_.clusters_[toExcludePos].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[toExcludePos]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + toExcludePos);
		}
		if (update) {
			updateAfterExclustion();
		}
	}
}

namespace {
//repeat regions of seq as [start, end) positions: runs of at least 2 adjacent copies of a unit of minUnit to maxUnit bp whose adjacent copies
//have at least minCopyIdentity of their bases identical, the run at least 18 bp and 2 units long; overlapping or touching runs are merged
std::vector<std::pair<uint32_t, uint32_t>> tandemRepeatRegions(const std::string & seq, uint32_t minUnit, uint32_t maxUnit, double minCopyIdentity){
	std::vector<std::pair<uint32_t, uint32_t>> runs;
	const uint32_t len = seq.size();
	for (uint32_t unit = minUnit; unit <= maxUnit; ++unit) {
		auto sameCopy = [&seq, unit, minCopyIdentity](uint32_t first, uint32_t second) {
			uint32_t identical = 0;
			for (uint32_t pos = 0; pos < unit; ++pos) {
				if (seq[first + pos] == seq[second + pos]) {
					++identical;
				}
			}
			return identical >= minCopyIdentity * unit;
		};
		uint32_t start = 0;
		while (start + 2 * unit <= len) {
			if (sameCopy(start, start + unit)) {
				uint32_t end = start + 2 * unit;
				while (end + unit <= len && sameCopy(end - unit, end)) {
					end += unit;
				}
				if (end - start >= std::max<uint32_t>(18, 2 * unit)) {
					runs.emplace_back(start, end);
				}
				start = end - unit + 1;
			} else {
				++start;
			}
		}
	}
	std::sort(runs.begin(), runs.end());
	std::vector<std::pair<uint32_t, uint32_t>> merged;
	for (const auto & run : runs) {
		if (!merged.empty() && run.first <= merged.back().second) {
			merged.back().second = std::max(merged.back().second, run.second);
		} else {
			merged.emplace_back(run);
		}
	}
	return merged;
}

//whether the span [start, end) lies within a region, allowing one base on either side (an insertion point is a zero length span)
bool withinRepeatRegion(const std::vector<std::pair<uint32_t, uint32_t>> & regions, uint32_t start, uint32_t end){
	for (const auto & region : regions) {
		if (start + 1 >= region.first && end <= region.second + 1) {
			return true;
		}
	}
	return false;
}
}  // namespace

void sampleCollapse::excludeLowFreqRepeatVariants(bool update,
		double lowFreqMultiplier,
		uint32_t minRepeatUnit,
		double minCopyIdentity,
		aligner & alignerObj,
		bool skipChimeras,
		double lowFreqCutOff){
	const uint32_t maxRepeatUnit = 60;
	uint32_t sizeOfReadVector = 0;
	for (const auto & clus : collapsed_.clusters_) {
		if (!clus.remove) {
			++sizeOfReadVector;
		}
	}
	if (sizeOfReadVector < 2) {
		return;
	}
	//repeat regions of every haplotype, worked out when first needed
	std::vector<std::vector<std::pair<uint32_t, uint32_t>>> regions(collapsed_.clusters_.size());
	std::vector<bool> regionsSet(collapsed_.clusters_.size(), false);
	auto getRegions = [&](uint64_t pos) -> const std::vector<std::pair<uint32_t, uint32_t>> & {
		if (!regionsSet[pos]) {
			regions[pos] = tandemRepeatRegions(collapsed_.clusters_[pos].seqBase_.seq_, minRepeatUnit, maxRepeatUnit, minCopyIdentity);
			regionsSet[pos] = true;
		}
		return regions[pos];
	};
	//whether every difference between the parent and the haplotype is inside a repeat region of one of them, with at least one difference
	auto onlyRepeatDiffs = [&](uint64_t parentPos, uint64_t pos) {
		const auto & parentRegions = getRegions(parentPos);
		const auto & hapRegions = getRegions(pos);
		if (parentRegions.empty() && hapRegions.empty()) {
			return false;
		}
		alignerObj.alignCacheGlobal(collapsed_.clusters_[parentPos], collapsed_.clusters_[pos]);
		const auto & parentAln = alignerObj.alignObjectA_.seqBase_.seq_;
		const auto & hapAln = alignerObj.alignObjectB_.seqBase_.seq_;
		uint32_t parentPosInSeq = 0;
		uint32_t hapPosInSeq = 0;
		uint32_t differences = 0;
		uint32_t alnPos = 0;
		const uint32_t alnLen = parentAln.size();
		while (alnPos < alnLen) {
			if ('-' != parentAln[alnPos] && '-' != hapAln[alnPos]) {
				if (parentAln[alnPos] != hapAln[alnPos]) {
					if (!withinRepeatRegion(parentRegions, parentPosInSeq, parentPosInSeq + 1) &&
							!withinRepeatRegion(hapRegions, hapPosInSeq, hapPosInSeq + 1)) {
						return false;
					}
					++differences;
				}
				++parentPosInSeq;
				++hapPosInSeq;
				++alnPos;
			} else if ('-' == parentAln[alnPos]) {
				uint32_t gapLen = 0;
				while (alnPos < alnLen && '-' == parentAln[alnPos]) {
					++gapLen;
					++alnPos;
				}
				if (!withinRepeatRegion(parentRegions, parentPosInSeq, parentPosInSeq) &&
						!withinRepeatRegion(hapRegions, hapPosInSeq, hapPosInSeq + gapLen)) {
					return false;
				}
				hapPosInSeq += gapLen;
				++differences;
			} else {
				uint32_t gapLen = 0;
				while (alnPos < alnLen && '-' == hapAln[alnPos]) {
					++gapLen;
					++alnPos;
				}
				if (!withinRepeatRegion(parentRegions, parentPosInSeq, parentPosInSeq + gapLen) &&
						!withinRepeatRegion(hapRegions, hapPosInSeq, hapPosInSeq)) {
					return false;
				}
				parentPosInSeq += gapLen;
				++differences;
			}
		}
		return differences > 0;
	};
	std::vector<uint64_t> toBeExcluded;
	//end gaps are scored like middle gaps while aligning here, so a shorter haplotype is aligned with an internal deletion rather than a free overhanging end
	const auto originalGapScores = alignerObj.parts_.gapScores_;
	alignerObj.setGapScoring(gapScoringParameters(originalGapScores.gapOpen_, originalGapScores.gapExtend_));
	//go from the least frequent haplotype up so a haplotype that is excluded is not used as a parent for the ones above it
	std::vector<uint64_t> byFrac(collapsed_.clusters_.size());
	njh::iota<uint64_t>(byFrac, 0);
	std::stable_sort(byFrac.begin(), byFrac.end(), [this](uint64_t a, uint64_t b) {
		return collapsed_.clusters_[a].seqBase_.frac_ < collapsed_.clusters_[b].seqBase_.frac_;
	});
	for (const auto pos : byFrac) {
		auto & clus = collapsed_.clusters_[pos];
		if (clus.remove) {
			continue;
		}
		if (skipChimeras && clus.seqBase_.isChimeric()) {
			continue;
		}
		for (const auto parentPos : iter::range(collapsed_.clusters_.size())) {
			const auto & parent = collapsed_.clusters_[parentPos];
			if (parentPos == pos || parent.remove || parent.seqBase_.frac_ < clus.seqBase_.frac_ * lowFreqMultiplier) {
				continue;
			}
			if (onlyRepeatDiffs(parentPos, pos)) {
				clus.remove = true;
				toBeExcluded.emplace_back(pos);
				break;
			}
		}
	}
	alignerObj.setGapScoring(originalGapScores);
	if (!toBeExcluded.empty()) {
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto toExcludePos : toBeExcluded) {
			MetaDataInName filteredMeta;
			if (MetaDataInName::nameHasMetaData(collapsed_.clusters_[toExcludePos].seqBase_.name_)) {
				filteredMeta = MetaDataInName(collapsed_.clusters_[toExcludePos].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeFailedLowFreqRepeatVariant", "TRUE");
			if (collapsed_.clusters_[toExcludePos].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			if (collapsed_.clusters_[toExcludePos].seqBase_.frac_ < lowFreqCutOff) {
				filteredMeta.addMeta("ExcludeFailedFracCutOff", "TRUE", true);
			}
			collapsed_.clusters_[toExcludePos].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[toExcludePos]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + toExcludePos);
		}
		if (update) {
			updateAfterExclustion();
		}
	}
}




void sampleCollapse::markChimeras(double fracCutOff) {
  for (auto &clus : collapsed_.clusters_) {
    if (clus.isClusterAtLeastChimericCutOff(fracCutOff)) {
      clus.seqBase_.markAsChimeric();
      clus.remove = true;
    }
  }
}

// excludes
void sampleCollapse::excludeChimeras(bool update, double fracCutOff) {
	std::vector<uint32_t> toBeExcluded;
	for(const auto clusPos : iter::range(collapsed_.clusters_.size())){
		if(collapsed_.clusters_[clusPos].isClusterAtLeastChimericCutOff(fracCutOff)){
			collapsed_.clusters_[clusPos].seqBase_.markAsChimeric();
			toBeExcluded.push_back(clusPos);
		}
	}
	if(!toBeExcluded.empty()){
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto exclude : toBeExcluded) {
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[exclude]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + exclude);
		}
	  if (update) {
	    updateAfterExclustion();
	  }
	}
}

void sampleCollapse::excludeChimerasNoReMark(bool update) {
	std::vector<uint32_t> toBeExcluded;
	for(const auto clusPos : iter::range(collapsed_.clusters_.size())){
		if(collapsed_.clusters_[clusPos].seqBase_.isChimeric()){
			toBeExcluded.push_back(clusPos);
		}
	}
	if(!toBeExcluded.empty()){
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto exclude : toBeExcluded) {
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[exclude]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + exclude);
		}
	  if (update) {
	    updateAfterExclustion();
	  }
	}
}




void sampleCollapse::excludeFraction(double fractionCutOff, bool update) {
	std::vector<uint32_t> toBeExcluded;
	for(const auto clusPos : iter::range(collapsed_.clusters_.size())){
		if(collapsed_.clusters_[clusPos].seqBase_.frac_ < fractionCutOff){
			toBeExcluded.push_back(clusPos);
		}
	}
	if(!toBeExcluded.empty()){
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto exclude : toBeExcluded) {
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeFailedFracCutOff", "TRUE");
			if (collapsed_.clusters_[exclude].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[exclude]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + exclude);
		}
	  if (update) {
	    updateAfterExclustion();
	  }
	}
}

void sampleCollapse::excludeFractionAnyRep(double fractionCutOff, bool update) {
	std::vector<uint32_t> toBeExcluded;
	for(const auto clusPos : iter::range(collapsed_.clusters_.size())){
		const auto & clus = collapsed_.clusters_[clusPos];
		bool excluded = false;
		for(const auto & sampleInfo : clus.sampInfos()){
			if(sampleInfo.second.numberOfClusters_ > 0 && sampleInfo.second.fraction_ < fractionCutOff){
				excluded = true;
				break;
			}
		}
		if(excluded){
			toBeExcluded.push_back(clusPos);
		}
	}
	if(!toBeExcluded.empty()){
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto exclude : toBeExcluded) {
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeFailedFracCutOff", "TRUE");
			if (collapsed_.clusters_[exclude].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[exclude]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + exclude);
		}
	  if (update) {
	    updateAfterExclustion();
	  }
	}
}


void sampleCollapse::excludeBySampNum(uint32_t sampsRequired, bool update) {
	std::vector<uint32_t> toBeExcluded;
	for(const auto clusPos : iter::range(collapsed_.clusters_.size())){
		if(collapsed_.clusters_[clusPos].numberOfRuns() < sampsRequired){
			toBeExcluded.push_back(clusPos);
		}
	}
	if(!toBeExcluded.empty()){
		std::sort(toBeExcluded.rbegin(), toBeExcluded.rend());
		for (const auto exclude : toBeExcluded) {
			MetaDataInName filteredMeta;
			if(MetaDataInName::nameHasMetaData(collapsed_.clusters_[exclude].seqBase_.name_)){
				filteredMeta = MetaDataInName(collapsed_.clusters_[exclude].seqBase_.name_);
			}
			filteredMeta.addMeta("ExcludeFailedRunsCutOff", "TRUE");
			if (collapsed_.clusters_[exclude].seqBase_.isChimeric()) {
				filteredMeta.addMeta("ExcludeIsChimeric", "TRUE", true);
			}
			collapsed_.clusters_[exclude].seqBase_.resetMetaInName(filteredMeta);
			excluded_.clusters_.emplace_back(collapsed_.clusters_[exclude]);
			collapsed_.clusters_.erase(collapsed_.clusters_.begin() + exclude);
		}
	  if (update) {
	    updateAfterExclustion();
	  }
	}
}

void sampleCollapse::renameClusters(const std::string &sortBy) {
  readVecSorter::sortReadVector(collapsed_.clusters_, sortBy);
  renameReadNames(collapsed_.clusters_, sampName_, true, false);
  for (auto &clus : collapsed_.clusters_) {
    if (clus.isClusterAtLeastHalfChimeric()) {
      clus.seqBase_.markAsChimeric();
      //clus.remove = true;
    }
  }
  readVec::allUpdateName(collapsed_.clusters_);
}

// output
std::string sampleCollapse::getSimpleSampInfoHeader(const std::string & delim) {
	return njh::conToStr(getSimpleSampInfoHeaderVec(), delim);
}

std::string sampleCollapse::getSimpleSampInfo(const std::string &delim) const {
	// sampName\treadsUsed(%total)\thapsUsed
	return njh::conToStr(getSimpleSampInfoVec(), delim);
}

VecStr sampleCollapse::getSimpleSampInfoVec() const {

	return toVecStr(sampName_,
			collapsed_.info_.totalReadCount_,
			100 * (collapsed_.info_.totalReadCount_/static_cast<double>(input_.info_.totalReadCount_)),
			collapsed_.info_.numberOfClusters_,
			collapsed_.clusters_.size(), collapsed_.clusters_.size(),
			collapsed_.getRMSE());

//	return toVecStr(sampName_,
//			getPercentageString(collapsed_.info_.totalReadCount_,
//					input_.info_.totalReadCount_), collapsed_.info_.numberOfClusters_,
//			collapsed_.clusters_.size(), collapsed_.clusters_.size());
}

VecStr sampleCollapse::getSimpleSampInfoHeaderVec() {
	return VecStr { "s_Name", "s_ReadCntTotUsed", "s_ReadCntTotUsedPercent", "s_InputClusterCnt",
			"s_FinalClusterCnt", "s_COI", "s_RMSE" };
}



VecStr sampleCollapse::getAllInfoVec(bool checkingExpected,
                                     const std::string &delim) const {
  auto mapOfInfos = getAllInfoMap(checkingExpected, delim);
  VecStr ans = getVectorOfMapValues(mapOfInfos);
  return ans;
}

std::map<std::string, std::string, std::greater<std::string>> sampleCollapse::getAllInfoMap(
		bool checkingExpected, const std::string &delim,
		uint32_t maxRepCount) const {
	std::map<std::string, std::string, std::greater<std::string>> ans;
	uint32_t pos = 0;
	for (const auto &clus : collapsed_.clusters_) {
		std::stringstream currentInfo;
		currentInfo << getSimpleSampInfo(delim);
		currentInfo << delim << pos;
		currentInfo << delim << clus.getClusterInfo(delim);
		currentInfo << delim
				<< clus.getRepsInfo(input_.info_.infos_, excluded_.info_.infos_,
						collapsed_.info_.infos_, maxRepCount, checkingExpected, delim);
		ans.insert( { clus.getStubName(true), currentInfo.str() });
		++pos;
	}
	return ans;
}

std::vector<sampleCluster> sampleCollapse::createOutput(
    bool renameFirst, const std::string &sortBy) {
  if (renameFirst) {
    renameClusters(sortBy);
  }
  std::vector<sampleCluster> output;
  double totalReadCnt_ = 0;
  for (const auto &out : collapsed_.clusters_) {
  	totalReadCnt_ += out.seqBase_.cnt_;
  }
  std::map<std::string, sampInfo> outSampInfos{{sampName_, sampInfo(sampName_, totalReadCnt_)}};
  for (const auto &out : collapsed_.clusters_) {
    output.emplace_back(sampleCluster(out.createRead(), outSampInfos));
  }
  readVec::allUpdateName(output);
  // need to change subreads names so look up can happen correctly
  for (auto &out : output) {
    for (auto &subRead : out.reads_) {
      subRead->seqBase_.name_ = out.seqBase_.name_;
    }
  }
  return output;
}

// writing
void sampleCollapse::writeExcluded(const std::string &outDirectory,
		const SeqIOOptions & ioOptions) const {
  excluded_.writeClusters(outDirectory + sampName_, ioOptions);
}

void sampleCollapse::writeExcludedOriginalClusters(const std::string &outDirectory,
		const SeqIOOptions & ioOptions) const {
  for (const auto &clus : excluded_.clusters_) {
    clus.writeClustersInDir(outDirectory, ioOptions);
  }
}

void sampleCollapse::writeInitial(const std::string &outDirectory,
		const SeqIOOptions & ioOptions) const {
  input_.writeClusters(outDirectory + sampName_, ioOptions);
}

void sampleCollapse::writeFinal(const std::string &outDirectory,
		const SeqIOOptions & ioOptions) const {
  collapsed_.writeClusters(outDirectory + sampName_, ioOptions);
}

void sampleCollapse::writeFinalOrignalClusters(const std::string &outDirectory,
		const SeqIOOptions & ioOptions) const {
	for (const auto &clus : collapsed_.clusters_) {
		clus.writeClustersInDir(outDirectory, ioOptions);
	}
}


Json::Value sampleCollapse::toJson() const {
	Json::Value ret;
	ret["class"] = njh::json::toJson(njh::getTypeName(*this));

	ret["sampName_"] = njh::json::toJson(sampName_);
	ret["input_"] = njh::json::toJson(input_);
	ret["excluded_"] = njh::json::toJson(excluded_);
	ret["collapsed_"] = njh::json::toJson(collapsed_);

	return ret;
}

}  // napsace collapse
}  // namespace njh
