/*
 * CircularOriginReads.cpp
 *
 *  Created on: Dec 15, 2026
 *      Author: nicholashathaway
 */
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
#include "CircularOriginReads.hpp"
#include "njhseq/BamUtils/SoftClipFilter.hpp"
#include "njhseq/helpers/seqUtil.hpp"

namespace njhseq {

namespace {
const std::string originTag = "zO";
}  // namespace

Json::Value CircularOriginReadsPars::toJson() const {
	Json::Value ret;
	ret["class"] = njh::getTypeName(*this);
	ret["on_"] = njh::json::toJson(on_);
	ret["minClip_"] = njh::json::toJson(minClip_);
	ret["minSide_"] = njh::json::toJson(minSide_);
	ret["minIdentity_"] = njh::json::toJson(minIdentity_);
	ret["genome2bit_"] = njh::json::toJson(genome2bit_);
	return ret;
}

CircularOriginReads::CircularOriginReads(const CircularOriginReadsPars & pars, const RefVector & refData) :
		pars_(pars), refData_(refData) {
	if (!pars_.on_) {
		return;
	}
	if (pars_.genome2bit_.empty() || !bfs::exists(pars_.genome2bit_)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error finding reads over the origin of a circular reference needs a genome 2bit file, got: "
				<< (pars_.genome2bit_.empty() ? std::string("none") : pars_.genome2bit_.string()) << "\n";
		throw std::runtime_error{ss.str()};
	}
	tReader_ = std::make_unique<TwoBit::TwoBitFile>(pars_.genome2bit_);
	//gaps at the ends are free, the read only covers the middle of the sequence around the origin
	alignerObj_ = std::make_unique<aligner>(700, gapScoringParameters(5, 1, 0, 0, 0, 0), substituteMatrix(2, -2), false);
}

uint32_t CircularOriginReads::matchOverOrigin(const std::string & seq,
		const std::string & junction,
		uint32_t originPos,
		const CircularOriginReadsPars & pars,
		aligner & alignerObj) {
	alignerObj.alignRegGlobal(seqInfo("junction", junction), seqInfo("read", seq));
	const auto & refAln = alignerObj.alignObjectA_.seqBase_.seq_;
	const auto & readAln = alignerObj.alignObjectB_.seqBase_.seq_;
	const auto first = readAln.find_first_not_of('-');
	const auto last = readAln.find_last_not_of('-');
	if (std::string::npos == first) {
		return 0;
	}
	//columns and matches before and after the origin
	uint32_t columns[2]{0, 0};
	uint32_t matches[2]{0, 0};
	uint32_t refPos = 0;
	for (size_t pos = 0; pos <= last; ++pos) {
		const bool refBase = '-' != refAln[pos];
		if (pos >= first) {
			const uint32_t side = refPos < originPos ? 0 : 1;
			++columns[side];
			if (refBase && refAln[pos] == readAln[pos]) {
				++matches[side];
			}
		}
		if (refBase) {
			++refPos;
		}
	}
	for (const auto side : {0, 1}) {
		if (matches[side] < pars.minSide_ || matches[side] < pars.minIdentity_ * columns[side]) {
			return 0;
		}
	}
	return matches[0] + matches[1];
}

bool CircularOriginReads::isMarked(const BamAlignment & bAln) {
	return bAln.HasTag(originTag);
}

bool CircularOriginReads::resolve(BamAlignment & bAln, const GenomicRegion & region) {
	if (!pars_.on_ || !bAln.IsMapped()) {
		return false;
	}
	const auto & chrom = refData_[bAln.RefID];
	if (region.start_ > 0 || region.end_ < static_cast<size_t>(chrom.RefLength)) {
		return false;
	}
	const auto clipLens = SoftClipFilter::softClipLens(bAln);
	const uint32_t readLen = bAln.QueryBases.size();
	if (clipLens.first + clipLens.second < pars_.minClip_ || readLen < 2 * pars_.minSide_) {
		return false;
	}
	auto & chromSeq = chromSeqs_[chrom.RefName];
	if (chromSeq.empty()) {
		(*tReader_)[chrom.RefName]->getSequence(chromSeq, 0, chrom.RefLength);
		njh::strToUpper(chromSeq);
	}
	//a little longer than the read so an insertion in the reference doesn't push the read off the end
	const uint32_t sideLen = std::min<uint32_t>(readLen + 20, chromSeq.size());
	const std::string junction = chromSeq.substr(chromSeq.size() - sideLen) + chromSeq.substr(0, sideLen);
	const auto revComp = seqUtil::reverseComplement(bAln.QueryBases, "DNA");
	const uint32_t forward = matchOverOrigin(bAln.QueryBases, junction, sideLen, pars_, *alignerObj_);
	const uint32_t reverse = matchOverOrigin(revComp, junction, sideLen, pars_, *alignerObj_);
	if (0 == forward && 0 == reverse) {
		return false;
	}
	++found_;
	if (reverse > forward) {
		++flipped_;
		bAln.QueryBases = revComp;
		std::reverse(bAln.Qualities.begin(), bAln.Qualities.end());
		std::reverse(bAln.CigarData.begin(), bAln.CigarData.end());
		bAln.AlignmentFlag ^= 0x10; //reverse strand
	}
	const int32_t mark = 1;
	bAln.AddTag(originTag, "i", mark);
	return true;
}

}  // namespace njhseq
