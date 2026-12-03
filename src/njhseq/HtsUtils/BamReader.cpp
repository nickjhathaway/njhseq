/*
 * BamReader.cpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  The interface and the region-overlap rule follow BamTools' BamReader
 *  (https://github.com/pezmaster31/bamtools), under its license:
 *
 *  The MIT License
 *
 *  Copyright (c) 2009-2010 Derek Barnett, Erik Garrison, Gabor Marth, Michael Stromberg
 *
 *  Permission is hereby granted, free of charge, to any person obtaining a copy
 *  of this software and associated documentation files (the "Software"), to deal
 *  in the Software without restriction, including without limitation the rights
 *  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *  copies of the Software, and to permit persons to whom the Software is
 *  furnished to do so, subject to the following conditions:
 *
 *  The above copyright notice and this permission notice shall be included in
 *  all copies or substantial portions of the Software.
 *
 *  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 *  THE SOFTWARE.
 */
//
// njhseq - A library for analyzing sequence data
// Copyright (C) 2012-2026 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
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

#include "BamReader.hpp"
#include "HtsThreads.hpp"

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/sam.h>

#include <atomic>
#include <cstdlib>
#include <stdexcept>
#include <thread>
#include <unordered_map>

namespace njhseq {

namespace {

// 2 decompression threads halve read time for whole files and regions (1 slows region reads)
std::atomic<uint32_t> defaultNumThreads{htsThreads::fromEnv(2)};

/**@brief Fill a record from htslib's, the way BamTools fills its BamAlignment
 */
/**@brief Name, CIGAR and the fixed-size fields, what GetNextAlignmentCore fills
 */
void fillCoreFromHts(const bam1_t * b, const std::string & filename, BamAlignment & aln) {
	const auto & core = b->core;
	aln.Name.assign(bam_get_qname(b));
	aln.Length = core.l_qseq;
	aln.RefID = core.tid < 0 ? BamAlignment::NoRefID : static_cast<uint32_t>(core.tid);
	aln.Position = core.pos < 0 ? BamAlignment::NoPosition : static_cast<uint32_t>(core.pos);
	aln.Bin = core.bin;
	aln.MapQuality = core.qual;
	aln.AlignmentFlag = core.flag;
	aln.MateRefID = core.mtid < 0 ? BamAlignment::NoRefID : static_cast<uint32_t>(core.mtid);
	aln.MatePosition = core.mpos < 0 ? BamAlignment::NoPosition : static_cast<uint32_t>(core.mpos);
	aln.InsertSize = static_cast<int32_t>(core.isize);
	aln.Filename = filename;

	aln.CigarData.clear();
	const uint32_t * cigar = bam_get_cigar(b);
	aln.CigarData.reserve(core.n_cigar);
	for (uint32_t i = 0; i < core.n_cigar; ++i) {
		aln.CigarData.emplace_back(bam_cigar_opchr(cigar[i]), bam_cigar_oplen(cigar[i]));
	}
}

/**@brief The fields GetNextAlignmentCore leaves empty: sequence, qualities and tags
 */
void fillCharDataFromHts(const bam1_t * b, BamAlignment & aln) {
	const auto & core = b->core;
	aln.QueryBases.clear();
	aln.Qualities.clear();
	if (core.l_qseq > 0) {
		const uint8_t * seq = bam_get_seq(b);
		aln.QueryBases.resize(core.l_qseq);
		for (int32_t i = 0; i < core.l_qseq; ++i) {
			aln.QueryBases[i] = seq_nt16_str[bam_seqi(seq, i)];
		}
		const uint8_t * qual = bam_get_qual(b);
		// 0xFF in the first byte means no stored qualities, which stays an empty vector
		if (0xFF != qual[0]) {
			aln.Qualities.assign(qual, qual + core.l_qseq);
		}
	}
	const uint8_t * aux = bam_get_aux(b);
	aln.TagData.assign(reinterpret_cast<const char *>(aux), bam_get_l_aux(b));
}

}  // namespace

struct BamReader::Impl {
	htsFile * fp = nullptr;
	sam_hdr_t * hdr = nullptr;
	hts_idx_t * idx = nullptr;
	hts_itr_t * itr = nullptr;
	bam1_t * b = nullptr;
	RefVector refs;
	std::string filename;
	std::string error;
	uint32_t numThreads = 0;
	bool threadsStarted = false;  //!< hts_set_threads was called on the open file
	/**@brief the open file is BGZF without the end-of-file block, so it is probably cut off
	 *
	 * htslib's threaded BGZF reader (1.23.1 and 1.25 both) reads ahead, and once it reaches the
	 * damaged last block a later index seek either waits forever (bgzf_seek_common never gets
	 * SEEK_DONE) or fails on a region that is intact. Such files are read without decompression
	 * threads: regions before the cut read normally and reading into it throws.
	 */
	bool missingEofBlock = false;

	/**@brief start decompression threads on the open file unless it is missing its end-of-file block
	 */
	bool startThreads(uint32_t nThreads) {
		if (0 == nThreads || threadsStarted || missingEofBlock) {
			return true;
		}
		if (0 != hts_set_threads(fp, static_cast<int>(nThreads))) {
			return false;
		}
		threadsStarted = true;
		return true;
	}
	std::unordered_map<std::string, uint32_t> refIds;  //!< reference name to index, built at Open
	std::string refFasta;

	bool regionSet = false;
	bool regionDone = false;
	uint32_t regionLeftPos = 0;
	uint32_t regionRightPos = 0;

	void clearRegion() {
		if (nullptr != itr) {
			hts_itr_destroy(itr);
			itr = nullptr;
		}
		regionSet = false;
		regionDone = false;
	}

	void close() {
		clearRegion();
		if (nullptr != idx) {
			hts_idx_destroy(idx);
			idx = nullptr;
		}
		if (nullptr != b) {
			bam_destroy1(b);
			b = nullptr;
		}
		if (nullptr != hdr) {
			sam_hdr_destroy(hdr);
			hdr = nullptr;
		}
		if (nullptr != fp) {
			sam_close(fp);
			fp = nullptr;
		}
		threadsStarted = false;
		missingEofBlock = false;
		refs.clear();
		refIds.clear();
	}

	~Impl() {
		close();
	}
};

BamReader::BamReader() :
		impl_(std::make_unique<Impl>()) {
	impl_->numThreads = htsThreads::onMainThread() ? defaultNumThreads.load() : 0;
}

BamReader::~BamReader() = default;
BamReader::BamReader(BamReader && other) noexcept = default;
BamReader & BamReader::operator=(BamReader && other) noexcept = default;

bool BamReader::Open(const std::string & filename) {
	impl_->close();
	impl_->filename = filename;
	impl_->error.clear();
	impl_->fp = sam_open(filename.c_str(), "r");
	if (nullptr == impl_->fp) {
		impl_->error = "could not open " + filename;
		return false;
	}
	// 0 means the end-of-file block is absent (1 present, 2 can't tell, e.g. a pipe); htslib also
	// warns about this when it reads the header
	impl_->missingEofBlock = bgzf == hts_get_format(impl_->fp)->compression
			&& 0 == bgzf_check_EOF(impl_->fp->fp.bgzf);
	if (!impl_->startThreads(impl_->numThreads)) {
		impl_->error = "could not start decompression threads for " + filename;
		impl_->close();
		return false;
	}
	if (!impl_->refFasta.empty() && 0 != hts_set_fai_filename(impl_->fp, impl_->refFasta.c_str())) {
		impl_->error = "could not set reference " + impl_->refFasta + " for " + filename;
		impl_->close();
		return false;
	}
	impl_->hdr = sam_hdr_read(impl_->fp);
	if (nullptr == impl_->hdr) {
		impl_->error = "could not read the header of " + filename;
		impl_->close();
		return false;
	}
	const int32_t nRef = sam_hdr_nref(impl_->hdr);
	impl_->refs.reserve(nRef);
	for (int32_t tid = 0; tid < nRef; ++tid) {
		impl_->refs.emplace_back(sam_hdr_tid2name(impl_->hdr, tid), static_cast<uint32_t>(sam_hdr_tid2len(impl_->hdr, tid)));
		impl_->refIds.emplace(impl_->refs.back().RefName, static_cast<uint32_t>(tid));
	}
	impl_->b = bam_init1();
	return true;
}

bool BamReader::IsOpen() const {
	return nullptr != impl_->fp;
}

void BamReader::Close() {
	impl_->close();
}

bool BamReader::LocateIndex() {
	if (!IsOpen()) {
		impl_->error = "no file is open";
		return false;
	}
	if (nullptr != impl_->idx) {
		return true;
	}
	impl_->idx = sam_index_load(impl_->fp, impl_->filename.c_str());
	if (nullptr == impl_->idx) {
		impl_->error = "could not find or load an index for " + impl_->filename;
		return false;
	}
	return true;
}

bool BamReader::HasIndex() const {
	return nullptr != impl_->idx;
}

bool BamReader::SetRegion(uint32_t leftRefID, uint32_t leftPos, uint32_t rightRefID, uint32_t rightPos) {
	if (!IsOpen()) {
		impl_->error = "no file is open";
		return false;
	}
	if (nullptr == impl_->idx) {
		impl_->error = "cannot set a region without an index, call LocateIndex() first";
		return false;
	}
	if (leftRefID >= impl_->refs.size() || BamAlignment::NoPosition == leftPos) {
		impl_->error = "invalid region requested";
		return false;
	}
	const uint32_t refLength = impl_->refs[leftRefID].RefLength;
	if (leftPos >= refLength) {
		impl_->error = "invalid region requested, start " + std::to_string(leftPos) + " is past the end of "
				+ impl_->refs[leftRefID].RefName;
		return false;
	}
	if (BamAlignment::NoRefID != rightRefID && rightRefID != leftRefID) {
		impl_->error = "regions spanning more than one reference aren't supported";
		return false;
	}
	const uint32_t end = (rightRefID == leftRefID && rightPos >= 1 && BamAlignment::NoPosition != rightPos) ? rightPos : refLength;
	impl_->clearRegion();
	impl_->itr = sam_itr_queryi(impl_->idx, static_cast<int>(leftRefID), leftPos, end);
	if (nullptr == impl_->itr) {
		impl_->error = "could not set region on " + impl_->refs[leftRefID].RefName;
		return false;
	}
	impl_->regionSet = true;
	impl_->regionLeftPos = leftPos;
	impl_->regionRightPos = end;
	return true;
}

bool BamReader::ClearRegion() {
	if (!IsOpen()) {
		impl_->error = "no file is open";
		return false;
	}
	// reopen so reading starts again at the first alignment, keeping the index if one was loaded
	const bool hadIndex = HasIndex();
	const std::string filename = impl_->filename;
	if (!Open(filename)) {
		return false;
	}
	return !hadIndex || LocateIndex();
}

bool BamReader::readNext(BamAlignment & aln, bool full) {
	if (!IsOpen()) {
		impl_->error = "no file is open";
		return false;
	}
	// each read's result stands alone: after a false GetErrorString() is empty
	impl_->error.clear();
	if (impl_->regionDone) {
		return false;
	}
	while (true) {
		const int ret = nullptr != impl_->itr ?
				sam_itr_next(impl_->fp, impl_->itr, impl_->b) :
				sam_read1(impl_->fp, impl_->hdr, impl_->b);
		if (ret < -1) {
			// returning false here would look like the end of the file to every read loop, so a damaged
			// file would be read in part without complaint (as it was with BamTools)
			impl_->error = "error reading " + impl_->filename + " (htslib returned " + std::to_string(ret)
					+ "): the file may be truncated or corrupt, or for a CRAM its reference can't be found";
			throw std::runtime_error{impl_->error};
		}
		if (-1 == ret) {
			impl_->regionDone = impl_->regionSet;
			return false;
		}
		fillCoreFromHts(impl_->b, impl_->filename, aln);
		bool keep = true;
		if (impl_->regionSet) {
			// BamTools' region rule (BamRandomAccessController::AlignmentState)
			if (aln.Position >= impl_->regionLeftPos) {
				if (aln.Position >= impl_->regionRightPos) {
					impl_->regionDone = true;
					return false;
				}
			} else {
				keep = aln.GetEndPosition() > impl_->regionLeftPos;
			}
		}
		if (keep) {
			if (full) {
				fillCharDataFromHts(impl_->b, aln);
			} else {
				aln.QueryBases.clear();
				aln.Qualities.clear();
				aln.TagData.clear();
			}
			return true;
		}
	}
}

bool BamReader::GetNextAlignment(BamAlignment & aln) {
	return readNext(aln, true);
}

bool BamReader::GetNextAlignmentCore(BamAlignment & aln) {
	return readNext(aln, false);
}

const RefVector & BamReader::GetReferenceData() const {
	return impl_->refs;
}

uint32_t BamReader::GetReferenceCount() const {
	return static_cast<uint32_t>(impl_->refs.size());
}

uint32_t BamReader::GetReferenceID(const std::string & refName) const {
	const auto search = impl_->refIds.find(refName);
	return impl_->refIds.end() == search ? BamAlignment::NoRefID : search->second;
}

std::string BamReader::GetHeaderText() const {
	if (nullptr == impl_->hdr) {
		return "";
	}
	const char * text = sam_hdr_str(impl_->hdr);
	return nullptr == text ? std::string() : std::string(text);
}

SamHeader BamReader::GetHeader() const {
	return SamHeader(GetHeaderText());
}

const std::string & BamReader::GetFilename() const {
	return impl_->filename;
}

std::string BamReader::GetErrorString() const {
	return impl_->error;
}

bool BamReader::SetNumThreads(uint32_t numThreads) {
	impl_->numThreads = numThreads;
	return !IsOpen() || impl_->startThreads(numThreads);
}

uint32_t BamReader::GetNumThreads() const {
	return impl_->numThreads;
}

uint32_t BamReader::GetDefaultNumThreads() {
	return defaultNumThreads.load();
}

void BamReader::SetDefaultNumThreads(uint32_t numThreads) {
	defaultNumThreads.store(numThreads);
}

bool BamReader::SetReferenceFasta(const std::string & fastaFnp) {
	impl_->refFasta = fastaFnp;
	if (IsOpen()) {
		return 0 == hts_set_fai_filename(impl_->fp, fastaFnp.c_str());
	}
	return true;
}

}  // namespace njhseq
