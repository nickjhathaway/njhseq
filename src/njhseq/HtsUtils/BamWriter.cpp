/*
 * BamWriter.cpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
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

#include "BamWriter.hpp"
#include "HtsThreads.hpp"

#include <atomic>

#include <cstring>

#include <htslib/hts.h>
#include <htslib/sam.h>

namespace njhseq {

namespace {

bool endsWith(const std::string & str, const std::string & suffix) {
	return str.size() >= suffix.size() && 0 == str.compare(str.size() - suffix.size(), suffix.size(), suffix);
}

bool sameRefs(const RefVector & a, const RefVector & b) {
	if (a.size() != b.size()) {
		return false;
	}
	for (size_t pos = 0; pos < a.size(); ++pos) {
		if (a[pos].RefName != b[pos].RefName || a[pos].RefLength != b[pos].RefLength) {
			return false;
		}
	}
	return true;
}

}  // namespace

namespace {

// BGZF compression is the slow part of writing and scales with threads: 1M records took 4.8 s with
// none, 2.4 s with 2 and 1.25 s with 4 extra threads
std::atomic<uint32_t> defaultNumThreads{htsThreads::fromEnv(4)};

}  // namespace

struct BamWriter::Impl {
	htsFile * fp = nullptr;
	sam_hdr_t * hdr = nullptr;
	bam1_t * b = nullptr;
	std::string filename;
	std::string error;
	uint32_t numThreads = 0;
	std::string refFasta;
	std::vector<uint32_t> cigarBuf;

	void close() {
		if (nullptr != b) {
			bam_destroy1(b);
			b = nullptr;
		}
		if (nullptr != fp) {
			if (0 != sam_close(fp) && error.empty()) {
				error = "error closing " + filename;
			}
			fp = nullptr;
		}
		if (nullptr != hdr) {
			sam_hdr_destroy(hdr);
			hdr = nullptr;
		}
	}

	~Impl() {
		close();
	}
};

BamWriter::BamWriter() :
		impl_(std::make_unique<Impl>()) {
	impl_->numThreads = htsThreads::onMainThread() ? defaultNumThreads.load() : 0;
}

BamWriter::~BamWriter() = default;
BamWriter::BamWriter(BamWriter && other) noexcept = default;
BamWriter & BamWriter::operator=(BamWriter && other) noexcept = default;

bool BamWriter::Open(const std::string & filename, const SamHeader & header, const RefVector & refs) {
	return Open(filename, header.ToString(), refs);
}

bool BamWriter::Open(const std::string & filename, const std::string & headerText, const RefVector & refs) {
	impl_->close();
	impl_->filename = filename;
	impl_->error.clear();

	// the references decide the @SQ lines, as BamTools wrote its reference list from refs
	SamHeader header(headerText);
	if (!sameRefs(header.Sequences, refs)) {
		header.SetSequences(refs);
	}
	const std::string & text = header.ToString();

	const char * mode = endsWith(filename, ".sam") ? "w" : (endsWith(filename, ".cram") ? "wc" : "wb");
	impl_->fp = sam_open(filename.c_str(), mode);
	if (nullptr == impl_->fp) {
		impl_->error = "could not open " + filename + " for writing";
		return false;
	}
	if (impl_->numThreads > 0 && 0 != hts_set_threads(impl_->fp, static_cast<int>(impl_->numThreads))) {
		impl_->error = "could not start compression threads for " + filename;
		impl_->close();
		return false;
	}
	if (!impl_->refFasta.empty() && 0 != hts_set_fai_filename(impl_->fp, impl_->refFasta.c_str())) {
		impl_->error = "could not set reference " + impl_->refFasta + " for " + filename;
		impl_->close();
		return false;
	}
	impl_->hdr = sam_hdr_parse(text.size(), text.c_str());
	if (nullptr == impl_->hdr) {
		impl_->error = "could not parse the header for " + filename;
		impl_->close();
		return false;
	}
	if (0 != sam_hdr_write(impl_->fp, impl_->hdr)) {
		impl_->error = "could not write the header to " + filename;
		impl_->close();
		return false;
	}
	impl_->b = bam_init1();
	return true;
}

bool BamWriter::IsOpen() const {
	return nullptr != impl_->fp;
}

void BamWriter::Close() {
	impl_->close();
}

bool BamWriter::SaveAlignment(const BamAlignment & aln) {
	if (!IsOpen()) {
		impl_->error = "no file is open";
		return false;
	}
	auto & cigar = impl_->cigarBuf;
	cigar.clear();
	cigar.reserve(aln.CigarData.size());
	for (const auto & op : aln.CigarData) {
		const int code = bam_cigar_table[static_cast<unsigned char>(op.Type)];
		if (code < 0) {
			impl_->error = std::string("invalid CIGAR operation ") + op.Type + " in " + aln.Name;
			return false;
		}
		cigar.emplace_back(bam_cigar_gen(op.Length, code));
	}
	const char * qual = nullptr;
	const size_t seqLen = aln.QueryBases.size();
	// no qualities (empty) is passed as nullptr, which htslib stores as 0xFF
	if (seqLen > 0 && aln.Qualities.size() == seqLen) {
		qual = reinterpret_cast<const char *>(aln.Qualities.data());
	}
	const int ret = bam_set1(impl_->b, aln.Name.size(), aln.Name.c_str(), static_cast<uint16_t>(aln.AlignmentFlag),
			static_cast<int32_t>(BamAlignment::asFileValue(aln.RefID)), BamAlignment::asFileValue(aln.Position),
			static_cast<uint8_t>(aln.MapQuality), cigar.size(), cigar.empty() ? nullptr : cigar.data(),
			static_cast<int32_t>(BamAlignment::asFileValue(aln.MateRefID)), BamAlignment::asFileValue(aln.MatePosition), aln.InsertSize, seqLen, seqLen > 0 ? aln.QueryBases.c_str() : nullptr, qual,
			aln.TagData.size());
	if (ret < 0) {
		impl_->error = "could not build the record for " + aln.Name;
		return false;
	}
	if (!aln.TagData.empty()) {
		// bam_set1 reserved the room; copy the raw tags in after the fixed fields
		std::memcpy(impl_->b->data + impl_->b->l_data, aln.TagData.data(), aln.TagData.size());
		impl_->b->l_data += static_cast<int>(aln.TagData.size());
	}
	if (sam_write1(impl_->fp, impl_->hdr, impl_->b) < 0) {
		impl_->error = "could not write " + aln.Name + " to " + impl_->filename;
		return false;
	}
	return true;
}

std::string BamWriter::GetErrorString() const {
	return impl_->error;
}

void BamWriter::SetNumThreads(uint32_t numThreads) {
	impl_->numThreads = numThreads;
}

uint32_t BamWriter::GetNumThreads() const {
	return impl_->numThreads;
}

uint32_t BamWriter::GetDefaultNumThreads() {
	return defaultNumThreads.load();
}

void BamWriter::SetDefaultNumThreads(uint32_t numThreads) {
	defaultNumThreads.store(numThreads);
}

void BamWriter::SetReferenceFasta(const std::string & fastaFnp) {
	impl_->refFasta = fastaFnp;
}

}  // namespace njhseq
