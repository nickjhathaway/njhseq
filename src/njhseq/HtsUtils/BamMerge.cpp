/*
 * BamMerge.cpp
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

#include "BamMerge.hpp"

#include <chrono>
#include <cstring>
#include <limits>
#include <memory>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <sys/stat.h>

#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>

namespace njhseq {

namespace {

bool fileExists(const std::string & fnp) {
	struct stat st;
	return 0 == stat(fnp.c_str(), &st);
}

// one open input: its file, header and the record waiting to be written
struct MergeInput {
	std::string fnp;
	htsFile * fp = nullptr;
	sam_hdr_t * hdr = nullptr;
	bam1_t * b = nullptr;
	bool hasRecord = false;
	int64_t lastTid = std::numeric_limits<int64_t>::min();
	int64_t lastPos = std::numeric_limits<int64_t>::min();

	~MergeInput() {
		if (nullptr != b) {
			bam_destroy1(b);
		}
		if (nullptr != hdr) {
			sam_hdr_destroy(hdr);
		}
		if (nullptr != fp) {
			sam_close(fp);
		}
	}
};

// unmapped records with no reference sort after every reference
int64_t sortTid(const bam1_t * b) {
	return b->core.tid < 0 ? std::numeric_limits<int64_t>::max() : b->core.tid;
}

// read the next record, checking the input stays coordinate sorted
void advance(MergeInput & in) {
	const int ret = sam_read1(in.fp, in.hdr, in.b);
	if (ret < -1) {
		throw std::runtime_error("error reading " + in.fnp + " (htslib returned " + std::to_string(ret) + ")");
	}
	in.hasRecord = ret >= 0;
	if (!in.hasRecord) {
		return;
	}
	const int64_t tid = sortTid(in.b);
	const int64_t pos = in.b->core.pos;
	if (tid < in.lastTid || (tid == in.lastTid && tid != std::numeric_limits<int64_t>::max() && pos < in.lastPos)) {
		std::stringstream ss;
		ss << in.fnp << " isn't coordinate sorted: " << bam_get_qname(in.b) << " comes after a record further along the reference";
		throw std::runtime_error(ss.str());
	}
	in.lastTid = tid;
	in.lastPos = pos;
}

}  // namespace

void mergeSortedBams(const std::vector<std::string> & inputs, const std::string & output, const BamMergePars & pars) {
	const std::string funcName = "njhseq::mergeSortedBams";
	if (inputs.empty()) {
		throw std::runtime_error(funcName + ": no input files");
	}
	if (fileExists(output) && !pars.overWrite) {
		throw std::runtime_error(funcName + ": " + output + " already exists, set overWrite to replace it");
	}
	const int extraThreads = pars.numThreads > 1 ? static_cast<int>(pars.numThreads) - 1 : 0;

	std::vector<std::unique_ptr<MergeInput>> ins;
	for (const auto & fnp : inputs) {
		auto in = std::make_unique<MergeInput>();
		in->fnp = fnp;
		in->fp = sam_open(fnp.c_str(), "r");
		if (nullptr == in->fp) {
			throw std::runtime_error(funcName + ": could not open " + fnp);
		}
		if (extraThreads > 0) {
			hts_set_threads(in->fp, extraThreads);
		}
		in->hdr = sam_hdr_read(in->fp);
		if (nullptr == in->hdr) {
			throw std::runtime_error(funcName + ": could not read the header of " + fnp);
		}
		in->b = bam_init1();
		ins.emplace_back(std::move(in));
	}

	// all inputs must share the first input's references
	const sam_hdr_t * firstHdr = ins.front()->hdr;
	for (size_t pos = 1; pos < ins.size(); ++pos) {
		const sam_hdr_t * hdr = ins[pos]->hdr;
		bool same = sam_hdr_nref(hdr) == sam_hdr_nref(firstHdr);
		for (int32_t tid = 0; same && tid < sam_hdr_nref(hdr); ++tid) {
			same = 0 == std::strcmp(sam_hdr_tid2name(hdr, tid), sam_hdr_tid2name(firstHdr, tid))
					&& sam_hdr_tid2len(hdr, tid) == sam_hdr_tid2len(firstHdr, tid);
		}
		if (!same) {
			throw std::runtime_error(funcName + ": " + ins[pos]->fnp + " doesn't have the same references, in the same order, as " + ins.front()->fnp);
		}
	}

	// the first header, plus the other inputs' read groups, marked coordinate sorted
	std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> outHdr(sam_hdr_dup(firstHdr), &sam_hdr_destroy);
	if (!outHdr) {
		throw std::runtime_error(funcName + ": could not copy the header of " + ins.front()->fnp);
	}
	for (size_t pos = 1; pos < ins.size(); ++pos) {
		sam_hdr_t * hdr = ins[pos]->hdr;
		const int nRg = sam_hdr_count_lines(hdr, "RG");
		for (int rgPos = 0; rgPos < nRg; ++rgPos) {
			const char * id = sam_hdr_line_name(hdr, "RG", rgPos);
			if (nullptr == id || sam_hdr_line_index(outHdr.get(), "RG", id) >= 0) {
				continue;
			}
			kstring_t line = KS_INITIALIZE;
			if (0 == sam_hdr_find_line_id(hdr, "RG", "ID", id, &line)) {
				sam_hdr_add_lines(outHdr.get(), line.s, line.l);
			}
			ks_free(&line);
		}
	}
	if (0 == sam_hdr_count_lines(outHdr.get(), "HD")) {
		sam_hdr_add_line(outHdr.get(), "HD", "VN", SAM_FORMAT_VERSION, "SO", "coordinate", NULL);
	} else {
		sam_hdr_update_hd(outHdr.get(), "SO", "coordinate");
	}

	htsFile * out = sam_open(output.c_str(), "wb");
	if (nullptr == out) {
		throw std::runtime_error(funcName + ": could not open " + output + " for writing");
	}
	// sam_close is a macro for hts_close
	std::unique_ptr<htsFile, decltype(&hts_close)> outCloser(out, &hts_close);
	if (extraThreads > 0) {
		hts_set_threads(out, extraThreads);
	}
	if (0 != sam_hdr_write(out, outHdr.get())) {
		throw std::runtime_error(funcName + ": could not write the header to " + output);
	}

	// k-way merge: smallest (reference, position, input order) first
	auto later = [&ins](size_t a, size_t b) {
		const int64_t tidA = sortTid(ins[a]->b), tidB = sortTid(ins[b]->b);
		if (tidA != tidB) {
			return tidA > tidB;
		}
		if (ins[a]->b->core.pos != ins[b]->b->core.pos) {
			return ins[a]->b->core.pos > ins[b]->b->core.pos;
		}
		return a > b;
	};
	std::priority_queue<size_t, std::vector<size_t>, decltype(later)> queue(later);
	for (size_t pos = 0; pos < ins.size(); ++pos) {
		advance(*ins[pos]);
		if (ins[pos]->hasRecord) {
			queue.push(pos);
		}
	}
	while (!queue.empty()) {
		const size_t pos = queue.top();
		queue.pop();
		if (sam_write1(out, outHdr.get(), ins[pos]->b) < 0) {
			throw std::runtime_error(funcName + ": could not write to " + output);
		}
		advance(*ins[pos]);
		if (ins[pos]->hasRecord) {
			queue.push(pos);
		}
	}
	if (0 != sam_close(outCloser.release())) {
		throw std::runtime_error(funcName + ": error closing " + output);
	}
	if (pars.buildIndex) {
		const int ret = sam_index_build3(output.c_str(), nullptr, 0, extraThreads);
		if (0 != ret) {
			throw std::runtime_error(funcName + ": could not index " + output + " (htslib returned " + std::to_string(ret) + ")");
		}
	}
}

njh::sys::RunOutput runMergeSortedBams(const std::vector<std::string> & inputs, const std::string & output, const BamMergePars & pars) {
	njh::sys::RunOutput ret;
	std::stringstream cmd;
	cmd << "njhseq::mergeSortedBams";
	for (const auto & in : inputs) {
		cmd << " -in " << in;
	}
	cmd << " -out " << output;
	if (pars.buildIndex) {
		cmd << " (and index)";
	}
	ret.cmd_ = cmd.str();
	const auto start = std::chrono::steady_clock::now();
	try {
		mergeSortedBams(inputs, output, pars);
		ret.success_ = true;
		ret.returnCode_ = 0;
	} catch (const std::exception & e) {
		ret.success_ = false;
		ret.returnCode_ = 1;
		ret.stdErr_ = e.what();
	}
	ret.time_ = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
	return ret;
}

}  // namespace njhseq
