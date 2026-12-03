#pragma once
/*
 * BamMerge.hpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  Merge coordinate-sorted BAM files with htslib, replacing "bamtools merge" (followed by
 *  "samtools index") in njhseq's users.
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

#include <cstdint>
#include <string>
#include <vector>

#include <njhcpp/system/RunOutput.hpp>

namespace njhseq {

struct BamMergePars {
	bool buildIndex = true;    //!< write a .bai for the output (what "&& samtools index" did)
	uint32_t numThreads = 1;   //!< threads for reading and writing (1 = no extra threads)
	bool overWrite = false;    //!< replace the output if it exists
};

/**@brief Merge coordinate-sorted BAM (or SAM/CRAM) files into one coordinate-sorted BAM
 *
 * Records are ordered by reference, then position (unmapped records with no reference last),
 * then by the order of the inputs, as "bamtools merge" did. The header is the first input's, plus
 * any @RG line from the other inputs whose ID it doesn't have, with SO:coordinate. All inputs must
 * have the same references in the same order.
 *
 * @throws std::runtime_error if an input can't be read, the references differ, an input isn't
 * coordinate sorted, or the output exists and pars.overWrite is false
 */
void mergeSortedBams(const std::vector<std::string> & inputs, const std::string & output, const BamMergePars & pars = BamMergePars());

/**@brief mergeSortedBams() as a njh::sys::RunOutput, for code that logs external commands' outputs
 *
 * Never throws: on failure success_ is false and stdErr_ holds the error.
 */
njh::sys::RunOutput runMergeSortedBams(const std::vector<std::string> & inputs, const std::string & output, const BamMergePars & pars = BamMergePars());

}  // namespace njhseq
