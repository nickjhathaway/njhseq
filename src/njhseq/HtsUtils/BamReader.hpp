#pragma once
/*
 * BamReader.hpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  Reads BAM, SAM and CRAM files with htslib into njhseq::BamAlignment records. The method
 *  names follow BamTools' BamReader so code ports by dropping the "BamTools::" prefix, and
 *  records are filled as BamTools fills them; region reads use BamTools' overlap rule but can
 *  include long alignments BamTools missed (see SetRegion). Based on BamTools
 *  (https://github.com/pezmaster31/bamtools), see BamReader.cpp for its license.
 *
 *  One reader is not thread safe; give each thread its own reader (and use SetNumThreads for
 *  htslib's decompression threads).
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

#include <memory>
#include <string>

#include "njhseq/HtsUtils/BamAlignment.hpp"
#include "njhseq/HtsUtils/SamHeader.hpp"

namespace njhseq {

class BamReader {
public:
	BamReader();
	~BamReader();
	BamReader(BamReader && other) noexcept;
	BamReader & operator=(BamReader && other) noexcept;
	BamReader(const BamReader & other) = delete;
	BamReader & operator=(const BamReader & other) = delete;

	/**@brief Open a BAM, SAM or CRAM file (closing any file already open)
	 * @return false on failure, see GetErrorString()
	 */
	bool Open(const std::string & filename);
	bool IsOpen() const;
	/**@brief Close the file, its index and any region
	 */
	void Close();

	/**@brief Load the file's index (.bai, .csi or .crai next to the file)
	 * @return false if there is no index or it can't be read
	 */
	bool LocateIndex();
	bool HasIndex() const;

	/**@brief Limit reading to alignments overlapping a region of one reference
	 *
	 * Returns the alignments that overlap the region, using BamTools' rule: those that start
	 * in [leftPos, rightPos), plus those that start before leftPos and end (GetEndPosition())
	 * after it. Needs an index. This can return more than BamTools did: BamTools' index lookup
	 * misses alignments that start before a 16,384-bp linear-index boundary and reach into a
	 * region starting just past it (any read length), and can skip long alignments that start
	 * well before leftPos. htslib returns them.
	 *
	 * @param leftRefID reference index
	 * @param leftPos 0-based start
	 * @param rightRefID must equal leftRefID, or be BamAlignment::NoRefID to read to the end of the reference
	 * @param rightPos 0-based end, exclusive (ignored when rightRefID is NoRefID)
	 * @return false on failure, see GetErrorString()
	 */
	bool SetRegion(uint32_t leftRefID, uint32_t leftPos, uint32_t rightRefID, uint32_t rightPos);
	/**@brief Go back to reading the whole file from its first alignment
	 */
	bool ClearRegion();

	/**@brief Read the next alignment
	 * @return false at the end of the file or region, or on an error (see GetErrorString())
	 */
	bool GetNextAlignment(BamAlignment & aln);
	/**@brief Same as GetNextAlignment; kept for code written against BamTools, every field is always filled
	 */
	bool GetNextAlignmentCore(BamAlignment & aln);

	const RefVector & GetReferenceData() const;
	uint32_t GetReferenceCount() const;
	/**@brief Index of a reference by name, BamAlignment::NoRefID if not in the header
	 */
	uint32_t GetReferenceID(const std::string & refName) const;
	/**@brief The header as SAM text
	 */
	std::string GetHeaderText() const;
	/**@brief The header parsed (read groups, sequences), e.g. to pass to BamWriter::Open
	 */
	SamHeader GetHeader() const;
	const std::string & GetFilename() const;
	std::string GetErrorString() const;

	/**@brief Use extra threads for decompression
	 * @param numThreads threads in addition to the calling thread, 0 for none
	 */
	bool SetNumThreads(uint32_t numThreads);
	/**@brief The reference FASTA (with a .fai) used to decode CRAM; call before or after Open
	 */
	bool SetReferenceFasta(const std::string & fastaFnp);

private:
	struct Impl;
	std::unique_ptr<Impl> impl_;
};

}  // namespace njhseq
