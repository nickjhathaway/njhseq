#pragma once
/*
 * BamWriter.hpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  Writes njhseq::BamAlignment records to BAM (or SAM/CRAM, by file extension) with htslib.
 *  The method names follow BamTools' BamWriter so code ports by dropping the "BamTools::"
 *  prefix. Based on BamTools (https://github.com/pezmaster31/bamtools; MIT License, see
 *  BamReader.cpp).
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

class BamWriter {
public:
	BamWriter();
	~BamWriter();
	BamWriter(BamWriter && other) noexcept;
	BamWriter & operator=(BamWriter && other) noexcept;
	BamWriter(const BamWriter & other) = delete;
	BamWriter & operator=(const BamWriter & other) = delete;

	/**@brief Open a file for writing and write its header
	 *
	 * The format follows the extension: .sam writes SAM, .cram writes CRAM (set a reference with
	 * SetReferenceFasta first), anything else writes BAM. The references come from refs; if the
	 * header's @SQ lines don't match them, the @SQ lines are rewritten from refs.
	 *
	 * @return false on failure, see GetErrorString()
	 */
	bool Open(const std::string & filename, const SamHeader & header, const RefVector & refs);
	/**@brief Same, from header text
	 */
	bool Open(const std::string & filename, const std::string & headerText, const RefVector & refs);
	bool IsOpen() const;
	/**@brief Flush and close the file
	 */
	void Close();

	/**@brief Write a record, built from its fields (Bin is recomputed by htslib)
	 * @return false on failure, see GetErrorString()
	 */
	bool SaveAlignment(const BamAlignment & aln);

	std::string GetErrorString() const;

	/**@brief Use extra threads for compression; call before Open
	 *
	 * A writer made on the main thread starts with GetDefaultNumThreads() (4, or NJHSEQ_BAM_THREADS
	 * if set), one made on any other thread with none, as BamReader does.
	 */
	void SetNumThreads(uint32_t numThreads);
	uint32_t GetNumThreads() const;
	/**@brief Extra compression threads for writers made on the main thread from now on
	 */
	static uint32_t GetDefaultNumThreads();
	static void SetDefaultNumThreads(uint32_t numThreads);
	/**@brief The reference FASTA (with a .fai) used to write CRAM; call before Open
	 */
	void SetReferenceFasta(const std::string & fastaFnp);

private:
	struct Impl;
	std::unique_ptr<Impl> impl_;
};

}  // namespace njhseq
