#pragma once
/*
 * CircularOriginReads.hpp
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
#include "njhseq/BamUtils/BamUtils.hpp"
#include "njhseq/alignment/aligner.h"

namespace njhseq {

/**@brief How reads that run over the origin of a circular reference are handled, off by default */
struct CircularOriginReadsPars {
	bool on_{false};
	uint32_t minClip_{5}; /**< alignments with fewer soft clipped bases aren't checked */
	uint32_t minSide_{8}; /**< bases a read needs on both sides of the origin */
	double minIdentity_{0.9}; /**< identity each side of the origin has to match the reference with */
	bfs::path genome2bit_; /**< needed when on */
	Json::Value toJson() const;
};

/**@brief Finds the alignments of reads that run over the origin of a circular chromosome (mitochondrion, apicoplast, plasmid)
 *
 * An aligner that treats the reference as linear soft clips such a read where the sequence ends, so it looks like a
 * chimera to a soft clip filter. When the origin sits at the edge of an inverted repeat the aligner can also place the
 * read at the repeat's other edge on the wrong strand, the part in the repeat matches both equally well.
 *
 * A clipped read is aligned, in both orientations, to the end of the chromosome followed by its start. It runs over the
 * origin when both sides of it match. The whole chromosome has to be in the region for its reads to be checked.
 */
class CircularOriginReads {
public:
	/**@throw when on without a genome 2bit file */
	CircularOriginReads(const CircularOriginReadsPars & pars, const RefVector & refData);

	/**@brief Check an alignment, if the read runs over the origin it's marked and put on the strand that matches the origin
	 *
	 * Only the bases, qualities, cigar and strand change for a read that was on the wrong strand, not its position
	 * @return whether the read runs over the origin
	 */
	bool resolve(BamAlignment & bAln, const GenomicRegion & region);

	/**@brief was the alignment marked by resolve() */
	static bool isMarked(const BamAlignment & bAln);

	uint64_t found_{0}; /**< reads that run over the origin */
	uint64_t flipped_{0}; /**< the ones of those that were on the wrong strand */

	/**@brief bases of seq matching the reference around the origin, 0 when it doesn't run over it
	 *
	 * @param junction the end of the chromosome followed by its start
	 * @param originPos the position in junction of the chromosome's first base
	 */
	static uint32_t matchOverOrigin(const std::string & seq, const std::string & junction, uint32_t originPos,
			const CircularOriginReadsPars & pars, aligner & alignerObj);

private:
	CircularOriginReadsPars pars_;
	const RefVector & refData_;
	std::unique_ptr<TwoBit::TwoBitFile> tReader_;
	std::unique_ptr<aligner> alignerObj_;
	std::unordered_map<std::string, std::string> chromSeqs_;
};

}  // namespace njhseq
