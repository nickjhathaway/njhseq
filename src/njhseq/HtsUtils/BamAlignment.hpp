#pragma once
/*
 * BamAlignment.hpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  A BAM/SAM/CRAM alignment record read with htslib. The field and method names follow
 *  BamTools' BamAlignment so code written against BamTools ports by dropping the
 *  "BamTools::" prefix; the record is filled the way BamTools fills it (see the notes on
 *  each field). The interface and those semantics are based on BamTools
 *  (https://github.com/pezmaster31/bamtools; Barnett et al. 2011, Bioinformatics 27:1691),
 *  see BamAlignment.cpp for its license.
 *
 *  This header has no htslib types in it, so code that only handles records doesn't need
 *  htslib's headers.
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
#include <limits>
#include <string>
#include <vector>
#include <type_traits>

namespace njhseq {

/**@brief One CIGAR operation, e.g. 10M
 *
 */
struct CigarOp {
	char Type = 'M';      //!< operation, one of MIDNSHP=X
	uint32_t Length = 0;  //!< how many bases the operation covers

	CigarOp() = default;
	CigarOp(char type, uint32_t length) :
			Type(type), Length(length) {
	}
	bool operator==(const CigarOp & other) const {
		return Type == other.Type && Length == other.Length;
	}
};

/**@brief A reference sequence from the file's header
 *
 */
struct RefData {
	std::string RefName;  //!< reference name
	uint32_t RefLength = 0;  //!< reference length

	RefData() = default;
	RefData(const std::string & name, uint32_t length) :
			RefName(name), RefLength(length) {
	}
};

typedef std::vector<RefData> RefVector;

/**@brief An alignment record
 *
 */
class BamAlignment {
public:
	/**@brief RefID and MateRefID of a record with no reference (stored as -1 in the file)
	 *
	 * BAM stores the reference index and position as int32_t with -1 for "none" (SAMv1 4.2); every
	 * real value is non-negative and below 2^31, so they are kept here as uint32_t with the maximum
	 * as "none", which lets them be compared with sizes and lengths without sign conversions
	 */
	static constexpr uint32_t NoRefID = std::numeric_limits<uint32_t>::max();
	/**@brief Position and MatePosition of a record with no position (stored as -1 in the file)
	 */
	static constexpr uint32_t NoPosition = std::numeric_limits<uint32_t>::max();
	/**@brief The value as the file stores it: -1 for NoRefID/NoPosition, otherwise the value itself
	 *
	 * For writing RefID/Position/MateRefID/MatePosition out where -1 was written before
	 */
	static int64_t asFileValue(uint32_t value) {
		return std::numeric_limits<uint32_t>::max() == value ? -1 : static_cast<int64_t>(value);
	}

	std::string Name;          //!< read name
	int32_t Length = 0;        //!< length of the query sequence (0 when the record has no sequence)
	std::string QueryBases;    //!< sequence as stored (reverse complemented for reverse strand alignments); empty when not stored
	std::vector<uint8_t> Qualities;  //!< raw phred scores as the file stores them (no +33 offset); empty when the record has no qualities (0xFF in the file)
	std::string TagData;       //!< raw BAM auxiliary data
	uint32_t RefID = NoRefID;        //!< reference index, NoRefID when unplaced
	uint32_t Position = NoPosition;  //!< 0-based leftmost position, NoPosition when unplaced
	uint16_t Bin = 0;          //!< BAI bin
	uint16_t MapQuality = 0;   //!< mapping quality
	uint32_t AlignmentFlag = 0;  //!< SAM flag
	std::vector<CigarOp> CigarData;  //!< CIGAR operations
	uint32_t MateRefID = NoRefID;    //!< mate's reference index, NoRefID when none
	uint32_t MatePosition = NoPosition; //!< mate's 0-based position, NoPosition when none
	int32_t InsertSize = 0;    //!< template length (TLEN)
	std::string Filename;      //!< file the record was read from

	// flag queries, named as in BamTools
	bool IsDuplicate() const;          //!< 0x400
	bool IsFailedQC() const;           //!< 0x200
	bool IsFirstMate() const;          //!< 0x40
	bool IsMapped() const;             //!< not 0x4
	bool IsMateMapped() const;         //!< not 0x8
	bool IsMateReverseStrand() const;  //!< 0x20
	bool IsPaired() const;             //!< 0x1
	bool IsProperPair() const;         //!< 0x2
	bool IsReverseStrand() const;      //!< 0x10
	bool IsSecondMate() const;         //!< 0x80
	bool IsSecondary() const;          //!< 0x100
	bool IsSupplementary() const;      //!< 0x800
	/**@brief Neither secondary (0x100) nor supplementary (0x800)
	 *
	 * This is njhseq's definition and matches nickjhathaway/bamtools since 2025-12-05;
	 * upstream BamTools 2.5.3 only excludes secondary alignments
	 */
	bool IsPrimaryAlignment() const;

	/**@brief The position one past the alignment's last reference base (0-based, end exclusive)
	 *
	 * Position plus the lengths of the M, D, N, = and X operations, as BamTools computes it. A
	 * record with no CIGAR (e.g. an unmapped read) gives Position itself, where htslib's
	 * bam_endpos() would give Position + 1.
	 *
	 * NoPosition when Position is NoPosition.
	 *
	 * @param usePadded also count insertions
	 * @param closedInterval return the last base's position (end - 1) instead
	 */
	uint32_t GetEndPosition(bool usePadded = false, bool closedInterval = false) const;

	/**@brief The names of the record's tags, in file order
	 *
	 */
	std::vector<std::string> GetTagNames() const;
	/**@brief Whether the record has this tag
	 *
	 */
	bool HasTag(const std::string & tag) const;
	/**@brief The BAM type code of a tag (A c C s S i I f Z H B)
	 * @return false if the record doesn't have the tag
	 */
	bool GetTagType(const std::string & tag, char & type) const;
	/**@brief A string-like tag (Z, H or a single character A)
	 * @return false if the tag is missing or isn't string-like
	 */
	bool GetTag(const std::string & tag, std::string & value) const;
	/**@brief A numeric tag (c C s S i I or f)
	 * @return false if the tag is missing, isn't numeric, or is a float read into an integer
	 */
	template<typename T, typename = std::enable_if_t<std::is_arithmetic_v<T>>>
	bool GetTag(const std::string & tag, T & value) const {
		double dVal = 0;
		bool isFloat = false;
		if (!getNumericTag(tag, dVal, isFloat)) {
			return false;
		}
		if (isFloat && std::is_integral_v<T>) {
			return false;
		}
		value = static_cast<T>(dVal);
		return true;
	}

	/**@brief Add a string tag, e.g. AddTag("SA", "Z", "chr1,100,+,50M,60,0;")
	 * @param type "Z" or "H"
	 * @return false if the record already has the tag or the type isn't Z or H
	 */
	bool AddTag(const std::string & tag, const std::string & type, const std::string & value);
	/**@brief Add a numeric tag, e.g. AddTag("NM", "i", 3)
	 * @param type one of A c C s S i I f
	 * @return false if the record already has the tag or the type isn't numeric
	 */
	template<typename T, typename = std::enable_if_t<std::is_arithmetic_v<T>>>
	bool AddTag(const std::string & tag, const std::string & type, T value) {
		return addNumericTag(tag, type, static_cast<double>(value));
	}
	/**@brief Remove a tag
	 * @return false if the record doesn't have it
	 */
	bool RemoveTag(const std::string & tag);

	/**@brief Whether the record has per-base qualities (Qualities is filled and matches QueryBases)
	 */
	bool HasQualities() const;
	/**@brief The qualities as text, each score plus offset (33 gives FASTQ text); empty when there are none
	 */
	std::string GetQualitiesString(uint8_t offset = 33) const;

	/**@brief QueryBases laid out along the reference by the CIGAR, what BamTools stored in AlignedBases
	 *
	 * Built from QueryBases and CigarData on each call (BamTools built it for every record read):
	 * M/I/=/X copy query bases, D gives '-', P '*', N 'N', soft clips are dropped. Empty when there is
	 * no sequence. Throws on an invalid CIGAR operation.
	 */
	std::string GetAlignedBases() const;
	/**@brief GetAlignedBases().size() without building it: the M, I, =, X, D, P and N lengths, 0 when there is no sequence
	 */
	uint32_t GetAlignedBasesLength() const;

private:
	bool getNumericTag(const std::string & tag, double & value, bool & isFloat) const;
	bool addNumericTag(const std::string & tag, const std::string & type, double value);
	/**@brief Offset of the tag's type byte in TagData, or std::string::npos
	 */
	size_t findTag(const std::string & tag) const;
};

}  // namespace njhseq
