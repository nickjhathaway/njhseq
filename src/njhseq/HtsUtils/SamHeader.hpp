#pragma once
/*
 * SamHeader.hpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  A SAM header: its text plus the parsed read groups and reference sequences. Replaces the
 *  parts of BamTools' SamHeader that njhseq and its users need.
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

#include <string>
#include <utility>
#include <vector>

#include "njhseq/HtsUtils/BamAlignment.hpp"

namespace njhseq {

/**@brief An @RG header line
 *
 */
struct SamReadGroup {
	std::string ID;      //!< the ID field
	std::string Sample;  //!< the SM field, empty if absent
	std::vector<std::pair<std::string, std::string>> Fields;  //!< every field in line order, ID and SM included
};

class SamHeader {
public:
	SamHeader() = default;
	/**@brief Parse SAM header text (lines starting with @)
	 */
	explicit SamHeader(const std::string & text);

	std::vector<SamReadGroup> ReadGroups;  //!< the @RG lines, in order
	RefVector Sequences;                   //!< the @SQ lines' names and lengths, in order

	/**@brief The header as SAM text
	 */
	const std::string & ToString() const;

	/**@brief Replace the @SQ lines with these references (other lines keep their places; the new
	 * @SQ lines go where the first old one was, or after @HD if there were none)
	 */
	void SetSequences(const RefVector & refs);

private:
	std::string text_;
	void parse();
};

}  // namespace njhseq
