/*
 * BamAlignment.cpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  The field semantics, GetEndPosition() and the AlignedBases layout follow BamTools'
 *  BamAlignment (https://github.com/pezmaster31/bamtools), under its license:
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

#include "BamAlignment.hpp"

#include <stdexcept>

#include <cstring>

namespace njhseq {

namespace {
constexpr uint32_t flagPaired = 0x1;
constexpr uint32_t flagProperPair = 0x2;
constexpr uint32_t flagUnmapped = 0x4;
constexpr uint32_t flagMateUnmapped = 0x8;
constexpr uint32_t flagReverse = 0x10;
constexpr uint32_t flagMateReverse = 0x20;
constexpr uint32_t flagFirstMate = 0x40;
constexpr uint32_t flagSecondMate = 0x80;
constexpr uint32_t flagSecondary = 0x100;
constexpr uint32_t flagFailedQC = 0x200;
constexpr uint32_t flagDuplicate = 0x400;
constexpr uint32_t flagSupplementary = 0x800;

/**@brief Bytes taken by one value of a fixed-size tag type, 0 for Z, H and B
 */
size_t tagValueSize(char type) {
	switch (type) {
	case 'A':
	case 'c':
	case 'C':
		return 1;
	case 's':
	case 'S':
		return 2;
	case 'i':
	case 'I':
	case 'f':
		return 4;
	default:
		return 0;
	}
}

/**@brief Size of the value that starts at valuePos (just after the type byte), or npos if it runs past the end
 */
size_t tagValueBytes(const std::string & tagData, size_t valuePos, char type) {
	const size_t fixedSize = tagValueSize(type);
	if (fixedSize > 0) {
		return valuePos + fixedSize <= tagData.size() ? fixedSize : std::string::npos;
	}
	if ('Z' == type || 'H' == type) {
		const size_t nulPos = tagData.find('\0', valuePos);
		return std::string::npos == nulPos ? std::string::npos : nulPos - valuePos + 1;
	}
	if ('B' == type) {
		// subtype, int32 count, then count values
		if (valuePos + 5 > tagData.size()) {
			return std::string::npos;
		}
		const char subType = tagData[valuePos];
		int32_t count = 0;
		std::memcpy(&count, tagData.data() + valuePos + 1, sizeof(count));
		const size_t subSize = tagValueSize(subType);
		if (0 == subSize || count < 0) {
			return std::string::npos;
		}
		const size_t total = 5 + subSize * static_cast<size_t>(count);
		return valuePos + total <= tagData.size() ? total : std::string::npos;
	}
	return std::string::npos;
}

}  // namespace

bool BamAlignment::IsDuplicate() const {
	return AlignmentFlag & flagDuplicate;
}
bool BamAlignment::IsFailedQC() const {
	return AlignmentFlag & flagFailedQC;
}
bool BamAlignment::IsFirstMate() const {
	return AlignmentFlag & flagFirstMate;
}
bool BamAlignment::IsMapped() const {
	return !(AlignmentFlag & flagUnmapped);
}
bool BamAlignment::IsMateMapped() const {
	return !(AlignmentFlag & flagMateUnmapped);
}
bool BamAlignment::IsMateReverseStrand() const {
	return AlignmentFlag & flagMateReverse;
}
bool BamAlignment::IsPaired() const {
	return AlignmentFlag & flagPaired;
}
bool BamAlignment::IsProperPair() const {
	return AlignmentFlag & flagProperPair;
}
bool BamAlignment::IsReverseStrand() const {
	return AlignmentFlag & flagReverse;
}
bool BamAlignment::IsSecondMate() const {
	return AlignmentFlag & flagSecondMate;
}
bool BamAlignment::IsSecondary() const {
	return AlignmentFlag & flagSecondary;
}
bool BamAlignment::IsSupplementary() const {
	return AlignmentFlag & flagSupplementary;
}
bool BamAlignment::IsPrimaryAlignment() const {
	return !(AlignmentFlag & (flagSecondary | flagSupplementary));
}

uint32_t BamAlignment::GetEndPosition(bool usePadded, bool closedInterval) const {
	if (NoPosition == Position) {
		return NoPosition;
	}
	uint32_t alignEnd = Position;
	for (const auto & op : CigarData) {
		switch (op.Type) {
		case 'D':
		case 'M':
		case 'X':
		case 'N':
		case '=':
			alignEnd += op.Length;
			break;
		case 'I':
			if (usePadded) {
				alignEnd += op.Length;
			}
			break;
		default:
			break;
		}
	}
	if (closedInterval) {
		alignEnd -= 1;
	}
	return alignEnd;
}

bool BamAlignment::HasQualities() const {
	return !Qualities.empty() && Qualities.size() == QueryBases.size();
}

std::string BamAlignment::GetQualitiesString(uint8_t offset) const {
	std::string ret(Qualities.size(), ' ');
	for (size_t pos = 0; pos < Qualities.size(); ++pos) {
		ret[pos] = static_cast<char>(Qualities[pos] + offset);
	}
	return ret;
}

std::string BamAlignment::GetAlignedBases() const {
	std::string ret;
	if (QueryBases.empty() || "*" == QueryBases) {
		return ret;
	}
	ret.reserve(GetAlignedBasesLength());
	size_t queryPos = 0;
	for (const auto & op : CigarData) {
		switch (op.Type) {
		case 'M':
		case 'I':
		case '=':
		case 'X':
			ret.append(QueryBases, queryPos, op.Length);
			queryPos += op.Length;
			break;
		case 'S':
			queryPos += op.Length;
			break;
		case 'D':
			ret.append(op.Length, '-');
			break;
		case 'P':
			ret.append(op.Length, '*');
			break;
		case 'N':
			ret.append(op.Length, 'N');
			break;
		case 'H':
			break;
		default:
			throw std::runtime_error(std::string(__PRETTY_FUNCTION__) + ", invalid CIGAR operation '" + op.Type + "' in " + Name);
		}
	}
	return ret;
}

uint32_t BamAlignment::GetAlignedBasesLength() const {
	if (QueryBases.empty() || "*" == QueryBases) {
		return 0;
	}
	uint32_t ret = 0;
	for (const auto & op : CigarData) {
		switch (op.Type) {
		case 'M':
		case 'I':
		case '=':
		case 'X':
		case 'D':
		case 'P':
		case 'N':
			ret += op.Length;
			break;
		default:
			break;
		}
	}
	return ret;
}

size_t BamAlignment::findTag(const std::string & tag) const {
	if (2 != tag.size()) {
		return std::string::npos;
	}
	size_t pos = 0;
	while (pos + 3 <= TagData.size()) {
		const char type = TagData[pos + 2];
		if (TagData[pos] == tag[0] && TagData[pos + 1] == tag[1]) {
			return pos + 2;
		}
		const size_t valueBytes = tagValueBytes(TagData, pos + 3, type);
		if (std::string::npos == valueBytes) {
			return std::string::npos;
		}
		pos += 3 + valueBytes;
	}
	return std::string::npos;
}

std::vector<std::string> BamAlignment::GetTagNames() const {
	std::vector<std::string> ret;
	size_t pos = 0;
	while (pos + 3 <= TagData.size()) {
		ret.emplace_back(TagData.substr(pos, 2));
		const size_t valueBytes = tagValueBytes(TagData, pos + 3, TagData[pos + 2]);
		if (std::string::npos == valueBytes) {
			break;
		}
		pos += 3 + valueBytes;
	}
	return ret;
}

bool BamAlignment::HasTag(const std::string & tag) const {
	return std::string::npos != findTag(tag);
}

bool BamAlignment::GetTagType(const std::string & tag, char & type) const {
	const size_t typePos = findTag(tag);
	if (std::string::npos == typePos) {
		return false;
	}
	type = TagData[typePos];
	return true;
}

bool BamAlignment::GetTag(const std::string & tag, std::string & value) const {
	const size_t typePos = findTag(tag);
	if (std::string::npos == typePos) {
		return false;
	}
	const char type = TagData[typePos];
	if ('Z' != type && 'H' != type) {
		return false;
	}
	const size_t valuePos = typePos + 1;
	const size_t nulPos = TagData.find('\0', valuePos);
	if (std::string::npos == nulPos) {
		return false;
	}
	value = TagData.substr(valuePos, nulPos - valuePos);
	return true;
}

bool BamAlignment::AddTag(const std::string & tag, const std::string & type, const std::string & value) {
	if (2 != tag.size() || ("Z" != type && "H" != type) || HasTag(tag)) {
		return false;
	}
	TagData.append(tag);
	TagData.push_back(type.front());
	TagData.append(value);
	TagData.push_back('\0');
	return true;
}

bool BamAlignment::addNumericTag(const std::string & tag, const std::string & type, double value) {
	if (2 != tag.size() || 1 != type.size() || HasTag(tag)) {
		return false;
	}
	const char typeCode = type.front();
	std::string bytes;
	auto appendAs = [&bytes](auto v) {
		bytes.append(reinterpret_cast<const char *>(&v), sizeof(v));
	};
	switch (typeCode) {
	case 'A':
	case 'c':
		appendAs(static_cast<int8_t>(value));
		break;
	case 'C':
		appendAs(static_cast<uint8_t>(value));
		break;
	case 's':
		appendAs(static_cast<int16_t>(value));
		break;
	case 'S':
		appendAs(static_cast<uint16_t>(value));
		break;
	case 'i':
		appendAs(static_cast<int32_t>(value));
		break;
	case 'I':
		appendAs(static_cast<uint32_t>(value));
		break;
	case 'f':
		appendAs(static_cast<float>(value));
		break;
	default:
		return false;
	}
	TagData.append(tag);
	TagData.push_back(typeCode);
	TagData.append(bytes);
	return true;
}

bool BamAlignment::RemoveTag(const std::string & tag) {
	const size_t typePos = findTag(tag);
	if (std::string::npos == typePos) {
		return false;
	}
	const size_t valueBytes = tagValueBytes(TagData, typePos + 1, TagData[typePos]);
	if (std::string::npos == valueBytes) {
		return false;
	}
	TagData.erase(typePos - 2, 3 + valueBytes);
	return true;
}

bool BamAlignment::getNumericTag(const std::string & tag, double & value, bool & isFloat) const {
	const size_t typePos = findTag(tag);
	if (std::string::npos == typePos) {
		return false;
	}
	const char type = TagData[typePos];
	const size_t valuePos = typePos + 1;
	if (std::string::npos == tagValueBytes(TagData, valuePos, type)) {
		return false;
	}
	const char * valData = TagData.data() + valuePos;
	isFloat = false;
	switch (type) {
	case 'A':
	case 'c': {
		int8_t v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		return true;
	}
	case 'C': {
		uint8_t v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		return true;
	}
	case 's': {
		int16_t v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		return true;
	}
	case 'S': {
		uint16_t v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		return true;
	}
	case 'i': {
		int32_t v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		return true;
	}
	case 'I': {
		uint32_t v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		return true;
	}
	case 'f': {
		float v = 0;
		std::memcpy(&v, valData, sizeof(v));
		value = v;
		isFloat = true;
		return true;
	}
	default:
		return false;
	}
}

}  // namespace njhseq
