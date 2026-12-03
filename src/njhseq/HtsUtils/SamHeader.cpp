/*
 * SamHeader.cpp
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

#include "SamHeader.hpp"

#include <sstream>

namespace njhseq {

namespace {

std::vector<std::string> splitLines(const std::string & text) {
	std::vector<std::string> ret;
	std::stringstream ss(text);
	std::string line;
	while (std::getline(ss, line)) {
		if (!line.empty() && '\r' == line.back()) {
			line.pop_back();
		}
		if (!line.empty()) {
			ret.emplace_back(line);
		}
	}
	return ret;
}

std::vector<std::string> splitTabs(const std::string & line) {
	std::vector<std::string> ret;
	size_t start = 0;
	while (true) {
		const size_t tab = line.find('\t', start);
		ret.emplace_back(line.substr(start, std::string::npos == tab ? std::string::npos : tab - start));
		if (std::string::npos == tab) {
			break;
		}
		start = tab + 1;
	}
	return ret;
}

bool startsWith(const std::string & line, const std::string & prefix) {
	return 0 == line.compare(0, prefix.size(), prefix);
}

}  // namespace

SamHeader::SamHeader(const std::string & text) :
		text_(text) {
	parse();
}

const std::string & SamHeader::ToString() const {
	return text_;
}

void SamHeader::parse() {
	ReadGroups.clear();
	Sequences.clear();
	for (const auto & line : splitLines(text_)) {
		if (startsWith(line, "@RG\t")) {
			SamReadGroup rg;
			const auto toks = splitTabs(line);
			for (size_t pos = 1; pos < toks.size(); ++pos) {
				if (toks[pos].size() < 3 || ':' != toks[pos][2]) {
					continue;
				}
				const std::string key = toks[pos].substr(0, 2);
				const std::string val = toks[pos].substr(3);
				rg.Fields.emplace_back(key, val);
				if ("ID" == key) {
					rg.ID = val;
				} else if ("SM" == key) {
					rg.Sample = val;
				}
			}
			ReadGroups.emplace_back(rg);
		} else if (startsWith(line, "@SQ\t")) {
			RefData ref;
			for (const auto & tok : splitTabs(line)) {
				if (startsWith(tok, "SN:")) {
					ref.RefName = tok.substr(3);
				} else if (startsWith(tok, "LN:")) {
					ref.RefLength = static_cast<uint32_t>(std::stoull(tok.substr(3)));
				}
			}
			Sequences.emplace_back(ref);
		}
	}
}

void SamHeader::SetSequences(const RefVector & refs) {
	std::string sqLines;
	for (const auto & ref : refs) {
		sqLines += "@SQ\tSN:" + ref.RefName + "\tLN:" + std::to_string(ref.RefLength) + "\n";
	}
	std::string out;
	bool placed = false;
	const auto lines = splitLines(text_);
	for (const auto & line : lines) {
		if (startsWith(line, "@SQ\t")) {
			if (!placed) {
				out += sqLines;
				placed = true;
			}
			continue;
		}
		if (!placed && !startsWith(line, "@HD\t")) {
			out += sqLines;
			placed = true;
		}
		out += line + "\n";
	}
	if (!placed) {
		out += sqLines;
	}
	text_ = out;
	parse();
}

}  // namespace njhseq
