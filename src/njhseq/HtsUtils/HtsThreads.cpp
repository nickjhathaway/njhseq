/*
 * HtsThreads.cpp
 *
 *  Created on: Dec 3, 2026
 *      Author: nick
 */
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


#include "HtsThreads.hpp"

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <thread>

namespace njhseq {
namespace htsThreads {

namespace {

// static initialization runs on the main thread, before main()
const std::thread::id mainThreadId = std::this_thread::get_id();

}  // namespace

bool onMainThread() {
	return std::this_thread::get_id() == mainThreadId;
}

uint32_t fromEnv(uint32_t fallback) {
	const char * env = std::getenv("NJHSEQ_BAM_THREADS");
	if (nullptr != env && '\0' != env[0]) {
		try {
			return static_cast<uint32_t>(std::stoul(env));
		} catch (const std::exception &) {
			// not a number, keep the default
		}
	}
	return fallback;
}

}  // namespace htsThreads
}  // namespace njhseq
