#pragma once
/*
 * HtsThreads.hpp
 *
 *  Created on: Dec 3, 2026
 *      Author: nick
 *
 *  Default htslib (de)compression thread counts for BamReader and BamWriter.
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


#include <cstdint>

namespace njhseq {
namespace htsThreads {

/**@brief Whether the calling thread is the program's main thread
 *
 * Readers and writers made on another thread are taken to be one of several workers already
 * using the threads the program was given, so they get no extra htslib threads by default.
 */
bool onMainThread();

/**@brief The NJHSEQ_BAM_THREADS environment variable as read at start up, or fallback when unset or not a number
 */
uint32_t fromEnv(uint32_t fallback);

}  // namespace htsThreads
}  // namespace njhseq
