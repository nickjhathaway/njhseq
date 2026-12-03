#pragma once
/*
 * HtsUtils.h
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  BAM/SAM/CRAM reading through htslib, replacing BamTools (see BamToolsUtils.h)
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

#include "njhseq/HtsUtils/BamAlignment.hpp"
#include "njhseq/HtsUtils/SamHeader.hpp"
#include "njhseq/HtsUtils/BamReader.hpp"
#include "njhseq/HtsUtils/BamWriter.hpp"
#include "njhseq/HtsUtils/BamMerge.hpp"
