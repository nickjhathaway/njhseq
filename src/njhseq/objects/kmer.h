#pragma once
/*
 * kmer.h
 *
 *  Created on: Dec 2, 2015
 *      Author: nick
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


#include "njhseq/objects/kmer/kmer.hpp"
#include "njhseq/objects/kmer/kmerMap.hpp"
#include "njhseq/objects/kmer/kmerCalculator.hpp"
#include "njhseq/objects/kmer/kmerInfo.hpp"
#include "njhseq/objects/kmer/KmersSharedBlocks.hpp"
#include "njhseq/objects/kmer/KmerUtils.hpp"
#include "njhseq/objects/kmer/SimpleKmerHash.hpp"
#include "njhseq/objects/kmer/TwoBitKmerEncoder.hpp"
#include "njhseq/objects/kmer/KmerGatherer.hpp"
#include "njhseq/objects/kmer/KmerSetInvertedIndex.hpp"
#include "njhseq/objects/kmer/KmerCollectionReadMatcher.hpp"
#include "njhseq/objects/kmer/KmerCollectionIO.hpp"


