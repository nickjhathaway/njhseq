#pragma once
/*
 * GeoAssign.h
 *
 *  Created on: Dec 11, 2025
 *      Author: nick
 */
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
//
// Geographic assignment of Plasmodium falciparum infections from microhaplotypes: which
// population a sample's alleles look like they came from, and how confidently.
//
// A port of the MicrohaplotypeGeoAssign Python package (import name microhapgeo), itself
// the microhaplotype form of the method in Liu et al. 2020. All of it is here, the
// research modules included, so nothing has to leave C++: the reference model and the
// scoring, plus cross-validation, year binning, the import scan and locus ranking.
//
// Everything lives in namespace njhseq::geoassign.
//
// The pieces, bottom of the stack upward:
//
//   GeoRefIngest   a reference PMO walked straight into a sparse store, no DOM
//   GeoTable       allele tables, and the same store built from either input
//   GeoLevels      applying a geographic level (country, sub_region, region, ...)
//   GeoCentroids   country centroids compiled in, with soft country-name matching
//   GeoFreqs       the Dirichlet posterior allele-frequency model, and Jost's D
//   GeoScore       per-sample log likelihoods and posteriors over populations
//   GeoGeography   per-level centroids and a continuous location estimate
//   GeoPipeline    assign(): reference plus test in, calls and reports out
//   GeoEvaluate    cross-validation, with grouped splits
//   GeoYearBins    planning place-and-year populations, and the permutation merge test
//   GeoImports     the fold-based import scan, and reference-free outlier flagging
//   GeoLoci        locus differentiation ranking and drug-resistance overlap
//

#include "njhseq/GeoAssign/GeoRefIngest.hpp"
#include "njhseq/GeoAssign/GeoTable.hpp"
#include "njhseq/GeoAssign/GeoLevels.hpp"
#include "njhseq/GeoAssign/GeoCentroids.hpp"
#include "njhseq/GeoAssign/GeoFreqs.hpp"
#include "njhseq/GeoAssign/GeoScore.hpp"
#include "njhseq/GeoAssign/GeoGeography.hpp"
#include "njhseq/GeoAssign/GeoPipeline.hpp"
#include "njhseq/GeoAssign/GeoEvaluate.hpp"
#include "njhseq/GeoAssign/GeoYearBins.hpp"
#include "njhseq/GeoAssign/GeoImports.hpp"
#include "njhseq/GeoAssign/GeoLoci.hpp"
