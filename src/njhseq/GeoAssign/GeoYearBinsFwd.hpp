#pragma once
// YearBinPars and BinPlan, forward-declared for geo_pipeline.hpp.
//
// geo_yearbins.hpp includes geo_pipeline.hpp (it needs AlleleTable), so the pipeline
// cannot include it back. The shared types live here instead.

#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace njhseq {
namespace geoassign {

enum class SepMode { yearMatched, pooled };
enum class Linkage { complete, pooled };
enum class MergeTest { threshold, permutation };

/**@brief How one unit's years were grouped, and why*/
struct BinPlan {
  std::string unit;
  std::vector<std::vector<int32_t>> bins;
  double threshold = 0;
  double separation = 0;
  /**@brief each merge as (label a, label b, the D it was made at)*/
  std::vector<std::tuple<std::string, std::string, double>> merges;
  [[nodiscard]] std::map<int32_t, std::string> mapping() const;
};

struct YearBinPars {
  double alpha = 1.0;
  double minD = 0.03;
  /**@brief when finite, the same threshold everywhere and separation is not measured*/
  double fixedD = std::numeric_limits<double>::quiet_NaN();
  uint32_t minBinN = 10;
  uint32_t minYearMatchN = 25;
  SepMode sepMode = SepMode::yearMatched;
  Linkage linkage = Linkage::complete;
  MergeTest mergeTest = MergeTest::threshold;
  uint32_t nPerm = 50;
  double permAlpha = 0.05;
  uint64_t seed = 0;
  uint32_t nJobs = 1;
  /**@brief permutations supplied from outside, for exact comparison; see perm_probe*/
  const std::vector<std::vector<uint32_t>>* suppliedPerms = nullptr;
};

}  // namespace geoassign
}  // namespace njhseq
