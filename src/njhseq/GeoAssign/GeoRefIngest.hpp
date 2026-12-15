#pragma once
//
// Streaming reference ingest: a PMO walked straight into the structures geo-assign
// needs, with no intermediate DOM. pmo::readPmo would first build the whole object,
// every field of every record, only for this to keep a few of them; walking costs a
// fraction of that memory and of the time spent constructing what it would discard.
//
// The two ordering traps that PMO's alphabetical keys set are answered by
// pmo::PmoWalker, which this derives from; its header states them. The one that still
// shows here is the first: populations cannot be resolved while the detections stream
// past, so detections land in a level-agnostic sparse store and the populations are
// resolved afterwards from specimenCountry/specimenYear. That store is what
// cross-validation needs anyway.
//

#include "njhseq/objects/BioDataObject/pmo/pmoWalker.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace njhseq {
namespace geoassign {

inline constexpr uint32_t DEFAULT_MIN_READS = 10;    // AssignParams.min_reads
inline constexpr double   DEFAULT_MIN_WSAF  = 0.01;  // AssignParams.min_wsaf

struct Obs {                 // 16 bytes
  uint32_t samp;
  uint16_t tar;              /**< position in representative_microhaplotypes.targets*/
  uint16_t hap;              /**< mhap_id within that target*/
  double   wsaf;             /**< double, not float: keeps agreement with Python exact*/
};

/**@brief A reference PMO walked into the sparse store, with per-locus WSAF
 */
class RefIngest : public pmo::PmoWalker {
 public:
  uint32_t minReads = DEFAULT_MIN_READS;
  double   minWsaf  = DEFAULT_MIN_WSAF;

  std::vector<Obs>         obs;              /**< the sparse per-sample store*/
  std::vector<std::string> sampleName;       /**< by library_sample_id*/
  std::vector<uint32_t>    sampleSpecimen;   /**< by library_sample_id*/
  std::vector<std::string> specimenCountry;  /**< by specimen_id*/
  std::vector<std::string> specimenYear;
  std::vector<std::string> targetName;       /**< by target_info id*/
  std::vector<uint32_t>    hapsPerRepTarget; /**< by rep target position*/
  std::vector<uint32_t>    repTargetId;      /**< rep position -> target_info id*/
  std::vector<std::string> repHapSeqs;       /**< flat, grouped by rep target position*/
  uint64_t rawObs = 0;

  /**@brief first allele slot of a rep target within repHapSeqs
   */
  [[nodiscard]] std::vector<uint64_t> repTargetOffsets() const {
    std::vector<uint64_t> off(hapsPerRepTarget.size(), 0);
    uint64_t acc = 0;
    for (size_t t = 0; t < hapsPerRepTarget.size(); ++t) { off[t] = acc; acc += hapsPerRepTarget[t]; }
    return off;
  }

 protected:
  // all mhaps of one target arrive together, so the per-locus WSAF normalisation is local
  void detectedTarget(uint32_t librarySampleId, uint32_t targetId,
                      const std::vector<pmo::WalkedMhap>& mhaps) override {
    if (mhaps.empty()) return;
    double total = 0;
    for (const auto& h : mhaps) total += h.reads_;
    rawObs += mhaps.size();
    if (total <= 0) return;
    double kept = 0;
    const size_t first = obs.size();
    for (const auto& h : mhaps) {
      const double w = h.reads_ / total;
      if (h.reads_ < minReads || w < minWsaf) continue;
      obs.push_back(Obs{librarySampleId, uint16_t(targetId), uint16_t(h.mhap_id_), w});
      kept += w;
    }
    if (kept > 0)
      for (size_t i = first; i < obs.size(); ++i) obs[i].wsaf /= kept;
  }

  void scalarUnsigned(const std::string& key, const std::string& /*context*/,
                      uint64_t v) override {
    if      (key == "specimen_id") elemSpecimenId_  = uint32_t(v);
    else if (key == "target_id")   elemRepTargetId_ = uint32_t(v);
  }

  void scalarString(const std::string& key, const std::string& context,
                    const std::string& v) override {
    if      (key == "library_sample_name") elemSampleName_ = v;
    else if (key == "country")             elemCountry_ = v;
    else if (key == "collection_year")     elemYear_ = v;
    else if (key == "target_name")         elemTargetName_ = v;
    else if (key == "seq" && context == "microhaplotypes") repHapSeqs.push_back(v);
  }

  void objectEnd(const std::string& context) override {
    if (context == "library_sample_info") {
      sampleName.push_back(elemSampleName_);
      sampleSpecimen.push_back(elemSpecimenId_);
      elemSampleName_.clear();
    } else if (context == "specimen_info") {
      specimenCountry.push_back(elemCountry_);
      specimenYear.push_back(elemYear_);
      elemCountry_.clear(); elemYear_.clear();
    } else if (context == "target_info") {
      targetName.push_back(elemTargetName_);
      elemTargetName_.clear();
    } else if (context == "microhaplotypes") {
      ++hapsThisTarget_;
    } else if (context == "targets") {
      hapsPerRepTarget.push_back(hapsThisTarget_);
      repTargetId.push_back(elemRepTargetId_);
      hapsThisTarget_ = 0;
    }
  }

 private:
  std::string elemSampleName_, elemCountry_, elemYear_, elemTargetName_;
  uint32_t elemSpecimenId_ = 0, elemRepTargetId_ = 0, hapsThisTarget_ = 0;
};

}  // namespace geoassign
}  // namespace njhseq
