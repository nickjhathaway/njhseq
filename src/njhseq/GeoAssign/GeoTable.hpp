#pragma once
// The allele table: the one in-memory form both input paths produce.
//
// Test data arrives either as a PMO or as a flat allele table, and the rest of the
// pipeline must not be able to tell which. So both loaders produce an AlleleTable and
// everything downstream takes that.
//
// Ports microhapgeo.lib.alleles (read_allele_table, compute_wsaf, filter_and_renorm,
// prepare, trim_sequences, allele_overlap) and pipeline.restrict_panel.

#include "njhseq/GeoAssign/GeoRefIngest.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace njhseq {
namespace geoassign {

/**@brief Column names in a flat allele table
 *
 * Defaults are the package's own. PathWeaver tables use s_Sample / p_name /
 * h_Consensus / c_ReadCnt, which is the same shape under different names, so the names
 * are parameters rather than constants.
 */
struct AlleleTableCols {
  std::string sample = "library_sample_name";
  std::string locus  = "target_name";
  std::string allele = "seq";
  std::string reads  = "reads";
};

/**@brief One prepared observation: a sample's allele at a locus, with its within-sample
 *        allele frequency
 */
struct AlleleObs {
  uint32_t samp;
  uint32_t locus;
  uint32_t allele;   /**< index into alleleSeq*/
  double   reads;
  double   wsaf;
};

/**@brief Interned allele observations for one data set
 */
struct AlleleTable {
  std::vector<std::string> sampleName;
  std::vector<std::string> locusName;
  std::vector<std::string> alleleSeq;   /**< globally interned by (locus, sequence)*/
  std::vector<AlleleObs> obs;
  /**@brief whether `reads` is populated
   *
   * A flat table carries read counts; the PMO ingest discards them, keeping only wsaf,
   * because holding 7.3M read counts is the memory it was written to avoid. Everything
   * downstream uses wsaf only, so the one place this matters is re-merging after a trim.
   */
  bool hasReads = true;

  [[nodiscard]] size_t nSamples() const { return sampleName.size(); }
  [[nodiscard]] size_t nLoci() const { return locusName.size(); }
  [[nodiscard]] const std::string& seqOf(const AlleleObs& o) const {
    return alleleSeq[o.allele];
  }
};

/**@brief Read a flat allele table, gzipped or not
 *
 * Reads raw read counts; call prepare() to get wsaf, filtering and renormalisation.
 */
[[nodiscard]] AlleleTable readAlleleTable(const std::string& fnp,
                                          const AlleleTableCols& cols = {});

/**@brief Build an allele table from an ingested PMO
 *
 * The streaming ingest already filters and renormalises as it walks, for the memory
 * reasons in GeoRefIngest.hpp, so this does not re-prepare. prepareIsDone is therefore
 * true for a table built this way.
 */
[[nodiscard]] AlleleTable alleleTableFromPmo(const RefIngest& h);

/**@brief Where every sample was collected, and when, where there is a year
 *
 * Two sources fill this and nothing downstream can tell which did: a metadata TSV, or a
 * PMO's own specimen_info. A reference PMO already states the country and collection
 * year of every specimen it holds, so requiring a TSV alongside it is requiring the
 * caller to restate what the file says -- and to keep the two in agreement by hand.
 */
struct SampleMeta {
  std::unordered_map<std::string, std::string> country;
  std::unordered_map<std::string, int32_t> year;

  [[nodiscard]] bool empty() const { return country.empty(); }

  /**@brief Let `other` win wherever it speaks, and keep this one's entries elsewhere
   *
   * The caller is the authority on precedence, which is why this does not pick: an
   * explicit TSV overlays what a PMO said, and a second PMO fills in samples the first
   * did not carry.
   */
  void overlay(const SampleMeta& other) {
    for (const auto& ent : other.country) country[ent.first] = ent.second;
    for (const auto& ent : other.year) year[ent.first] = ent.second;
  }

  /**@brief How many of these names this carries a country for
   *
   * Reported rather than assumed: a reference labelled for none of its samples builds an
   * empty model, and the error that surfaces from that is about populations, not metadata.
   */
  [[nodiscard]] size_t nLabelled(const std::vector<std::string>& names) const {
    size_t have = 0;
    for (const auto& name : names) {
      const auto found = country.find(name);
      if (found != country.end() && !found->second.empty()) ++have;
    }
    return have;
  }
};

/**@brief Load either a PMO or a flat allele table, whichever the suffix says
 *
 * The test set and the reference may each be supplied in either form, and nothing below
 * this sees the difference. A name ending .json or .json.gz is walked as a PMO (already
 * filtered and renormalised by the walk), anything else is read as a flat table and
 * prepared here, so the result is ready to use either way.
 *
 * This is one function because it was six, one per probe, and they had already drifted:
 * three accepted a gzipped PMO and two read it as an allele table, which fails with a
 * confusing column error rather than saying the file is a PMO.
 *
 * @param fnp the file
 * @param kindOut when not null, "PMO" or "allele table", for reporting
 * @param metaOut when not null, the metadata the file itself carries: a PMO's
 *        specimen_info, or empty for a flat table, which carries none. Free for a PMO,
 *        since the walk passes specimen_info either way
 * @param cols column names, for the flat-table case
 * @param minReads reads below which an allele is dropped, for the flat-table case
 * @param minWsaf wsaf below which an allele is dropped, for the flat-table case
 */
[[nodiscard]] AlleleTable loadAlleleTableOrPmo(const std::string& fnp,
                                               std::string* kindOut = nullptr,
                                               SampleMeta* metaOut = nullptr,
                                               const AlleleTableCols& cols = {},
                                               uint32_t minReads = DEFAULT_MIN_READS,
                                               double minWsaf = DEFAULT_MIN_WSAF);

/**@brief sample -> country and collection year, from a TSV
 *
 * Needs library_sample_name and country columns; collection_year is taken when present
 * and parseable and left out otherwise, because a sample with no year is not an error,
 * it just cannot take part in year binning.
 */
[[nodiscard]] SampleMeta readSampleMeta(const std::string& fnp);

/**@brief The same, out of an ingested PMO's specimen_info
 *
 * A library sample inherits its specimen's country and collection year, which is the
 * relation PMO already states: library_sample_info carries specimen_id, and the place
 * and date belong to the specimen, not to the library made from it.
 */
[[nodiscard]] SampleMeta sampleMetaFromPmo(const RefIngest& h);

/**@brief wsaf per (sample, locus), then drop weak alleles and renormalise
 *
 * Identical in effect to the rule RefIngest applies inline while streaming: sum reads
 * per (sample, locus), drop an allele below either threshold, renormalise what is left
 * so wsaf sums to 1 again. Duplicate (sample, locus, allele) rows are summed first.
 */
void prepare(AlleleTable& t, uint32_t minReads = DEFAULT_MIN_READS,
             double minWsaf = DEFAULT_MIN_WSAF,
             const std::vector<std::string>& dropLoci = {});

/**@brief Keep only the named samples, compacting every intern table
 *
 * Loci and alleles no longer carried by any kept sample are dropped, not merely left
 * unreferenced: downstream code counts a panel by what the table holds, so leaving an
 * empty locus in place would report a panel the data does not have.
 */
[[nodiscard]] AlleleTable subsetSamples(const AlleleTable& t,
                                        const std::vector<char>& keepSample);

/**@brief Concatenate two tables, re-interning names
 *
 * An allele is interned by (locus, sequence), never by sequence alone, so merging keys on
 * the pair. Keying on the sequence would silently fuse the same sequence seen at two
 * different loci into one allele.
 *
 * A sample present in both keeps one index and takes both tables' observations, so a
 * caller that must not let a sample help build the reference it is scored against has to
 * exclude it BEFORE calling this.
 *
 * Throws if one side carries read counts and the other does not: there is no consistent
 * reading of such a table, and the safe-looking choice of marking it reads-less loses the
 * wsaf of the side that had reads. Prepare each side first and concatenate the results;
 * prepare only ever works within a (sample, locus), so doing it per side is equivalent to
 * doing it once on the whole.
 */
[[nodiscard]] AlleleTable concatTables(const AlleleTable& a, const AlleleTable& b);

/**@brief Cut both tables to the loci they share
 *
 * Both sides, not just the test: restricting the reference is what makes the coverage
 * table — and so the usable-locus panel under intersect — describe the panel actually
 * being scored.
 */
void restrictPanel(AlleleTable& ref, AlleleTable& test,
                   const std::vector<std::string>& keepLoci = {});

/**@brief How well a test set's alleles are represented in a reference
 *
 * A near-zero matchedFrac almost always means the two tables were trimmed differently
 * rather than that the parasites are unrelated.
 */
struct Overlap {
  size_t refLoci = 0, testLoci = 0, sharedLoci = 0;
  size_t testAlleles = 0, matchedAlleles = 0;
  double matchedFrac = 0.0;      /**< over DISTINCT (locus, allele) pairs*/
  double matchedWsafFrac = 0.0;  /**< over observations, weighted by wsaf*/
};

[[nodiscard]] Overlap alleleOverlap(const AlleleTable& ref, const AlleleTable& test);

/**@brief Trim `front` and `back` bases off every allele, then re-merge
 *
 * Trimming merges alleles that differed only in the trimmed positions, so the weight
 * behind them has to be re-combined; that is why a trim has to precede fitting.
 *
 * With read counts, reads are summed and wsaf recomputed and re-filtered. Without them,
 * summing wsaf is not an approximation but the exact same answer: the merged allele's
 * reads would be the sum of its parts over an unchanged per-locus total, so its wsaf is
 * the sum of theirs. Neither threshold can newly bite either, since merging only raises
 * an allele's weight.
 *
 * @return how many allele slots disappeared into others
 */
uint64_t applyTrim(AlleleTable& t, uint32_t front, uint32_t back,
                   uint32_t minReads = DEFAULT_MIN_READS,
                   double minWsaf = DEFAULT_MIN_WSAF);

struct TrimPars {
  /**@brief accept a candidate only if it lifts the match rate by at least this much*/
  double minGain = 0.05;
  /**@brief and only if it reaches at least this rate; below it, refuse instead*/
  double acceptRate = 0.50;
  /**@brief skip the search when the untrimmed rate is already this good*/
  double goodEnough = 0.90;
  uint32_t maxOffset = 2;
};

struct TrimResult {
  uint32_t front = 0, back = 0;
  bool toRef = true;             /**< which side was trimmed*/
  bool searched = false;
  bool applied = false;
  double baselineRate = 0.0;
  double bestRate = 0.0;
  uint64_t mergedAlleles = 0;
  double medianLenDiff = 0.0;    /**< ref minus test, a direction hint only*/
  std::string note;
};

/**@brief Find a trim offset that makes the two panels comparable
 *
 * Driven by the exact-match rate, NOT by sequence lengths. Microhaplotypes vary in
 * length within a target -- on the MAD4HATTER reference 222 of 272 targets carry more
 * than one haplotype length, median 3, worst 58 -- so there is no per-target modal
 * length difference to read an offset off. The match rate is uniform in the offset and
 * is what actually matters, so the search optimises it directly.
 *
 * Candidates are tried in order of prior likelihood: (1,1) first, since elucidatornf
 * trims one base off each end of the insert by default, then the asymmetric and wider
 * pairs. Each is tried against both sides, because if the reference is the trimmed side
 * it is the test that needs trimming.
 *
 * Mutates whichever table the winning candidate applies to, and only if it is accepted.
 */
[[nodiscard]] TrimResult detectTrim(AlleleTable& ref, AlleleTable& test,
                                    const TrimPars& pars = {},
                                    uint32_t minReads = DEFAULT_MIN_READS,
                                    double minWsaf = DEFAULT_MIN_WSAF);

/**@brief Everything a caller needs to judge whether an assignment is worth reading
 *
 * A deliverable, not a log line: given any reference and any test set, say what overlaps,
 * what does not, what trim was resolved and how confidently, and refuse outright rather
 * than guess when the overlap is too poor to assign on.
 */
struct MatchReport {
  Overlap before, after;
  TrimResult trim;
  std::vector<std::string> testOnlyLoci;   /**< in the test, absent from the reference*/
  std::vector<std::string> refOnlyLoci;
  bool refuse = false;
  std::string refusal;

  /**@brief human-readable, for the run log and the report file*/
  [[nodiscard]] std::string text() const;
};

/**@brief Match the test panel to the reference, resolving a trim if one is needed
 */
[[nodiscard]] MatchReport matchPanels(AlleleTable& ref, AlleleTable& test,
                                      const TrimPars& pars = {},
                                      uint32_t minReads = DEFAULT_MIN_READS,
                                      double minWsaf = DEFAULT_MIN_WSAF);

}  // namespace geoassign
}  // namespace njhseq
