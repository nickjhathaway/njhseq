#pragma once
//
// Walk a PMO without building a DOM, for consumers that only need a few fields
// out of a file too large to hold twice.
//
// pmo::readPmo parses the whole document into a PortableMicrohaplotypeObject, which
// holds every field of every record in memory at once. On a reference-sized PMO that
// is far more memory than a consumer wanting a few fields has any use for, and the
// time to build the objects it then discards. Walking keeps only what the derived
// class asks for. Use readPmo whenever the whole object is wanted: it validates,
// this does not.
//
// PMO KEYS SERIALIZE ALPHABETICALLY, WHICH SETS TWO TRAPS. This class exists so
// that each is answered once rather than in every consumer.
//
//   1. detected_microhaplotypes is the FIRST top-level key, ahead of
//      library_sample_info and specimen_info. Nothing a detection refers to is
//      known while the detections stream past, so a walker cannot resolve a
//      sample's specimen, country or year during the walk. Collect detections
//      against the library_sample_id and join afterwards, once walk() returns.
//
//   2. Within a target_results element "mhaps" precedes "mhaps_target_id", so at
//      the end of the mhaps array the target is still the PREVIOUS one. A consumer
//      that flushes there attributes every block to the wrong target; because the
//      blocks are merely shifted, per-sample and per-population totals still come
//      out right and only the per-allele breakdown is wrong, which is why the
//      mistake survives every cheap sanity check. This class buffers a target's
//      mhaps and delivers them from detectedTarget() at the end of the
//      target_results OBJECT, by which point the id has been read.
//

#include "njhseq/objects/BioDataObject/pmo/pmo.hpp"
#include "njhseq/IO/InputStream.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace njhseq::pmo {

/**@brief One detected microhaplotype, as it appears in detected_microhaplotypes
 */
struct WalkedMhap {
	uint32_t mhap_id_{std::numeric_limits<uint32_t>::max()};
	uint32_t reads_{std::numeric_limits<uint32_t>::max()};
};

/**@brief A SAX walk over a PMO; derive and override the hooks you want
 *
 * The hooks fire where the record they describe is COMPLETE, so a hook never sees a
 * half-filled object. Scalars arrive first through scalarString/scalarUnsigned/
 * scalarDouble, keyed by their own key and by the name of the object they sit in, and
 * then the enclosing record's hook fires; a derived class accumulates the scalars it
 * cares about into members and consumes them when the record closes.
 *
 * The context of a scalar is the key of the object or array that encloses it, so a
 * "seq" inside representative_microhaplotypes has context "microhaplotypes", and that
 * is what distinguishes it from any other "seq" in the format.
 *
 * Nothing here validates. A walked PMO that readPmo would reject is walked anyway,
 * apart from JSON that will not parse at all, which throws.
 */
class PmoWalker {
public:
	PmoWalker() = default;
	PmoWalker(const PmoWalker &) = delete;
	PmoWalker & operator=(const PmoWalker &) = delete;
	virtual ~PmoWalker() = default;

	/**@brief Walk a PMO file, gzipped or not
	 */
	void walk(const bfs::path & fnp);

	/**@brief Walk a PMO already open as a stream
	 */
	void walk(std::istream & in);

protected:
	/**@brief One library sample's detections for ONE target
	 *
	 * Called at the end of each target_results element, which is the first moment the
	 * target id is known; see trap 2 above. The mhaps are in file order.
	 */
	virtual void detectedTarget(uint32_t /*library_sample_id*/, uint32_t /*mhaps_target_id*/,
	                            const std::vector<WalkedMhap> & /*mhaps*/) {
	}

	/**@brief A string scalar, under key, inside the object or array named by context
	 */
	virtual void scalarString(const std::string & /*key*/, const std::string & /*context*/,
	                          const std::string & /*value*/) {
	}

	/**@brief An integer scalar; a negative JSON integer arrives clamped to 0
	 */
	virtual void scalarUnsigned(const std::string & /*key*/, const std::string & /*context*/,
	                            uint64_t /*value*/) {
	}

	virtual void scalarDouble(const std::string & /*key*/, const std::string & /*context*/,
	                          double /*value*/) {
	}

	/**@brief An object named by context just closed, every scalar of it delivered
	 *
	 * The useful ones are the elements of the format's arrays: library_sample_info,
	 * specimen_info, target_info, targets, microhaplotypes, panel_info. Inside an array
	 * the context of an element is the array's key, so each element of specimen_info
	 * closes as "specimen_info".
	 */
	virtual void objectEnd(const std::string & /*context*/) {
	}

public:
	// ---- the nlohmann SAX surface. Public because sax_parse calls it; not for callers.
	bool null();
	bool boolean(bool value);
	bool number_integer(int64_t value);
	bool number_unsigned(uint64_t value);
	bool number_float(double value, const std::string & s);
	bool string(std::string & value);
	bool binary(nlohmann::json::binary_t & value);
	bool start_object(std::size_t elements);
	bool end_object();
	bool start_array(std::size_t elements);
	bool end_array();
	bool key(std::string & value);
	bool parse_error(std::size_t position, const std::string & last_token,
	                 const nlohmann::detail::exception & ex);

private:
	std::vector<std::string> contextKey_;
	std::vector<bool> contextIsArray_;
	std::string currentKey_;

	uint32_t currentLibrarySampleId_{std::numeric_limits<uint32_t>::max()};
	uint32_t currentTargetId_{std::numeric_limits<uint32_t>::max()};
	uint32_t pendingMhapId_{std::numeric_limits<uint32_t>::max()};
	uint32_t pendingReads_{std::numeric_limits<uint32_t>::max()};
	std::vector<WalkedMhap> targetBuffer_;

	[[nodiscard]] const std::string & context() const;
};

}  // namespace njhseq::pmo
