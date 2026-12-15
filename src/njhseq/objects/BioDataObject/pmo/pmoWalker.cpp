//
// Created by Nicholas Hathaway on 12/11/25.
//

#include "pmoWalker.hpp"

#include <limits>
#include <sstream>
#include <stdexcept>

namespace njhseq::pmo {

namespace {
const std::string emptyContext;
}

const std::string & PmoWalker::context() const {
	return contextKey_.empty() ? emptyContext : contextKey_.back();
}

void PmoWalker::walk(const bfs::path & fnp) {
	InputStream in{InOptions(fnp)};
	walk(in);
}

void PmoWalker::walk(std::istream & in) {
	nlohmann::json::sax_parse(in, this);
}

bool PmoWalker::null() {
	return true;
}

bool PmoWalker::boolean(bool /*value*/) {
	return true;
}

bool PmoWalker::number_integer(int64_t value) {
	return number_unsigned(static_cast<uint64_t>(value < 0 ? 0 : value));
}

bool PmoWalker::number_unsigned(uint64_t value) {
	// the ids the walk itself needs, then the derived class's own
	if ("library_sample_id" == currentKey_) {
		currentLibrarySampleId_ = static_cast<uint32_t>(value);
	} else if ("mhaps_target_id" == currentKey_) {
		currentTargetId_ = static_cast<uint32_t>(value);
	} else if ("mhap_id" == currentKey_) {
		pendingMhapId_ = static_cast<uint32_t>(value);
	} else if ("reads" == currentKey_) {
		pendingReads_ = static_cast<uint32_t>(value);
	}
	scalarUnsigned(currentKey_, context(), value);
	return true;
}

bool PmoWalker::number_float(double value, const std::string & /*s*/) {
	scalarDouble(currentKey_, context(), value);
	return true;
}

bool PmoWalker::string(std::string & value) {
	scalarString(currentKey_, context(), value);
	return true;
}

bool PmoWalker::binary(nlohmann::json::binary_t & /*value*/) {
	return true;
}

bool PmoWalker::start_object(std::size_t /*elements*/) {
	// an element of an array has no key of its own, so it keeps the array's
	const std::string contextOfThis =
			(!contextIsArray_.empty() && contextIsArray_.back()) ? contextKey_.back() : currentKey_;
	contextKey_.emplace_back(contextOfThis);
	contextIsArray_.push_back(false);
	currentKey_.clear();
	return true;
}

bool PmoWalker::start_array(std::size_t /*elements*/) {
	contextKey_.emplace_back(currentKey_);
	contextIsArray_.push_back(true);
	currentKey_.clear();
	return true;
}

bool PmoWalker::key(std::string & value) {
	currentKey_ = value;
	return true;
}

bool PmoWalker::end_object() {
	const std::string closing = context();
	if ("mhaps" == closing) {
		targetBuffer_.emplace_back(WalkedMhap{pendingMhapId_, pendingReads_});
	} else if ("target_results" == closing) {
		// trap 2: mhaps_target_id sorts after mhaps, so this is the first point at which
		// the buffered block can be attributed to the right target. Delivered even when
		// empty, so a consumer can tell a target with no detections from one not walked
		detectedTarget(currentLibrarySampleId_, currentTargetId_, targetBuffer_);
		targetBuffer_.clear();
	}
	objectEnd(closing);
	if (!contextKey_.empty()) {
		contextKey_.pop_back();
		contextIsArray_.pop_back();
	}
	return true;
}

bool PmoWalker::end_array() {
	if (!contextKey_.empty()) {
		contextKey_.pop_back();
		contextIsArray_.pop_back();
	}
	return true;
}

bool PmoWalker::parse_error(std::size_t position, const std::string & last_token,
                            const nlohmann::detail::exception & ex) {
	std::stringstream ss;
	ss << __PRETTY_FUNCTION__ << " " << __FILE__ << " " << __LINE__ << ", error "
			<< "PMO parse error at " << position << " near '" << last_token << "': " << ex.what() << "\n";
	throw std::runtime_error{ss.str()};
}

}  // namespace njhseq::pmo
