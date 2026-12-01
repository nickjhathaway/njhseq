/*
 * KmerCollectionIO.cpp
 *
 *  Created on: Oct 31, 2026
 *      Author: nick
 */

#include "KmerCollectionIO.hpp"
#include "njhseq/objects/dataContainers/tables/TableReader.hpp"

namespace njhseq {

namespace {
void checkTwoColumns(const TableReader & reader, const std::string & funcName) {
	if (reader.header_.nCol() < 2) {
		std::stringstream ss;
		ss << funcName << ", error " << "need to have 2 columns" << "\n";
		throw std::runtime_error{ss.str()};
	}
}

/**
 * @brief Encodes a table's k-mers, its length set by the first k-mer; a k-mer of another length throws
 */
class TableKmerEncoder {
public:
	TableKmerEncoder(bfs::path tableFnp, std::string funcName) : tableFnp_(std::move(tableFnp)), funcName_(std::move(funcName)) {
	}

	/**
	 * @return false if the k-mer can't be encoded
	 */
	bool encode(const std::string & kmer, uint64_t & code) {
		if (nullptr == encoder_) {
			encoder_ = std::make_unique<TwoBitKmerEncoder>(kmer.size());
		} else if (kmer.size() != encoder_->klen()) {
			std::stringstream ss;
			ss << funcName_ << ", error, " << tableFnp_ << " has k-mers of length " << encoder_->klen() << " and " << kmer.size()
				 << ", all k-mers in a table must be the same length" << "\n";
			throw std::runtime_error{ss.str()};
		}
		return encoder_->encode(kmer, 0, code);
	}

	[[nodiscard]] uint32_t klen() const {
		return nullptr == encoder_ ? 0 : encoder_->klen();
	}

private:
	bfs::path tableFnp_;
	std::string funcName_;
	std::unique_ptr<TwoBitKmerEncoder> encoder_;
};
}  // namespace

uint32_t KmerCollectionIO::getKmerLength(const bfs::path & tableFnp) {
	auto toks = tokenizeString(njh::files::getFirstLine(tableFnp), "\t");
	return toks.at(1).size();
}

KmerCollectionIO::HashedCollections KmerCollectionIO::readHashedCollections(const bfs::path & tableFnp) {
	uint32_t kmerLength = 0;
	return readHashedCollections(tableFnp, kmerLength);
}

KmerCollectionIO::HashedCollections KmerCollectionIO::readHashedCollections(const bfs::path & tableFnp, uint32_t & kmerLength) {
	HashedCollections ret;
	TableKmerEncoder encoder(tableFnp, __PRETTY_FUNCTION__);
	TableReader reader(TableIOOpts::genTabFileIn(tableFnp, false));
	checkTwoColumns(reader, __PRETTY_FUNCTION__);
	VecStr row;
	uint64_t code = 0;
	while (reader.getNextRow(row)) {
		if (encoder.encode(row[1], code)) {
			ret[row[0]].emplace(code);
		}
	}
	kmerLength = encoder.klen();
	return ret;
}

std::unordered_set<uint64_t> KmerCollectionIO::readHashedKmers(const bfs::path & tableFnp) {
	std::unordered_set<uint64_t> ret;
	TableKmerEncoder encoder(tableFnp, __PRETTY_FUNCTION__);
	TableReader reader(TableIOOpts::genTabFileIn(tableFnp, false));
	checkTwoColumns(reader, __PRETTY_FUNCTION__);
	VecStr row;
	uint64_t code = 0;
	while (reader.getNextRow(row)) {
		if (encoder.encode(row[1], code)) {
			ret.emplace(code);
		}
	}
	return ret;
}

}  // namespace njhseq
