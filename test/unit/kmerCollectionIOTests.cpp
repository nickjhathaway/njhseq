#include <catch_amalgamated.hpp>
#include "njhseq/objects/kmer/KmerCollectionIO.hpp"
#include "njhseq/IO/OutputStream.hpp"

using namespace njhseq;

namespace {

struct TempDir {
	TempDir() : dir_(bfs::temp_directory_path() / bfs::unique_path("njhseqTest-%%%%-%%%%")) {
		bfs::create_directories(dir_);
	}
	~TempDir() {
		bfs::remove_all(dir_);
	}
	bfs::path dir_;
};

KmerCollectionIO::HashedCollections exampleCollections() {
	TwoBitKmerEncoder hasher(10);
	KmerCollectionIO::HashedCollections ret;
	for (const auto & kmer : {"ACGTACGTAC", "TTGACCGGTA", "GGGCATTACA"}) {
		ret["A"].emplace(hasher.encode(kmer));
	}
	for (const auto & kmer : {"CATCATCATG", "ACGTACGTAC"}) {
		ret["B"].emplace(hasher.encode(kmer));
	}
	return ret;
}

}  // namespace

TEST_CASE("KmerCollectionIO writes one row of collection and k-mer per k-mer", "[kmer][KmerCollectionIO]") {
	TwoBitKmerEncoder hasher(10);
	std::vector<uint64_t> kmers{hasher.encode("ACGTACGTAC"), hasher.encode("TTGACCGGTA")};
	std::stringstream out;
	KmerCollectionIO::writeHashedCollection(out, "set1", kmers, 10);
	REQUIRE(out.str() == "set1\tACGTACGTAC\nset1\tTTGACCGGTA\n");

	std::map<std::string, std::vector<uint64_t>> collections{{"a", {hasher.encode("CATCATCATG")}}, {"b", kmers}};
	std::stringstream outAll;
	KmerCollectionIO::writeHashedCollections(outAll, collections, 10);
	REQUIRE(outAll.str() == "a\tCATCATCATG\nb\tACGTACGTAC\nb\tTTGACCGGTA\n");
}

TEST_CASE("KmerCollectionIO reads back what it writes, plain or gzipped", "[kmer][KmerCollectionIO]") {
	TempDir tmp;
	auto collections = exampleCollections();
	for (const auto & name : {"kmers.tsv", "kmers.tsv.gz"}) {
		auto fnp = tmp.dir_ / name;
		{
			OutputStream out(fnp);
			KmerCollectionIO::writeHashedCollections(out, collections, 10);
		}
		REQUIRE(KmerCollectionIO::readHashedCollections(fnp) == collections);
		uint32_t kmerLength = 0;
		REQUIRE(KmerCollectionIO::readHashedCollections(fnp, kmerLength) == collections);
		REQUIRE(10 == kmerLength);
		REQUIRE(10 == KmerCollectionIO::getKmerLength(fnp));
		std::unordered_set<uint64_t> allKmers;
		for (const auto & collection : collections) {
			allKmers.insert(collection.second.begin(), collection.second.end());
		}
		REQUIRE(KmerCollectionIO::readHashedKmers(fnp) == allKmers);
	}
}

TEST_CASE("KmerCollectionIO skips k-mers it can't encode and rejects mixed k-mer lengths", "[kmer][KmerCollectionIO]") {
	TempDir tmp;
	TwoBitKmerEncoder encoder(5);
	auto withN = tmp.dir_ / "withN.tsv";
	{
		OutputStream out(withN);
		out << "a\tACGTA\n" << "a\tACNTA\n" << "b\tttgca\n";
	}
	uint32_t kmerLength = 0;
	KmerCollectionIO::HashedCollections expected{{"a", {encoder.encode("ACGTA")}}, {"b", {encoder.encode("TTGCA")}}};
	REQUIRE(KmerCollectionIO::readHashedCollections(withN, kmerLength) == expected);
	REQUIRE(5 == kmerLength);
	REQUIRE(KmerCollectionIO::readHashedKmers(withN) == std::unordered_set<uint64_t>{encoder.encode("ACGTA"), encoder.encode("TTGCA")});

	auto mixed = tmp.dir_ / "mixed.tsv";
	{
		OutputStream out(mixed);
		out << "a\tACGTA\n" << "a\tACGTAC\n";
	}
	REQUIRE_THROWS(KmerCollectionIO::readHashedCollections(mixed));
	REQUIRE_THROWS(KmerCollectionIO::readHashedKmers(mixed));
}
