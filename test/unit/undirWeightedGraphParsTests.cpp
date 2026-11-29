#include <catch_amalgamated.hpp>
#include "njhseq/objects/dataContainers/graphs/UndirWeightedGraph.hpp"

namespace {
using Graph = njhseq::njhUndirWeightedGraph<double, std::string>;
}

TEST_CASE("dbscanPars default constructs every member", "[undirWeightedGraph]") {
	Graph::dbscanPars pars;
	//callers hand a default constructed set straight to code that reads both members, so neither
	//can be left holding whatever happened to be on the stack
	REQUIRE(pars.eps_ == 0);
	REQUIRE(pars.minEpNeighbors_ == 0);
}

TEST_CASE("dbscanPars keeps the values it is constructed with", "[undirWeightedGraph]") {
	Graph::dbscanPars pars(0.25, 5);
	REQUIRE(pars.eps_ == Catch::Approx(0.25));
	REQUIRE(pars.minEpNeighbors_ == 5);
}
