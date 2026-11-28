#include "similarity.h"
#include <iostream>

int main() {
    std::map<int, std::string> nodes1 = {
        {1, "C"}, {2, "C"}, {3, "O"}
    };

    std::map<int, std::string> nodes2 = {
        {1, "C"}, {2, "C"}, {3, "N"}
    };

    std::vector<std::pair<int, int>> edges = {
        {1, 2}, {2, 3}
    };

    auto matrix1 = ConvertToAdjacencyMatrix(nodes1, edges);
    auto matrix2 = ConvertToAdjacencyMatrix(nodes2, edges);

    std::cout << "Identical molecules: "
              << summaryGraphDistance(nodes1, matrix1, nodes1, matrix1)
              << std::endl;

    std::cout << "Different molecules: "
              << summaryGraphDistance(nodes1, matrix1, nodes2, matrix2)
              << std::endl;
    std::cout << "\nWL identical molecules: "
          << wlSimilarity(nodes1, matrix1, nodes1, matrix1)
          << std::endl;

    std::cout << "WL different molecules: "
          << wlSimilarity(nodes1, matrix1, nodes2, matrix2)
          << std::endl;

    std::map<int, std::string> nodes3 = {
    {1, "C"}, {2, "C"}, {3, "C"}, {4, "C"}
    };

    std::vector<std::pair<int, int>> linearEdges = {
        {1, 2}, {2, 3}, {3, 4}
    };

    std::vector<std::pair<int, int>> branchedEdges = {
        {1, 2}, {2, 3}, {2, 4}
    };

    auto linearMatrix =
        ConvertToAdjacencyMatrix(nodes3, linearEdges);

    auto branchedMatrix =
        ConvertToAdjacencyMatrix(nodes3, branchedEdges);

    std::cout << "\nSummary linear vs branched: "
            << summaryGraphDistance(
                nodes3, linearMatrix,
                nodes3, branchedMatrix)
            << std::endl;

    std::cout << "WL linear vs branched: "
            << wlSimilarity(
                nodes3, linearMatrix,
                nodes3, branchedMatrix)
            << std::endl;
            
    return 0;
}