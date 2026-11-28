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
    std::string smiles1 = "CCO";
std::string smiles2 = "CCN";
std::string smiles3 = "OCC";

std::map<int, std::string> atoms1, atoms2, atoms3;
std::vector<std::pair<int, int>> bonds1, bonds2, bonds3;
std::map<int, int> rings1, rings2, rings3;

int index1 = 0, index2 = 0, index3 = 0;

ExtractEdges(smiles1, atoms1, bonds1, index1, rings1);
ExtractEdges(smiles2, atoms2, bonds2, index2, rings2);
ExtractEdges(smiles3, atoms3, bonds3, index3, rings3);

auto adj1 = ConvertToAdjacencyMatrix(atoms1, bonds1);
auto adj2 = ConvertToAdjacencyMatrix(atoms2, bonds2);
auto adj3 = ConvertToAdjacencyMatrix(atoms3, bonds3);

std::cout << "\nSMILES CCO vs CCN:" << std::endl;

std::cout << "Summary: "
          << summaryGraphDistance(atoms1, adj1, atoms2, adj2)
          << std::endl;

std::cout << "WL: "
          << wlSimilarity(atoms1, adj1, atoms2, adj2)
          << std::endl;

std::cout << "\nSMILES CCO vs OCC:" << std::endl;

std::cout << "Summary: "
          << summaryGraphDistance(atoms1, adj1, atoms3, adj3)
          << std::endl;

std::cout << "WL: "
          << wlSimilarity(atoms1, adj1, atoms3, adj3)
          << std::endl;        
    return 0;
}