#ifndef SIMILARITY_H
#define SIMILARITY_H

#include <vector>
#include <map>
#include <string>
#include <cmath>
#include <set>
#include <algorithm>
#include "utils.h"

std::map<std::string, int> countAtoms(
    const std::map<int, std::string>& nodes) {

    std::map<std::string, int> counts;

    for (const auto& node : nodes) {
        counts[node.second]++;
    }

    return counts;
}

double averageBonds(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;

    if (n <= 0) return 0.0;

    double total = 0;

    for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= n; j++) {
            total += matrix[i][j];
        }
    }

    return total / n;
}

int countEdges(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;
    int edges = 0;

    for (int i = 1; i <= n; i++) {
        for (int j = i + 1; j <= n; j++) {
            if (matrix[i][j] > 0) {
                edges++;
            }
        }
    }

    return edges;
}

double clusteringCoefficient(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;
    if (n <= 0) return 0.0;

    double total = 0.0;

    for (int i = 1; i <= n; i++) {
        std::vector<int> neighbors;

        for (int j = 1; j <= n; j++) {
            if (i != j && matrix[i][j] > 0) {
                neighbors.push_back(j);
            }
        }

        int k = neighbors.size();

        if (k < 2) continue;

        int connections = 0;

        for (int a = 0; a < k; a++) {
            for (int b = a + 1; b < k; b++) {
                if (matrix[neighbors[a]][neighbors[b]] > 0) {
                    connections++;
                }
            }
        }

        total += 2.0 * connections / (k * (k - 1));
    }

    return total / n;
}

double averageDegreeCentrality(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;

    if (n <= 1) return 0.0;

    return 2.0 * countEdges(matrix) / (n * (n - 1.0));
}

struct SummaryFeatures {
    std::map<std::string, int> atomCounts;
    double nodes;
    double edges;
    double avgBonds;
    double clustering;
    double centrality;
    double avgConnections;
};

SummaryFeatures extractSummaryFeatures(
    const std::map<int, std::string>& nodes,
    const std::vector<std::vector<int>>& matrix) {

    SummaryFeatures features;

    features.atomCounts = countAtoms(nodes);
    features.nodes = nodes.size();
    features.edges = countEdges(matrix);
    features.avgBonds = averageBonds(matrix);
    features.clustering = clusteringCoefficient(matrix);

    features.centrality = features.nodes > 1
        ? 2.0 * features.edges /
          (features.nodes * (features.nodes - 1))
        : 0.0;

    features.avgConnections = features.nodes > 0
        ? 2.0 * features.edges / features.nodes
        : 0.0;

    return features;
}

double summaryFeatureDistance(
    const SummaryFeatures& a,
    const SummaryFeatures& b) {

    std::set<std::string> elements;

    for (const auto& atom : a.atomCounts) {
        elements.insert(atom.first);
    }

    for (const auto& atom : b.atomCounts) {
        elements.insert(atom.first);
    }

    double sum = 0.0;

    for (const auto& element : elements) {
        double count1 = a.atomCounts.count(element)
            ? a.atomCounts.at(element) : 0;

        double count2 = b.atomCounts.count(element)
            ? b.atomCounts.at(element) : 0;

        double diff = count1 - count2;
        sum += diff * diff;
    }

    std::vector<double> differences = {
        a.nodes - b.nodes,
        a.edges - b.edges,
        a.avgBonds - b.avgBonds,
        a.clustering - b.clustering,
        a.centrality - b.centrality,
        a.avgConnections - b.avgConnections
    };

    for (double diff : differences) {
        sum += diff * diff;
    }

    return std::sqrt(sum);
}

double summaryGraphDistance(
    const std::map<int, std::string>& nodes1,
    const std::vector<std::vector<int>>& matrix1,
    const std::map<int, std::string>& nodes2,
    const std::vector<std::vector<int>>& matrix2) {

    return summaryFeatureDistance(
        extractSummaryFeatures(nodes1, matrix1),
        extractSummaryFeatures(nodes2, matrix2)
    );
}

std::map<std::string, int> wlFeatures(
    const std::map<int, std::string>& nodes,
    const std::vector<std::vector<int>>& matrix,
    int iterations = 3) {

    std::map<int, std::string> labels = nodes;
    std::map<std::string, int> features;

    for (const auto& node : labels) {
        features[node.second]++;
    }

    for (int h = 0; h < iterations; h++) {

        std::map<int, std::string> newLabels;

        for (const auto& node : labels) {

            int id = node.first;
            std::vector<std::string> neighbors;

            for (const auto& other : labels) {
                int j = other.first;

                if (matrix[id][j] > 0) {
                    neighbors.push_back(
                        std::to_string(matrix[id][j]) +
                        ":" + other.second
                    );
                }
            }

            std::sort(neighbors.begin(), neighbors.end());

            std::string newLabel = node.second + "[";

            for (const auto& neighbor : neighbors) {
                newLabel += neighbor + ",";
            }

            newLabel += "]";

            newLabels[id] = newLabel;
            features[newLabel]++;
        }

        labels = newLabels;
    }

    return features;
}

double wlFeatureSimilarity(
    const std::map<std::string, int>& features1,
    const std::map<std::string, int>& features2) {

    double dot = 0.0;
    double norm1 = 0.0;
    double norm2 = 0.0;

    for (const auto& feature : features1) {
        double count = feature.second;
        norm1 += count * count;

        auto it = features2.find(feature.first);

        if (it != features2.end()) {
            dot += count * it->second;
        }
    }

    for (const auto& feature : features2) {
        double count = feature.second;
        norm2 += count * count;
    }

    if (norm1 == 0 || norm2 == 0) {
        return 0.0;
    }

    return dot / std::sqrt(norm1 * norm2);
}

double wlSimilarity(
    const std::map<int, std::string>& nodes1,
    const std::vector<std::vector<int>>& matrix1,
    const std::map<int, std::string>& nodes2,
    const std::vector<std::vector<int>>& matrix2,
    int iterations = 3) {

    return wlFeatureSimilarity(
        wlFeatures(nodes1, matrix1, iterations),
        wlFeatures(nodes2, matrix2, iterations)
    );
}

#endif
