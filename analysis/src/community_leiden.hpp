// The Leiden algorithm of the networkanalysis package (Centre for Science and Technology Studies, Leiden
// University; https://github.com/CWTSLeiden/networkanalysis, release 1.3.0, MIT licence), translated from Java to
// C++. The translation keeps the structure of the Java classes Network, Clustering, FastLocalMovingAlgorithm,
// LocalMergingAlgorithm and LeidenAlgorithm, the order in which random numbers are drawn and the way each draw is
// used. Only what the clustering of a symmetric graph with the Constant Potts Model on weighted vertices needs is
// translated (modularity with a resolution is that model with vertex weights equal to the degrees and the
// resolution divided by the total vertex weight).
//
// Copyright (c) 2018 Centre for Science and Technology Studies (CWTS), Leiden University (original Java code).
// Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
// documentation files (the "Software"), to deal in the Software without restriction, including without limitation
// the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and
// to permit persons to whom the Software is furnished to do so, subject to the following conditions: The above
// copyright notice and this permission notice shall be included in all copies or substantial portions of the
// Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT
// LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT
// SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
// OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
// DEALINGS IN THE SOFTWARE.
//
// Compatibility kernels derived from the allowed MIT CWTS source. Keep draw,
// candidate and floating-point operation order. This is retained derived code,
// not a claim that the algorithm was independently reinvented.
#pragma once
#include "msa/community.hpp"
namespace msa::community {
// FastLocalMovingAlgorithm.improveClusteringOneIteration
// emptyClusterLast (not in the Java program, off by default): the empty cluster is looked at after the neighbouring
// clusters instead of before them, so that a neighbouring cluster with the same gain is taken.
inline bool fastLocalMoving(const Network& network, Clustering& clustering, double resolution, RandomSource& random,
                            bool emptyClusterLast = false) {
  if (network.nNodes == 1) return false;
  bool update = false;
  std::vector<double> clusterWeights(network.nNodes, 0.0);
  std::vector<int> nNodesPerCluster(network.nNodes, 0);
  for (int i = 0; i < network.nNodes; ++i) {
    clusterWeights[clustering.clusters[i]] += network.nodeWeights[i];
    nNodesPerCluster[clustering.clusters[i]]++;
  }
  int nUnusedClusters = 0;
  std::vector<int> unusedClusters(network.nNodes - 1);
  for (int i = network.nNodes - 1; i >= 0; --i)
    if (nNodesPerCluster[i] == 0) {
      unusedClusters[nUnusedClusters] = i;
      nUnusedClusters++;
    }
  std::vector<int> nodeOrder = random.generateRandomPermutation(network.nNodes);
  // Iterate over the nodeOrder array in a cyclical manner. When the end of the array has been reached, start
  // again from the beginning. Continue iterating until none of the last nNodes node visits has resulted in a
  // node movement.
  std::vector<double> edgeWeightPerCluster(network.nNodes, 0.0);
  std::vector<int> neighboringClusters(network.nNodes);
  std::vector<char> stableNodes(network.nNodes, 0);
  int nUnstableNodes = network.nNodes;
  int i = 0;
  do {
    const int j = nodeOrder[i];
    const int currentCluster = clustering.clusters[j];
    // Remove the currently selected node from its current cluster.
    clusterWeights[currentCluster] -= network.nodeWeights[j];
    nNodesPerCluster[currentCluster]--;
    if (nNodesPerCluster[currentCluster] == 0) {
      unusedClusters[nUnusedClusters] = currentCluster;
      nUnusedClusters++;
    }
    // Identify the neighboring clusters of the currently selected node. An empty cluster is also included in
    // the set of neighboring clusters, so that it is always possible to move the node to an empty cluster.
    int nNeighboringClusters = 0;
    if (!emptyClusterLast) neighboringClusters[nNeighboringClusters++] = unusedClusters[nUnusedClusters - 1];
    for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
      const int l = clustering.clusters[network.neighbors[k]];
      if (edgeWeightPerCluster[l] == 0) {
        neighboringClusters[nNeighboringClusters] = l;
        nNeighboringClusters++;
      }
      edgeWeightPerCluster[l] += network.edgeWeights[k];
    }
    if (emptyClusterLast) neighboringClusters[nNeighboringClusters++] = unusedClusters[nUnusedClusters - 1];
    // For each neighboring cluster calculate the increment of the quality function obtained by moving the
    // node to it; the node goes to the cluster with the largest increment, and stays in case of a tie.
    int bestCluster = currentCluster;
    double maxQualityValueIncrement =
        edgeWeightPerCluster[currentCluster] - network.nodeWeights[j] * clusterWeights[currentCluster] * resolution;
    for (int m = 0; m < nNeighboringClusters; ++m) {
      const int l = neighboringClusters[m];
      const double qualityValueIncrement = edgeWeightPerCluster[l] - network.nodeWeights[j] * clusterWeights[l] * resolution;
      if (qualityValueIncrement > maxQualityValueIncrement) {
        bestCluster = l;
        maxQualityValueIncrement = qualityValueIncrement;
      }
      edgeWeightPerCluster[l] = 0;
    }
    // Move the currently selected node to its new cluster.
    clusterWeights[bestCluster] += network.nodeWeights[j];
    nNodesPerCluster[bestCluster]++;
    if (bestCluster == unusedClusters[nUnusedClusters - 1]) nUnusedClusters--;
    // Mark the currently selected node as stable and remove it from the queue.
    stableNodes[j] = 1;
    nUnstableNodes--;
    // If the new cluster differs from the old one, each neighbor that is stable and not in the new cluster is
    // marked as unstable and added to the queue.
    if (bestCluster != currentCluster) {
      clustering.clusters[j] = bestCluster;
      if (bestCluster >= clustering.nClusters) clustering.nClusters = bestCluster + 1;
      for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
        const int v = network.neighbors[k];
        if (stableNodes[v] && clustering.clusters[v] != bestCluster) {
          stableNodes[v] = 0;
          nUnstableNodes++;
          nodeOrder[(i + nUnstableNodes < network.nNodes) ? (i + nUnstableNodes) : (i + nUnstableNodes - network.nNodes)] = v;
        }
      }
      update = true;
    }
    i = (i < network.nNodes - 1) ? (i + 1) : 0;
  } while (nUnstableNodes > 0);
  if (update) clustering.removeEmptyClusters();
  return update;
}

// LocalMergingAlgorithm.findClustering
inline Clustering localMerging(const Network& network, double resolution, double randomness, RandomSource& random) {
  Clustering clustering(network.nNodes);
  if (network.nNodes == 1) return clustering;
  bool update = false;
  const double totalNodeWeight = network.getTotalNodeWeight();
  std::vector<double> clusterWeights = network.nodeWeights;
  std::vector<char> nonSingletonClusters(network.nNodes, 0);
  std::vector<double> externalEdgeWeightPerCluster = network.getTotalEdgeWeightPerNode();
  const std::vector<int> nodeOrder = random.generateRandomPermutation(network.nNodes);
  std::vector<double> edgeWeightPerCluster(network.nNodes, 0.0);
  std::vector<int> neighboringClusters(network.nNodes);
  std::vector<double> cumTransformedQualityValueIncrementPerCluster(network.nNodes);
  for (int i = 0; i < network.nNodes; ++i) {
    const int j = nodeOrder[i];
    // Only nodes belonging to singleton clusters can be moved to a different cluster, and only nodes that are
    // well connected with the rest of the network are considered for moving.
    if (!nonSingletonClusters[j] &&
        (externalEdgeWeightPerCluster[j] >= clusterWeights[j] * (totalNodeWeight - clusterWeights[j]) * resolution)) {
      // Remove the currently selected node from its current cluster. This causes the cluster to be empty.
      clusterWeights[j] = 0;
      externalEdgeWeightPerCluster[j] = 0;
      // Identify the neighboring clusters of the currently selected node. The old cluster of the node is also
      // included, so that it is always possible to move the node back.
      neighboringClusters[0] = j;
      int nNeighboringClusters = 1;
      for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
        const int l = clustering.clusters[network.neighbors[k]];
        if (edgeWeightPerCluster[l] == 0) {
          neighboringClusters[nNeighboringClusters] = l;
          nNeighboringClusters++;
        }
        edgeWeightPerCluster[l] += network.edgeWeights[k];
      }
      // For each neighboring cluster that is well connected with the rest of the network, calculate the
      // increment of the quality function. Keep track of the best cluster and of the cumulative transformed
      // increments, from which a cluster is drawn.
      int bestCluster = j;
      double maxQualityValueIncrement = 0;
      double totalTransformedQualityValueIncrement = 0;
      for (int m = 0; m < nNeighboringClusters; ++m) {
        const int l = neighboringClusters[m];
        if (externalEdgeWeightPerCluster[l] >= clusterWeights[l] * (totalNodeWeight - clusterWeights[l]) * resolution) {
          const double qualityValueIncrement = edgeWeightPerCluster[l] - network.nodeWeights[j] * clusterWeights[l] * resolution;
          if (qualityValueIncrement > maxQualityValueIncrement) {
            bestCluster = l;
            maxQualityValueIncrement = qualityValueIncrement;
          }
          if (qualityValueIncrement >= 0) totalTransformedQualityValueIncrement += fastExp(qualityValueIncrement / randomness);
        }
        cumTransformedQualityValueIncrementPerCluster[m] = totalTransformedQualityValueIncrement;
        edgeWeightPerCluster[l] = 0;
      }
      // Determine the neighboring cluster to which the currently selected node will be moved.
      int chosenCluster;
      if (totalTransformedQualityValueIncrement < std::numeric_limits<double>::infinity()) {
        const double r = totalTransformedQualityValueIncrement * random.nextDouble();
        int minIdx = -1;
        int maxIdx = nNeighboringClusters + 1;
        while (minIdx < maxIdx - 1) {
          const int midIdx = (minIdx + maxIdx) / 2;
          if (cumTransformedQualityValueIncrementPerCluster[midIdx] >= r) maxIdx = midIdx;
          else minIdx = midIdx;
        }
        chosenCluster = neighboringClusters[maxIdx];
      } else {
        chosenCluster = bestCluster;
      }
      // Move the currently selected node to its new cluster and update the clustering statistics.
      clusterWeights[chosenCluster] += network.nodeWeights[j];
      for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
        if (clustering.clusters[network.neighbors[k]] == chosenCluster) externalEdgeWeightPerCluster[chosenCluster] -= network.edgeWeights[k];
        else externalEdgeWeightPerCluster[chosenCluster] += network.edgeWeights[k];
      }
      if (chosenCluster != j) {
        clustering.clusters[j] = chosenCluster;
        nonSingletonClusters[chosenCluster] = 1;
        update = true;
      }
    }
  }
  if (update) clustering.removeEmptyClusters();
  return clustering;
}

// LeidenAlgorithm.improveClusteringOneIteration
inline bool leidenOneIteration(const Network& network, Clustering& clustering, double resolution, double randomness,
                               RandomSource& random) {
  // Update the clustering by moving individual nodes between clusters.
  bool update = fastLocalMoving(network, clustering, resolution, random);
  // Terminate the algorithm if each node is assigned to its own cluster. Otherwise create an aggregate network
  // and recursively apply the algorithm to this network.
  if (clustering.nClusters < network.nNodes) {
    // Refine the clustering by iterating over the clusters and by trying to split up each cluster.
    const auto nodesPerCluster = clustering.members();
    Clustering refinement(network.nNodes);
    refinement.nClusters = 0;
    std::vector<int> subnetworkNodes(network.nNodes);
    for (int i = 0; i < clustering.nClusters; ++i) {
      const Network subnetwork = network.createSubnetwork(clustering, i, nodesPerCluster[i], subnetworkNodes);
      const Clustering clusteringSubnetwork = localMerging(subnetwork, resolution, randomness, random);
      for (int j = 0; j < subnetwork.nNodes; ++j)
        refinement.clusters[nodesPerCluster[i][j]] = refinement.nClusters + clusteringSubnetwork.clusters[j];
      refinement.nClusters += clusteringSubnetwork.nClusters;
    }
    Network reducedNetwork;
    Clustering clusteringReducedNetwork;
    if (refinement.nClusters < network.nNodes) {
      // Aggregate network based on the refined clustering; its initial clustering is the non-refined one.
      reducedNetwork = network.createReducedNetwork(refinement);
      clusteringReducedNetwork = Clustering(refinement.nClusters);
      clusteringReducedNetwork.nClusters = clustering.nClusters;
      for (int i = 0; i < network.nNodes; ++i) clusteringReducedNetwork.clusters[refinement.clusters[i]] = clustering.clusters[i];
      // Set the non-refined clustering to the refined clustering, so that the results of the recursion are
      // merged back correctly.
      clustering.clusters = refinement.clusters;
      clustering.nClusters = refinement.nClusters;
    } else {
      // The refined clustering is a singleton clustering: aggregate on the non-refined clustering.
      reducedNetwork = network.createReducedNetwork(clustering);
      clusteringReducedNetwork = Clustering(reducedNetwork.nNodes);
    }
    // Recursively apply the algorithm to the aggregate network, starting from its initial clustering.
    update |= leidenOneIteration(reducedNetwork, clusteringReducedNetwork, resolution, randomness, random);
    // Update the clustering of the non-aggregate network so that it coincides with the final clustering
    // obtained for the aggregate network.
    clustering.mergeClusters(clusteringReducedNetwork);
  }
  return update;
}

// IterativeCPMClusteringAlgorithm.improveClustering: nIterations > 0 iterations, otherwise until an iteration
// changes nothing. Returns the number of iterations run.
inline int leidenImproveClustering(const Network& network, Clustering& clustering, double resolution, double randomness,
                                   int nIterations, RandomSource& random) {
  int run = 0;
  if (nIterations > 0) {
    for (int i = 0; i < nIterations; ++i) {
      leidenOneIteration(network, clustering, resolution, randomness, random);
      ++run;
    }
  } else {
    for (;;) {
      ++run;
      if (!leidenOneIteration(network, clustering, resolution, randomness, random)) break;
    }
  }
  return run;
}


}  // namespace msa::community
