// Runs the Leiden algorithm of the networkanalysis library (release 1.3.0 jar from Maven
// Central) through its public classes, with the objective Seurat's call hands to its library: unit edge weights,
// vertex weight = degree (+1 for the self-edge when mode is "loops"), resolution = gamma / total vertex weight.
// usage: ReferenceLeiden <edges i<TAB>j<TAB>w, 0-based, each pair once> <n> <seed from> <seed to> <iterations> <randomness> <gamma> <loops|noloops> <out prefix> [trace] [weighted]
import java.io.*;
import java.util.*;
import nl.cwts.networkanalysis.Clustering;
import nl.cwts.networkanalysis.LeidenAlgorithm;
import nl.cwts.networkanalysis.Network;
import nl.cwts.util.LargeIntArray;

public class ReferenceLeiden {
  public static void main(String[] a) throws Exception {
    String edgesFile = a[0];
    int n = Integer.parseInt(a[1]);
    long seedFrom = Long.parseLong(a[2]), seedTo = Long.parseLong(a[3]);
    int nIterations = Integer.parseInt(a[4]);
    double randomness = Double.parseDouble(a[5]);
    double gamma = Double.parseDouble(a[6]);
    boolean loops = a[7].equals("loops");
    String out = a[8];
    boolean trace = false, weighted = false;
    for (int k = 9; k < a.length; k++) {
      if (a[k].equals("trace")) trace = true;
      if (a[k].equals("weighted")) weighted = true;
    }
    ArrayList<int[]> el = new ArrayList<>();
    ArrayList<Double> wl = new ArrayList<>();
    try (BufferedReader r = new BufferedReader(new FileReader(edgesFile))) {
      String line;
      while ((line = r.readLine()) != null) {
        if (line.isEmpty()) continue;
        String[] p = line.split("\t");
        int i = Integer.parseInt(p[0]), j = Integer.parseInt(p[1]);
        if (i != j) { el.add(new int[] {i, j}); wl.add(weighted ? Double.parseDouble(p[2]) : 1.0); }
      }
    }
    LargeIntArray[] edges = new LargeIntArray[2];
    edges[0] = new LargeIntArray(el.size());
    edges[1] = new LargeIntArray(el.size());
    nl.cwts.util.LargeDoubleArray ew = new nl.cwts.util.LargeDoubleArray(el.size());
    for (int k = 0; k < el.size(); k++) {
      edges[0].set(k, el.get(k)[0]);
      edges[1].set(k, el.get(k)[1]);
      ew.set(k, wl.get(k));
    }
    // vertex weight: the weights of its edges in increasing order of the neighbour, then the self-edge
    Network plain = new Network(n, true, edges, ew, false, true);
    double[] nodeWeights = plain.getTotalEdgeWeightPerNode();
    double total = 0;
    for (int i = 0; i < n; i++) {
      if (loops) nodeWeights[i] += 1;
      total += nodeWeights[i];
    }
    Network network = new Network(nodeWeights, edges, ew, false, true);
    double resolution2 = gamma / total;
    ArrayList<String> names = new ArrayList<>();
    ArrayList<int[]> cols = new ArrayList<>();
    try (PrintWriter st = new PrintWriter(new FileWriter(out + ".stats.tsv"))) {
      st.println("seed\tclusters\tjava_quality");
      for (long seed = seedFrom; seed <= seedTo; seed++) {
        Random random = new Random(seed);
        Clustering c = new Clustering(n);
        LeidenAlgorithm alg = new LeidenAlgorithm(resolution2, trace ? 1 : nIterations, randomness, random);
        if (trace) {
          for (int it = 1; it <= nIterations; it++) {
            alg.improveClustering(network, c);
            names.add("s" + seed + "_it" + it);
            cols.add(c.getClusters());
          }
        } else {
          alg.improveClustering(network, c);
        }
        names.add("s" + seed);
        cols.add(c.getClusters());
        st.println(seed + "\t" + c.getNClusters() + "\t" + alg.calcQuality(network, c));
      }
    }
    try (PrintWriter w = new PrintWriter(new BufferedWriter(new FileWriter(out + ".labels.tsv")))) {
      w.println(String.join("\t", names));
      StringBuilder sb = new StringBuilder();
      for (int i = 0; i < n; i++) {
        sb.setLength(0);
        for (int k = 0; k < cols.size(); k++) {
          if (k > 0) sb.append('\t');
          sb.append(cols.get(k)[i]);
        }
        w.println(sb);
      }
    }
  }
}
