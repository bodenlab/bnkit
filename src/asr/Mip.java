package asr;

import bn.ctmc.*;
import bn.ctmc.matrix.*;
import bn.node.GDT;
import bn.prob.GaussianDistrib;
import com.google.ortools.Loader;
import com.google.ortools.linearsolver.MPConstraint;
import com.google.ortools.linearsolver.MPObjective;
import dat.EnumSeq;
import dat.Enumerable;
import dat.phylo.*;
import dat.pog.POAGraph;
import java.io.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import com.google.ortools.linearsolver.MPVariable;
import com.google.ortools.linearsolver.MPSolver;
import dat.pog.POGTree;
import dat.pog.POGraph;
import stats.RateModel;
import stats.ZeroInflatedGamma;
import util.Binner;

public class Mip {

    private static final double MAX_PENALTY = 1000.0;
    public static double MIN_MU_LAMBDA_VALUE = 0.001;
    public static double MAX_MU_LAMBDA_VALUE = 100;
    private static final int GAP = 0;
    private static final int NON_GAP = 1;
    private static final int VIRTUAL_START = -1;
    private static final int DEFAULT_GAP_PENALTY = 2;
    private static final int VIRTUAL_NODES = 2;

    private final HashMap<Integer, Integer[]> extantBinarySeqs;
    private final POAGraph alnPog;
    private final POGTree pogTree;
    private final int nPos;
    private final IdxTree tree;
    private final EnumSeq.Alignment<Enumerable> aln;
    private final int nThreads;
    private final String solverName;
    private final String substModelName;
    double[][] treeNeighbourAlphaPen;
    boolean useBranchLengths;
    private MPSolver solver;
    private final Set<Integer> nodesToSkip = new HashSet<>();
    private final Set<Integer> nodesConnectedToPreviousNode = new HashSet<>();
    private final int[] nodeWeights;
    private HashMap<Integer, MPVariable[]> ancestorPositionVars;
    private MPObjective objective;
    private final HashMap<EdgeKey, MPVariable> edges = new HashMap<>();
    private final HashMap<DiffKey, MPVariable> diff = new HashMap<>();
    private final int virtualEndIdx;
    private final HashSet<Integer> deadNodes;
    private final HashSet<Integer> gapFreeCols;
    HashMap<Integer, Set<Integer>> nodesForcedToZero;
    HashMap<Integer, Integer> insertionPoints;
    HashMap<Integer, HashMap<Integer, HashMap<Integer, Double>>> weightedAncestralPogs;

    public Mip(POGTree pogTree, EnumSeq.Alignment<Enumerable> aln, String solverName, String substModelName,
               int nThreads, boolean useBranchLengths) {

        this.pogTree = pogTree;
        this.tree = pogTree.getTree();
        this.extantBinarySeqs = createBinarySeqMap(aln, tree);
        this.alnPog = new POAGraph(aln);
        this.nPos =  aln.getWidth();
        this.aln = aln;
        this.nThreads = nThreads;
        this.solverName = solverName;
        this.substModelName = substModelName;
        this.useBranchLengths = useBranchLengths;
        this.nodeWeights = new int[nPos];
        this.virtualEndIdx = nPos;
        Arrays.fill(this.nodeWeights, 1);
        this.deadNodes = this.identifyGapOnlyColumns();
        this.gapFreeCols = this.identifyGapFreeColumns();
        this.identifyNodesToSkip();
        this.createTreeNeighbourAlphaPen();
        this.nodesForcedToZero = findNodesSetToZero();
        this.insertionPoints = findInsertionPoints();
        this.weightedAncestralPogs = kernelAncestorPogs();
    }

    /**
     * Identify columns in the alignment that only have gap characters. These columns are "dead"
     * and will be skipped in the MIP model.
     * @return A set of indices representing the dead columns in the alignment.
     */
    private HashSet<Integer> identifyGapOnlyColumns() {

        HashSet<Integer> deadNodes = new HashSet<>();
        for (int i = 0; i < nPos; i++) {
            if (aln.getOccupancy(i) == 0) {
                deadNodes.add(i);
            }
        }

        return deadNodes;
    }

    /**
     * Identify columns in the alignment that have no gap characters.
     * @return A set of indices representing the gap-free columns in the alignment.
     */
    private HashSet<Integer> identifyGapFreeColumns() {

        HashSet<Integer> gapFreeColumns = new HashSet<>();
        for (int i = 0; i < nPos; i++) {
            if (aln.getOccupancy(i) == aln.getHeight()) {
                gapFreeColumns.add(i);
            }
        }

        return gapFreeColumns;
    }

    private void identifyNodesToSkip() {
        int previousNode = 0;
        for (int nodeIdx = 0; nodeIdx < nPos - 1; nodeIdx++) {

            if (this.deadNodes.contains(nodeIdx)) {
                previousNode += 1;
                continue;
            }

            if ((getForwardEdges(nodeIdx).length == 1)
                    && Arrays.stream(getForwardEdges(nodeIdx)).min().orElseThrow() == (nodeIdx + 1)
                    && getBackwardEdges(nodeIdx + 1).length == 1) {

                this.nodesToSkip.add(nodeIdx + 1);
                this.nodeWeights[previousNode] += 1;
            } else {
                previousNode = nodeIdx + 1;
                boolean nodeFound = false;
                for (int forwardEdge : getForwardEdges(nodeIdx)) {
                    if (nodeIdx + 1 == forwardEdge) {
                        nodeFound = true;
                        break;
                    }
                }
                if (nodeFound)  {
                    this.nodesConnectedToPreviousNode.add(nodeIdx + 1);
                }
            }
        }

        //System.out.println("Skipping " + nodesToSkip.toArray().length + " " + nodesConnectedToPreviousNode.toArray().length);
    }

    private int[] sortDistinctLeafEdges(List<List<Integer>> leafEdgePairs) {

        HashSet<Integer> distinct = new HashSet<>();
        for (List<Integer> pairs : leafEdgePairs) {
            distinct.addAll(pairs);
        }
        return distinct.stream().sorted().mapToInt(Integer::intValue).toArray();
    }

    /**
     * list of (a, b) pairs, sorted by a then b, so the out-edges of one site are
     *                next to each other
     * @return
     */
    private List<List<Integer>> getLeafEdgePairs() {
        List<List<Integer>> leafEdgePairs = new LinkedList<>();
        for (String i : tree.getNames()) {
            int seqIndex = tree.getIndex(i);
            List<Integer> pairs = new LinkedList<>();
            HashMap<Integer, ArrayList<Integer>> outEdges = recordLeafEdges(seqIndex);
            for (Integer start : outEdges.keySet()) {
                for (Integer end : outEdges.get(start)) {
                    pairs.add(start * (aln.getWidth() + VIRTUAL_NODES) + end);
                }
            }
            leafEdgePairs.add(pairs);
        }

        return leafEdgePairs;
    }

    /**
     *  uses[i] = list of indexes into `edges` that leaf i uses
     * @param sortedEdges
     * @param leafEdgePairs
     * @return
     */
    private List<List<Integer>> collectEdges(int[] sortedEdges, List<List<Integer>> leafEdgePairs) {
        HashMap<Integer, Integer> edgeIndex = new HashMap<>();
        for (int e = 0; e < sortedEdges.length; e++) {
            edgeIndex.put(sortedEdges[e], e);
        }

        List<List<Integer>> uses = new ArrayList<>(sortedEdges.length);
        for (List<Integer> pairs : leafEdgePairs) {
            List<Integer> use = new ArrayList<>();
            for (Integer pair : pairs) {
                use.add(edgeIndex.get(pair));
            }
            uses.add(use);
        }

        return uses;
    }

    private List<int[]> groupEdgesBySite(int[] sortedEdges) {
        List<Integer> blockOfEdges = new ArrayList<>();
        HashMap<Integer, Integer> blockSize = new HashMap<>();
        int prevStart = -1;
        for (int edge: sortedEdges) {
            int start = edge / (aln.getWidth() + VIRTUAL_NODES);
            if (start != prevStart) {
                blockSize.put(start, 0);
                prevStart = start;
            }
            blockSize.put(start, blockSize.get(start) + 1);
            blockOfEdges.add(blockSize.size() - 1);
        }

        int[] blockOfEdgesArray = blockOfEdges.stream().mapToInt(Integer::intValue).toArray();
        int[] blockSizeArray = new int[blockSize.size()];
        for (Map.Entry<Integer, Integer> entry : blockSize.entrySet()) {
            blockSizeArray[entry.getKey()] = entry.getValue();
        }

        List<int[]> result = new ArrayList<>();
        result.add(blockOfEdgesArray);
        result.add(blockSizeArray);

        return result;
    }

    private HashMap<Integer,  HashMap<Integer, HashMap<Integer, Double>>> kernelAncestorPogs() {

        // data structures required
        List<List<Integer>> leafEdgePairs = getLeafEdgePairs();
        int[] edges = sortDistinctLeafEdges(leafEdgePairs);
        List<List<Integer>> edgesUsed = collectEdges(edges, leafEdgePairs);
        List<int[]> groupEdgesBySite = groupEdgesBySite(edges);
        int[] blockOfEdges = groupEdgesBySite.get(0);
        int[] blockSize = groupEdgesBySite.get(1);
        int nEdges = edges.length;
        int[] leafIndices = tree.getLeaves();
        int nLeaves = leafIndices.length;
        HashMap<Integer, Integer> leafNumber = new HashMap<>();
        for (int i = 0; i < nLeaves; i++) {
            leafNumber.put(leafIndices[i], i);
        }

        // work out parameters for the kernel function with a grid search over tau and alpha
        double[] params = fitKernelParams(edges, edgesUsed, blockOfEdges, blockSize, leafIndices, leafNumber);
        double tau = params[0];
        double alpha = params[1];

        double decayFactor = Math.exp(-1.0 / tau);
        HashMap<Integer, double[]> supportFromBelow = supportFromBelow(decayFactor, edgesUsed, leafNumber, nEdges);
        HashMap<Integer, double[]> supportFromEverywhere = supportFromAllLeaves(supportFromBelow, decayFactor, nEdges);

        HashMap<Integer,  HashMap<Integer, HashMap<Integer, Double>>> result = new HashMap<>();
        for (int i : tree.getAncestors()) {
            double[] costs = edgeCosts(supportFromEverywhere.get(i), blockOfEdges, blockSize, alpha);
            HashMap<Integer, HashMap<Integer, Double>> pog = new HashMap<>();
            for (int e = 0; e < nEdges; e++) {
                int start = edges[e] / (aln.getWidth() + VIRTUAL_NODES);
                int end = edges[e] % (aln.getWidth() + VIRTUAL_NODES);
                if (!pog.containsKey(start)) {
                    pog.put(start, new HashMap<>());
                }
                pog.get(start).put(end, costs[e]);
            }
            result.put(i, pog);
        }
        return result;
    }

    /**
     * cost[e] = -log p(e), where p is the support of e among the out-edges of its site.
     * p(e) = (support[e] + alpha / k) / (total support of the site + alpha), with k the number of
     * out-edges of the site, so alpha is a total pseudo-count shared evenly between them.
     * @param support
     * @param blockOfEdges
     * @param blockSize
     * @param alpha
     * @return
     */
    private double[] edgeCosts(double[] support,  int[] blockOfEdges, int[] blockSize, double alpha) {
       int nEdges = support.length;
       double[] clipped = new double[nEdges];
       for (int e = 0; e < nEdges; e++) {
           clipped[e] = Math.max(support[e], 0.0);
       }

       double[] siteTotal = new double[blockSize.length];
       for (int e = 0; e < nEdges; e++) {
           siteTotal[blockOfEdges[e]] += clipped[e];
       }

       double[] costs = new double[nEdges];
       for (int e = 0; e < nEdges; e++) {
              int g = blockOfEdges[e];
              costs[e] = -Math.log((clipped[e] + alpha / blockSize[g]) / (siteTotal[g] + alpha));
       }

       return costs;
    }

    private HashMap<Integer, double[]> supportFromAllLeaves(HashMap<Integer, double[]> supportFromBelow,
                                                            double decayFactor, int nEdges) {

        int ROOT = 0;
        HashMap<Integer, double[]> everywhere = new HashMap<>();
        everywhere.put(ROOT, supportFromBelow.get(ROOT));
        for (Iterator<Integer> it = tree.getDepthFirstIterator(); it.hasNext(); ) {
            int i = it.next();
            if (tree.getParent(i) == -1) {
                continue; // root
            }
            double[] parentTotal = everywhere.get(tree.getParent(i));
            double[] values = new double[nEdges];
            for (int e = 0; e < nEdges; e++) {
                double fromOutside = parentTotal[e] - decayFactor * supportFromBelow.get(i)[e];
                values[e] = supportFromBelow.get(i)[e] + decayFactor * fromOutside;
            }
            everywhere.put(i, values);
        }

        return everywhere;
    }

    private HashMap<Integer, double[]> supportFromBelow(double decayFactor,  List<List<Integer>> edgesUsed,
                                  HashMap<Integer, Integer> leafNumber, int nEdges) {




        HashMap<Integer, double[]> supportFromBelow = new HashMap<>();
        // iterate through branch point indices backwards for postorder traversal
        int nNodes = tree.getSize();
        for (int bpidx = nNodes - 1; bpidx >= 0; bpidx--) {
            double[] values = new double[nEdges];
            if (tree.isLeaf(bpidx)) {
                for (int e : edgesUsed.get(leafNumber.get(bpidx))) {
                    values[e] = 1.0;
                }
            } else {
                for (int childIdx : tree.getChildren(bpidx)) {
                    for (int e = 0; e < nEdges; e++) {
                        values[e] += decayFactor * supportFromBelow.get(childIdx)[e];
                    }
                }
            }
            supportFromBelow.put(bpidx, values);
        }

        return supportFromBelow;
    }


    /**
     * fit kernel parameters tau and alpha by maximum likelihood
     * @return an array containing {optimalTau, optimalAlpha}
     */
    private double[] fitKernelParams(int[] edges, List<List<Integer>> edgesUsed,
                                     int[] blockOfEdges, int[] blockSize, int[] leafIndices,
                                     HashMap<Integer, Integer> leafNumber) {

        int nEdges = edges.length;
        int nBlocks = blockSize.length;
        int nLeaves = tree.getNLeaves();


        HashMap<Integer, Integer> depth = new HashMap<>();
        for (int i = 0; i < tree.getSize(); i++) {
            depth.put(i, tree.getDepth(i));
        }


        double[][] dist = new double[nLeaves][nLeaves];
        for (int ancIdx : tree.getAncestors()) {
            LinkedList<LinkedList<Integer>> groups = new LinkedList<>();
            for (int i = 0; i < tree.getChildren(ancIdx).length; i++) {
                groups.add(new LinkedList<>());
            }

            int numChildren = 0;
            for (int childIdx : tree.getChildren(ancIdx)) {
                Set<Integer> subTreeIndices = tree.getSubtreeIndices(childIdx);
                for (Integer idx : subTreeIndices) {
                    if (tree.isLeaf(idx)) {
                        groups.get(numChildren).add(leafNumber.get(idx));

                    }

                }
                numChildren++;
            }

            for (int g1 =0; g1 < groups.size(); g1++) {
                for (int g2 = g1 + 1; g2 < groups.size(); g2++) {
                    for (int i : groups.get(g1)) {
                        for (int j : groups.get(g2)) {
                            double d = depth.get(leafIndices[i]) + depth.get(leafIndices[j]) - 2 * depth.get(ancIdx);
                            dist[i][j] = d;
                            dist[j][i] = d;
                        }
                    }
                }
            }
        }


        double bestValue = Double.NEGATIVE_INFINITY;
        double[] taus = {0.1, 0.15, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12};
        double[] alphas= {0.001, 0.003, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0};
        double bestTau = -1;
        double bestAlpha = -1;
        for (double tau : taus) {
            // support[i][e] = how strongly the other leaves vote for edge e, seen from the parent
            // of leaf i. Leaf j votes with weight exp(-d / tau) for every edge it uses, where d is
            // the distance from the parent of leaf i to leaf j (leaf i itself does not vote).
            double[][] support = new double[nLeaves][nEdges];
            for (int i = 0; i < nLeaves; i++) {
                for (int j = 0; j < nLeaves; j++) {
                    if (i == j) {
                        continue;
                    }
                    double d = dist[i][j] - 1.0;
                    double weight = Math.exp(-d / tau);
                    for (int e : edgesUsed.get(j)) {
                        support[i][e] += weight;
                    }
                }
            }

            double[][] total = new double[nLeaves][nBlocks];
            for (int i = 0; i < nLeaves; i++) {
                for (int e = 0; e < nEdges; e++) {
                    total[i][blockOfEdges[e]] += support[i][e];
                }
            }

            for (double alpha : alphas) {
                double logLikelihood = 0.0;
                for (int i = 0; i < nLeaves; i++) {
                    for (int e : edgesUsed.get(i)) {
                        int g = blockOfEdges[e];
                        double p = (support[i][e] + alpha / blockSize[g]) / (total[i][g] + alpha);
                        logLikelihood += Math.log(p);
                    }
                }

                if (logLikelihood > bestValue) {
                    bestValue = logLikelihood;
                    bestTau = tau;
                    bestAlpha = alpha;
                }
            }
        }
        if (GRASP.VERBOSE) {
            System.out.println("tau = " + bestTau + ", alpha = " + bestAlpha + ", log-likelihood = " + bestValue);
        }
        return new double[]{bestTau, bestAlpha};

    }


    private HashMap<Integer, ArrayList<Integer>> recordLeafEdges(int seqIdx) {

        ArrayList<Integer> filledColsList = new ArrayList<>();
        filledColsList.add(0);
        Integer[] binaryExtant = this.extantBinarySeqs.get(seqIdx);
        int pos = 1;
        for (Integer colVal : binaryExtant) {
            if (colVal == NON_GAP) {
                filledColsList.add(pos);
            }
            pos++;
        }
        filledColsList.add(aln.getWidth() + 1);

        int[] filledCols = filledColsList.stream().mapToInt(Integer::intValue).toArray();

        HashMap<Integer, ArrayList<Integer>> edges = new HashMap<>();
        int a = 0;
        int b = 1;
        while (b < filledCols.length) {
            ArrayList<Integer> end = new ArrayList<>();
            end.add(filledCols[b]);
            edges.put(filledCols[a], end);
            a++;
            b++;
        }

        return edges;
    }


    /**
     * Each column in the alignment is first assigned to a particular indel rate category. Then, the branch
     * distances are adjusted for each column based on the assigned rate category. Gap opening penalties are
     * just log(1 + 1/adjustedDistance) for each branch in the tree.
     * The adjusted distances are stored in a matrix where the rows are alignment columns and
     * the columns are the gap opening penalties for each node in the tree.
     */
    private void createTreeNeighbourAlphaPen() {

        this.treeNeighbourAlphaPen = new double[this.aln.getWidth()][this.tree.getSize()];

        if (useBranchLengths) {
            if (GRASP.SEQ_RATES) {
                calcSeqRates();
            } else if (GRASP.COL_RATES) {
                calcColRates();
            } else {
                calcLogDistPenalties();
            }

        } else {
            for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
                Arrays.fill(treeNeighbourAlphaPen[colIdx], DEFAULT_GAP_PENALTY);
            }
        }
    }

    /**
     * Create a latent states belonging to a Gaussian mixture model for the number of null starts in each
     * sequence. This is used to estimate the indel rate for each sequence and assign a penalty
     * to each sequence based on the number of gap openings.
     */
    void calcSeqRates() {
        Object[] entryObjects = new Object[aln.getHeight()];
        String[] entryStrings = new String[aln.getHeight()];
        Set<Object> entrySet = new HashSet<>();
        Double[] entryValues = new Double[aln.getHeight()];
        EnumSeq[] seqs = aln.getArray();
        for (int i = 0; i < aln.getHeight(); i++) {
            int bpidx = tree.getIndex(seqs[i].getName());
            if (bpidx < 0) {
                System.err.println("no node found with name : " + seqs[i].getName());
            } else {
                entryStrings[i] = seqs[i].getName();
                entryObjects[i] = entryStrings[i];
                entrySet.add(tree.getLabel(bpidx));
                // train on the number of gap openings
                entryValues[i] = (double) seqs[i].getNNullStarts();
            }
        }
        int numLatentStates = 3;
        Object[] stateLabels = new Object[numLatentStates];
        for (int i = 0; i < stateLabels.length; i++) {
            stateLabels[i] = (char) ('A' + i);
        }
        SubstModel model = new JC(1.0, stateLabels);
        TreeInstance ti = tree.getInstance(entryObjects, entryValues);

        PhyloBN pbn = PhyloBN.withGDTs(tree, model, 1, false, 42);
        GDT gdt = pbn.getMasterGDT();
        gdt.setTieVariances(GDT.VARIANCE_TIED_POOLED);
        gdt.randomize(entryValues, 42);

        pbn.trainEM(entryStrings, new Object[][]{entryValues}, 42);
        System.out.println("Learned parameters specified as:");
        System.out.println(pbn.getMasterJSON().toString());

        List<Map.Entry<Object, GaussianDistrib>> stateDists = new ArrayList<>();
        for (Object state : stateLabels) {
            Object[] cond = new Object[]{state};
            GaussianDistrib dist = (GaussianDistrib) gdt.getDistrib(cond);
            stateDists.add(Map.entry(state, dist));
        }

        stateDists.sort((a, b) -> Double.compare(b.getValue().getMean(), a.getValue().getMean()));
        Map<Object, Double> penaltyMap = new LinkedHashMap<>();
        for (int i = 0; i < stateDists.size(); i++) {
            double penalty = (1 + i);
            penaltyMap.put(stateDists.get(i).getKey(), penalty);
        }

        MaxLhoodJoint mlj = new MaxLhoodJoint(pbn);
        mlj.decorate(ti);
        Object[][] save = new Object[tree.getSize()][entryObjects.length];
        int bpcnt = 0;
        for (int bpidx : tree) {
            Object d = mlj.getDecoration(bpidx);
            if (!entrySet.contains(tree.getLabel(bpidx))) {
                if (d != null) {
                    save[bpcnt][0] = (tree.isLeaf(bpidx) ? "" : "N") + tree.getLabel(bpidx);
                    save[bpcnt][1] = d;
                    bpcnt += 1;
                }
            } else {
                double bestLogProb = Double.NEGATIVE_INFINITY;
                int bestIndex = -1;
                for (int i = 0; i < stateDists.size(); i++) {
                    GaussianDistrib stateDist = stateDists.get(i).getValue();
                    double logProb = Math.log(stateDist.get(d));
                    if (logProb > bestLogProb) {
                        bestIndex = i;
                        bestLogProb = logProb;
                    }
                }
                Object bestState = stateDists.get(bestIndex).getKey();
                save[bpcnt][0] = (tree.isLeaf(bpidx) ? "" : "N") + tree.getLabel(bpidx);
                save[bpcnt][1] = bestState;
                bpcnt += 1;
            }
        }

        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
                if (tree.getParent(bpidx) == -1) {
                    continue; // ignore root
                }

                double penalty = Math.log(1.0 + 1.0 / tree.getDistance(bpidx));
                Object seqGapState = save[bpidx][1];
                double gapOpeningPenalty = penaltyMap.get(seqGapState);
                treeNeighbourAlphaPen[colIdx][bpidx] = penalty * gapOpeningPenalty;
                String label = (tree.isLeaf(bpidx) ? "" : "N") + tree.getLabel(bpidx);

            }
        }
    }

    void calcColRates() {
        System.out.println("Inferring positions");
        Prediction bepIndels = Prediction.PredictByParsimony(pogTree); // Prediction.PredictByBidirEdgeParsimony(pogTree);
        bepIndels.getJoint(GRASP.MODEL, GRASP.RATES);

        System.out.println("Retrieving POGS");
        Map<Object, POGraph> pogs = bepIndels.getAncestors(GRASP.Inference.JOINT);
        String[] ancnames = new String[pogs.size()];
        Object[][] ancSeqsGappy = new Object[pogs.size()][];
        Object[][] ancSeqsNoGap = new Object[pogs.size()][];
        System.out.println("Extracting column rates");
        GRASP.extractAncestralSequences(ancSeqsGappy, ancSeqsNoGap, pogs, bepIndels, ancnames);
        Double[] columnRates = new Double[aln.getWidth()];
        double[] rateSampleCollection = TrAVIS.calculateColumnIndelRates(bepIndels.getTree(), aln, ancSeqsGappy, columnRates);
        double[] rates;
        double[] ratePriors;
        RateModel zig;

        if (rateSampleCollection.length > 0) {
            System.out.println("Fitting zero-inflated gamma mixture model to column indel rate samples...");
//                    zig = RateModel.bestfit(Arrays.stream(rateSampleCollection).toArray(), 42);
            ZeroInflatedGamma gd = ZeroInflatedGamma.fitMLE(Arrays.stream(rateSampleCollection).toArray(),42);
            ZeroInflatedGamma gd1 = new ZeroInflatedGamma(gd.getZIP(), gd.getShape(), 1.0/gd.getShape(), 42);
//                    double[] test = zig.getMeanGammaRates(GRASP.NUM_GAMMA_CATEGORIES);
//                    System.out.println(Arrays.toString(test));
            System.out.println(gd1.getTrAVIS());
//                    System.out.println(gd1.getTrAVIS());
            rates = gd1.getMeanGammaRates(GRASP.NUM_GAMMA_CATEGORIES);
            System.out.println(Arrays.toString(rates));

        } else {
            rates = new double[GRASP.NUM_GAMMA_CATEGORIES];
            Arrays.fill(rates, 1.0);
        }

        ratePriors = new double[GRASP.NUM_GAMMA_CATEGORIES];
        Arrays.fill(ratePriors, Math.log(1.0 / GRASP.NUM_GAMMA_CATEGORIES));

        double[][] rateAdjustedDists = new double[rates.length][tree.getSize()];
        int[] columnRateCategories = null;

        if (GRASP.RANDOM_RATES) {
            System.out.println("Random indel rates selected - assigning random rates to each column...");
        } else if (GRASP.SIMPLE_RATES) {
            double[] gapOccupancy = new double[aln.getWidth()];
            for (int i = 0; i < aln.getWidth(); i++) {
                gapOccupancy[i] = 1 - (aln.getOccupancy(i) / (double) aln.getHeight());
            }

            int numSections = rates.length;
            Binner splitter = new Binner.QuantileBinner(numSections, false);
            splitter.fit(gapOccupancy, true);
            System.out.println(Arrays.toString(splitter.getBinEdges()));
            columnRateCategories = new int[aln.getWidth()];
            for (int i = 0; i < aln.getWidth(); ++i) {
                double occupancy = gapOccupancy[i];
                int rateCategory = splitter.transform(occupancy);
                columnRateCategories[i] = rateCategory;
            }

        } else {
            if (GRASP.VERBOSE) {
                System.out.println("Optimising indel parameters for distance-based MIP...");
            }
            double[] optimalParams = IndelPeeler.optimiseMuLambda(MIN_MU_LAMBDA_VALUE, MAX_MU_LAMBDA_VALUE, substModelName,
                    tree, aln);

            PIPSubstModel gapModel = createGapSubstModel(optimalParams[0], optimalParams[1]);
            if (GRASP.VERBOSE) {
                System.out.println("Computing column priors under different indel rate categories...");
                for (int i = 0; i < rates.length; i++) {
                    System.out.println("Rate category " + i + ": " + rates[i]);
                }
            }


            Set[] nonGappedLeaveSets = new Set[aln.getWidth()];
            Set[] ancestorsToRootFromMRCA = new Set[aln.getWidth()];
            Map<String, Integer> alnMap = aln.getMap();
            for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
                Set<Integer> S = IdxTree.findNonGappedLeaves(tree, aln, colIdx, alnMap);
                nonGappedLeaveSets[colIdx] = S;
                int mrca = IdxTree.findMRCA(tree, S);
                Set<Integer> A = IdxTree.getAllAncestorsToRoot(mrca, tree);
                ancestorsToRootFromMRCA[colIdx] = A;
            }
            double[][] columnPriors = IndelPeeler.computeColumnPriors(tree, gapModel, rates, GRASP.NTHREADS,
                    aln.getWidth(), aln, nonGappedLeaveSets, ancestorsToRootFromMRCA, alnMap);
//
            if (GRASP.VERBOSE) {
                System.out.println("Computing prefix sums for indel segment assignment...");
            }
            double[][] prefix_sums = IndelSegmentation.computePrefixSums(columnPriors);

            if (GRASP.VERBOSE) {
                System.out.println("Assigning optimal indel rate segments...");
            }

            int[][] segments = IndelSegmentation.assignSegments(columnPriors.length, ratePriors,
                    prefix_sums);

            columnRateCategories = IndelSegmentation.expandSegmentOrder(segments);

        }

        for (int rateIdx = 0; rateIdx < rates.length; rateIdx++) {
            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
                // adjust each length by the assigned rate category
                double adjustedDist = rates[rateIdx] * tree.getDistance(bpidx);
                rateAdjustedDists[rateIdx][bpidx] = adjustedDist;
            }
        }

        calcLogDistPenalties(columnRateCategories, rates, rateAdjustedDists, treeNeighbourAlphaPen);

    }

    void calcLogDistPenalties() {
        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
                if (tree.getParent(bpidx) == -1) {
                    continue; // ignore root
                }
                double penalty = Math.log(1.0 + 1.0 / tree.getDistance(bpidx));
                treeNeighbourAlphaPen[colIdx][bpidx] = penalty;
            }
        }
    }

    private static void outputAncestralSolutions(Tree tree,
                                                 HashMap<Integer, Integer[]> ancestorPositionVars,
                                                 String OUTPUT,
                                                 String PREFIX) {


        // Create output file path
        String fastaFilePath = OUTPUT + "/" + PREFIX + "_ancestral_indel.fasta";

        try (BufferedWriter writer = new BufferedWriter(new FileWriter(fastaFilePath))) {
            for (int ancestralIdx : tree.getAncestors()) {
                Integer[] nodePosVar = ancestorPositionVars.get(ancestralIdx);

                // Write FASTA header
                writer.write(">N" + tree.getLabel(ancestralIdx));
                writer.newLine();

                StringBuilder sequenceLine = new StringBuilder();
                for (int pos = 0; pos < nodePosVar.length; pos++) {
                    sequenceLine.append(nodePosVar[pos]);

                    // Optional: Add line breaks every 80 characters (standard FASTA format)
                    if ((pos + 1) % 80 == 0 && pos < nodePosVar.length - 1) {
                        writer.write(sequenceLine.toString());
                        writer.newLine();
                        sequenceLine = new StringBuilder();
                    }
                }

                // Write any remaining sequence
                if (!sequenceLine.isEmpty()) {
                    writer.write(sequenceLine.toString());
                    writer.newLine();
                }
            }

            System.out.println("Ancestral indel solutions saved to: " + fastaFilePath);

        } catch (IOException e) {
            System.err.println("Error writing ancestral sequences to file: " + e.getMessage());
            System.out.println("Sending to standard output instead.");
            printAncestralIndels(tree, ancestorPositionVars);


        }
    }

    public static void printAncestralIndels(IdxTree tree, HashMap<Integer, Integer[]> ancestorPositionVars) {

        for (int ancestralIdx : tree.getAncestors()) {
            Integer[] nodePosVar = ancestorPositionVars.get(ancestralIdx);
            StringBuilder sb = new StringBuilder();
            sb.append(">N").append(tree.getLabel(ancestralIdx)).append("\n");
            for (Integer integer : nodePosVar) {
                sb.append(integer);
            }
            System.out.println(sb);
        }

    }

    public HashMap<Integer, Integer[]> runMPSolverIndelInference() {


        Loader.loadNativeLibraries(); // link to Google-OR Tools
        this.solver = MPSolver.createSolver(solverName);

        if (this.solver == null) {
            GRASP.usage(6, "Could not create MIP solver with " + solverName);
        }

        objective = solver.objective();

        if (!this.deadNodes.isEmpty()) {
            System.out.println("WARNING: input alignment has columns with only gap characters. ");
        }

        createAncestralPositionVariables();
        createEdgeVariables();
        addPenaltyConstraints();
        objective.setMinimization();

        if (GRASP.VERBOSE) {
            solver.enableOutput();
        }

        int actualThreadsUsed = this.nThreads;
        if (solverName.equalsIgnoreCase("SCIP")) {
            // SCIP creates concurrent solvers - appears to be a bug where other workers
            // are not terminated when a solution is found.
            System.out.println("SCIP solver detected - using single thread for solving.");
            solver.setSolverSpecificParametersAsString("lp/initalgorithm = d");
            solver.setNumThreads(1);
            actualThreadsUsed = 1;
        } else if (solverName.equalsIgnoreCase("Gurobi")) {
            solver.setSolverSpecificParametersAsString("Presolve=-1,FeasibilityTol=1e-06, IntFeasTol=1e-05, OptimalityTol=1e-06, Method=1, DegenMoves=0, Threads=" + this.nThreads);
            //solver.setSolverSpecificParametersAsString("Presolve=-1,Threads=" + this.nThreads);
        }

        if (GRASP.VERBOSE) {
            System.out.println(solverName + "(" + solver.solverVersion().strip() + ") model build complete. Starting solver with " + actualThreadsUsed + (actualThreadsUsed == 1 ? " thread..." : " threads..."));
        }

        solver.setTimeLimit((long) GRASP.MIP_SOLVER_TIME_LIMIT_MINUTES * 60 * 1000); // convert to milliseconds


        MPSolver.ResultStatus resultStatus = solver.solve();

        if (resultStatus == MPSolver.ResultStatus.OPTIMAL) {
            System.out.println("Optimal solution found");
            System.out.println("Objective value: " + objective.value());
            System.out.printf("Indel solution found in %d min, %d sec%n", TimeUnit.MILLISECONDS.toMinutes(solver.wallTime()),
                    TimeUnit.MILLISECONDS.toSeconds(solver.wallTime()) - TimeUnit.MINUTES.toSeconds(TimeUnit.MILLISECONDS.toMinutes(solver.wallTime())));

        } else if (resultStatus == MPSolver.ResultStatus.FEASIBLE) {

            System.out.println("Feasible solution found");
            System.out.println("Objective value: " + objective.value());
            System.out.printf("Indel solution found in %d min, %d sec%n", TimeUnit.MILLISECONDS.toMinutes(solver.wallTime()),
                    TimeUnit.MILLISECONDS.toSeconds(solver.wallTime()) - TimeUnit.MINUTES.toSeconds(TimeUnit.MILLISECONDS.toMinutes(solver.wallTime())));

        } else if (resultStatus == MPSolver.ResultStatus.INFEASIBLE) {
            System.err.println("Indel model is infeasible given the input alignment.");
            return null;
        } else if (resultStatus == MPSolver.ResultStatus.NOT_SOLVED) {
            System.err.println("No solution found or a solution could not be identified with the given time limit.");
            return null;
        }

        return extractSolutionMPSolver(ancestorPositionVars);
    }

    private static HashMap<Integer, Integer[]> extractSolutionMPSolver(HashMap<Integer, MPVariable[]> ancestorPositionVars) {

        HashMap<Integer, Integer[]> ancestralIndels = new HashMap<>();

        for (int ancestralIdx : ancestorPositionVars.keySet()) {
            MPVariable[] nodePosVar = ancestorPositionVars.get(ancestralIdx);
            Integer[] ancestralSeq = new Integer[nodePosVar.length];
            for (int pos = 0; pos < nodePosVar.length; pos++) {
                ancestralSeq[pos] = (int) Math.round(nodePosVar[pos].solutionValue());
            }
            ancestralIndels.put(ancestralIdx, ancestralSeq);
        }

        return ancestralIndels;
    }

    private static boolean allColsOccupied(EnumSeq.Alignment<Enumerable> aln) {

        for (int i = 0; i < aln.getWidth(); i++) {
            int numSeqsWithContent = aln.getOccupancy(i);
            if (numSeqsWithContent == 0) {
                return false;
            }
        }

        return true;
    }

    public static HashMap<Integer, Integer[]> createBinarySeqMap(EnumSeq.Alignment<Enumerable> aln, IdxTree tree) {

        HashMap<Integer, Integer[]> binarySeqMap = new HashMap<>();

        for (int i = 0; i < aln.getHeight(); i++) {

            EnumSeq<Enumerable> seq = aln.getEnumSeq(i);
            Integer[] binSeqValues = new Integer[aln.getWidth()]; // + VIRTUAL_NODES];

            for (int j = 0; j < aln.getWidth(); j++) {
                if (seq.get(j) == null) {
                    binSeqValues[j] = GAP;
                } else {
                    binSeqValues[j] = NON_GAP;
                }
            }

            binarySeqMap.put(tree.getIndex(seq.getName()), binSeqValues);

        }

        return binarySeqMap;
    }

    private void
    calcLogDistPenalties(int[] columnRateCategories, double[] rates,
                                      double[][] rateAdjustedDists, double[][] treeNeighbourAlphaPen) {

        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
            int rateIdx;
            if (GRASP.RANDOM_RATES) {
                rateIdx = new Random().nextInt(rates.length);
            } else {
                rateIdx = columnRateCategories[colIdx];
            }

            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
                double penalty = Math.log(1 + 1/rateAdjustedDists[rateIdx][bpidx]);
                treeNeighbourAlphaPen[colIdx][bpidx] = penalty;
            }
        }
    }


    private PIPSubstModel createGapSubstModel(double mu, double lambda) {
        PIPSubstModel gapModel;
        switch (substModelName) {
            case "JTT" -> gapModel = new JTTPIP(mu, lambda);
            case "JC" -> gapModel = new JCPIP(mu, lambda);

            default -> throw new IllegalArgumentException("Unrecognized gap substitution model: " + substModelName);
        }
        return gapModel;
    }

    /**
     * Create integer position variables for ancestor sequences bounded between 0 and 1. These represent the
     * actual sequence positions for each ancestor in the tree.
     */
    private void createAncestralPositionVariables() {



        HashMap<Integer, MPVariable[]> ancestorSeqVars = new HashMap<>();
        for (int ancestorIdx : tree.getAncestors()) {
            MPVariable[] seqVars = new MPVariable[nPos];
            for (int j = 0; j < nPos; j++) {
                if (this.nodesToSkip.contains(j)) {
                    seqVars[j] = seqVars[j - 1];
                } else {
                    seqVars[j] = solver.makeBoolVar("");
                }
            }

            for (int j = 0; j < nPos; j++) {
                // any node where all extant sequences have a gap must also be a gap in the ancestor
                if (this.deadNodes.contains(j)) {
                    seqVars[j].setUb(0);
                }

                if (!this.nodesToSkip.contains(j) && this.nodesForcedToZero.containsKey(j) && this.nodesForcedToZero.get(j).contains(ancestorIdx)) {
                    seqVars[j].setUb(0);
                }
            }
            ancestorSeqVars.put(ancestorIdx, seqVars);
        }

        this.ancestorPositionVars = ancestorSeqVars;
    }

    private HashMap<Integer, Set<Integer>> findNodesSetToZero() {

        HashMap<Integer, Set<Integer>> forcedZero = new HashMap<>();
        Map<String, Integer> alnMap = aln.getMap();

        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {

            if (this.deadNodes.contains(colIdx)) {
                forcedZero.put(colIdx, new HashSet<>());
                continue;
            }

            Set<Integer> S = IdxTree.findNonGappedLeaves(tree, aln, colIdx, alnMap);
            int commonAncestor = IdxTree.findMRCA(tree, S);

            if (commonAncestor == 0) {
                forcedZero.put(colIdx, new HashSet<>());
            } else {
                Set<Integer> allAncestors = new HashSet<>();
                for (int ancestorIdx : tree.getAncestors()) {
                    allAncestors.add(ancestorIdx);
                }

                Set<Integer> subtreeNodes = tree.getSubtreeIndices(commonAncestor);
                HashSet<Integer> nodesOutSideSubtree = new HashSet<>(allAncestors);
                nodesOutSideSubtree.removeAll(subtreeNodes);
                forcedZero.put(colIdx, nodesOutSideSubtree);
            }
        }

        return forcedZero;
    }

    private HashMap<Integer, Integer> findInsertionPoints() {
        HashMap<Integer, Integer> insertionPoints = new HashMap<>();
        Map<String, Integer> alnMap = aln.getMap();

        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {

            if (this.deadNodes.contains(colIdx)) {
                insertionPoints.put(colIdx, null);
                continue;
            }

            Set<Integer> S = IdxTree.findNonGappedLeaves(tree, aln, colIdx, alnMap);
            int commonAncestor = IdxTree.findMRCA(tree, S);

            if (commonAncestor == 0) {
                insertionPoints.put(colIdx, null);
            } else {
                insertionPoints.put(colIdx, commonAncestor);
            }
        }

        return insertionPoints;
    }

    public static int[] append(int[] arr, int val) {
        int[] out = Arrays.copyOf(arr, arr.length + 1);
        out[arr.length] = val;
        return out;
    }

    private void createEdgeVariables() {


        int[] startIndices = alnPog.getStarts();
        this.nodesConnectedToPreviousNode.remove(VIRTUAL_START + 1);
        this.nodesConnectedToPreviousNode.remove(virtualEndIdx);

        HashMap<Integer, List<EdgeKey>> bypassMapByNode = computeBypassMap();

        for (int ancestorIdx : tree.getAncestors()) {

            // VIRTUAL STARTS TO REAL STARTS //
            List<MPVariable> all_edges_from_start = new LinkedList<>();
            MPConstraint startConstraint = solver.makeConstraint(1, 1);
            for (int edgeEnd : startIndices) {
                // Variable for each edge from virtual start to a "real" start node
                MPVariable edge = solver.makeBoolVar("");
                all_edges_from_start.add(edge);
                EdgeKey edgeKey = new EdgeKey(VIRTUAL_START, edgeEnd, ancestorIdx);
                edges.put(edgeKey, edge);
            }
            addConstraintSum(startConstraint, all_edges_from_start, 1);


            for (int nodeIdx = 0; nodeIdx < alnPog.maxsize(); nodeIdx++) {
                // first go through and find nodes where we actually need edge variables
                if (!this.nodesToSkip.contains(nodeIdx + 1)) { // next node is not skipped
                    if (!this.nodesConnectedToPreviousNode.contains(nodeIdx + 1)) { // current node not connected to adjacent node

                        int[] fwdEdges = null;
                        if (!this.deadNodes.contains(nodeIdx)) {
                            fwdEdges = getForwardEdges(nodeIdx);
                        }

                        if (fwdEdges != null) {
                            if (fwdEdges.length == 1) {
                                for (int posTo : fwdEdges) {
                                    // node has one outgoing edge, outgoing edge is implicit on this node being activated
                                    EdgeKey edgeKey = new EdgeKey(nodeIdx, posTo, ancestorIdx);
                                    this.edges.put(edgeKey, this.ancestorPositionVars.get(ancestorIdx)[nodeIdx]);
                                }
                            } else {
                                for (int posTo : fwdEdges) {
                                    EdgeKey edgeKey = new EdgeKey(nodeIdx, posTo, ancestorIdx);
                                    MPVariable edge;
                                    if (getBackwardEdges(posTo).length == 1) {
                                        edge = this.ancestorPositionVars.get(ancestorIdx)[posTo];
                                    } else {
                                        edge = solver.makeBoolVar("");
                                    }
                                    this.edges.put(edgeKey, edge);
                                }

                                addEdgeConstraint(ancestorIdx, nodeIdx);
                            }
                        }
                    } else { // connected to the adjacent node
                        List<MPVariable> all_edges_from_pos = new ArrayList<>();
                        List<MPVariable> all_edges_to_pos1 = new LinkedList<>();

                        int[] fwdEdges = null;
                        if (!this.deadNodes.contains(nodeIdx)) {
                            fwdEdges = getForwardEdges(nodeIdx);
                        }

                        if (fwdEdges != null) {
                            for (int posTo : fwdEdges) {
                                if (posTo == (nodeIdx + 1)) {
                                    continue;
                                }
                                MPVariable edge;
                                if (getBackwardEdges(posTo).length == 1) {
                                    edge = this.ancestorPositionVars.get(ancestorIdx)[posTo];
                                } else {
                                    EdgeKey edgeKey = new EdgeKey(nodeIdx, posTo, ancestorIdx);
                                    edge = solver.makeBoolVar("");
                                    this.edges.put(edgeKey, edge);
                                }
                                all_edges_from_pos.add(edge);
                            }
                        }

                        int[] bkwdEdges = null;
                        if (!this.deadNodes.contains(nodeIdx + 1)) {
                            bkwdEdges = getBackwardEdges(nodeIdx + 1);
                        }

                        if (bkwdEdges != null) {
                            for (int posFrom : bkwdEdges) {
                                if (posFrom == nodeIdx) {
                                    continue;
                                }
                                MPVariable edge = this.edges.get(new EdgeKey(posFrom, nodeIdx + 1, ancestorIdx));
                                all_edges_to_pos1.add(edge);
                            }
                        }

                        MPConstraint constraint = solver.makeConstraint(0, 0);
                        MPVariable nodePlusOne = this.ancestorPositionVars.get(ancestorIdx)[nodeIdx + 1];
                        constraint.setCoefficient(nodePlusOne, constraint.getCoefficient(nodePlusOne) + 1);

                        MPVariable node = this.ancestorPositionVars.get(ancestorIdx)[nodeIdx];
                        constraint.setCoefficient(node, constraint.getCoefficient(node) + -1);
                        addConstraintSum(constraint, all_edges_from_pos, 1);
                        addConstraintSum(constraint, all_edges_to_pos1, -1);
                    }
                }

                if (!this.deadNodes.contains(nodeIdx) && !this.nodesToSkip.contains(nodeIdx)
                        && !this.nodesConnectedToPreviousNode.contains(nodeIdx)) {
                    if (getBackwardEdges(nodeIdx).length > 1 ||
                            getForwardEdges(Arrays.stream(getBackwardEdges(nodeIdx)).min().orElseThrow()).length == 1) {
                        addEdgeConstraint(ancestorIdx, nodeIdx);
                    }
                }
            }

            List<MPVariable> all_edges_to_end = new LinkedList<>();
            MPConstraint endConstraint = solver.makeConstraint(1, 1);
            for (int edgeStart : alnPog.getEnds()) {
                EdgeKey edgeKey = new EdgeKey(edgeStart, virtualEndIdx, ancestorIdx);
                MPVariable edge = edges.get(edgeKey);
                all_edges_to_end.add(edge);
            }
            addConstraintSum(endConstraint, all_edges_to_end, 1);
        }
    }

    private  HashMap<Integer, List<EdgeKey>> computeBypassMap() {
        HashMap<Integer, List<EdgeKey>> bypassMapByNode = new HashMap<>();
        for (int nodeIdx = 0; nodeIdx < alnPog.maxsize(); nodeIdx++) {

            ArrayList<EdgeKey> bypassingEdges = new ArrayList<>();
            int[] fwdEdges = null;
            if (!this.deadNodes.contains(nodeIdx)) {
                fwdEdges = getForwardEdges(nodeIdx);
            }

            for (int posTo : fwdEdges) {
                for (int intermediatePos = nodeIdx + 1; intermediatePos < posTo; intermediatePos++) {
                    bypassingEdges.add(new EdgeKey(nodeIdx, intermediatePos, 0));
                }
            }
            bypassMapByNode.put(nodeIdx, bypassingEdges);
        }

        return bypassMapByNode;
    }

    private void addEdgeConstraint(int ancestorIdx, int nodeIdx) {
        int iPrimeIndex = Arrays.stream(getBackwardEdges(nodeIdx)).max().orElseThrow();
        MPVariable aKIPrime = null;
        double constant = 0;
        if (iPrimeIndex == VIRTUAL_START) {
            constant = 1;
        } else {
            aKIPrime = this.ancestorPositionVars.get(ancestorIdx)[iPrimeIndex];
        }

        List<MPVariable> edgesBypassingI = new LinkedList<>();
        for (int posTo : getForwardEdges(iPrimeIndex)) {
            if (posTo <= nodeIdx) {
                continue;
            }
            MPVariable edge;
            if (getBackwardEdges(posTo).length == 1) {
                edge = this.ancestorPositionVars.get(ancestorIdx)[posTo];
            } else {
                edge = this.edges.get(new EdgeKey(iPrimeIndex, posTo, ancestorIdx));
            }
            edgesBypassingI.add(edge);
        }

        List<MPVariable> edgesBypassingIPrime = new LinkedList<>();
        for (int posFrom : getBackwardEdges(nodeIdx)) {
            if (posFrom == iPrimeIndex) {
                continue;
            }
            MPVariable edge = this.edges.get(new EdgeKey(posFrom, nodeIdx, ancestorIdx));
            edgesBypassingIPrime.add(edge);
        }

        MPConstraint constraint = solver.makeConstraint(constant, constant);
        // nodes can also exist as edges, need to account for this in the constraint coefficients
        double ancExisting = constraint.getCoefficient(this.ancestorPositionVars.get(ancestorIdx)[nodeIdx]);
        constraint.setCoefficient(this.ancestorPositionVars.get(ancestorIdx)[nodeIdx], ancExisting + 1);
        if (aKIPrime != null) {
            double existing = constraint.getCoefficient(aKIPrime);
            constraint.setCoefficient(aKIPrime, existing + -1);
        }
        addConstraintSum(constraint, edgesBypassingI, 1);
        addConstraintSum(constraint, edgesBypassingIPrime, -1);
    }

    /**
     * Get the indices of the positions that are connected to the given node index in the forward direction.
     * @param nodeIdx
     */
    private int[] getForwardEdges(int nodeIdx) {

        int[] forwardEdges;
        if (nodeIdx == VIRTUAL_START) {
            forwardEdges = alnPog.getStarts();
        } else {
            forwardEdges = alnPog.getNodeIndices(nodeIdx, true);
        }

        if (alnPog.isEndNode(nodeIdx)) {
            forwardEdges = append(forwardEdges, virtualEndIdx);
        }

        return forwardEdges;

    }

    private int[] getBackwardEdges(int nodeIdx) {

        int[] backwardEdges;
        if (nodeIdx == virtualEndIdx) {
            backwardEdges = alnPog.getEnds();
        } else {
            backwardEdges = alnPog.getNodeIndices(nodeIdx, false);
        }

        if (alnPog.isStartNode(nodeIdx)) {
            backwardEdges = append(backwardEdges, VIRTUAL_START);
        }

        return backwardEdges;

    }


    private void addConstraintSum(MPConstraint constraint, List<MPVariable> vars, double coefficient) {
        for (MPVariable var : vars) {
            double existing = constraint.getCoefficient(var);
            constraint.setCoefficient(var, existing + coefficient);
        }
    }


    private void addPenaltyConstraints() {


        for (int ancestralIdx : tree.getAncestors()) {

            MPVariable[] nodePosVar = ancestorPositionVars.get(ancestralIdx);

            for (int childIdx : tree.getChildren(ancestralIdx)) {

                MPVariable[] pen = new MPVariable[nPos];

                Integer[] nodeNeighbourPosVar = null;
                MPVariable[] nodeNeighborPosVarAncestor = null;
                MPVariable[] diffPos = null;

                boolean isExtant = false;
                if (tree.isLeaf(childIdx)) {
                    nodeNeighbourPosVar = extantBinarySeqs.get(childIdx);
                    isExtant = true;
                } else {
                    nodeNeighborPosVarAncestor = ancestorPositionVars.get(childIdx);
                    MPVariable lastVar = null;

                    diffPos = new MPVariable[nPos];
                    for (int pos = 0; pos < nPos; pos++) {

                        if (this.deadNodes.contains(pos)) {
                            continue;
                        }

                        if (this.nodesToSkip.contains(pos)) {
                            diffPos[pos] = lastVar;
                        } else {
                            diffPos[pos] = solver.makeBoolVar("");
                            lastVar = diffPos[pos];
                        }
                    }
                }

                for (int pos = 0; pos < nPos; pos++) {

                    if (this.deadNodes.contains(pos)) {
                        continue;
                    }

                    if (isExtant) {

                        if (this.nodesToSkip.contains(pos)) {
                            this.diff.put(new DiffKey(ancestralIdx, childIdx, pos),
                                    this.diff.get(new DiffKey(ancestralIdx, childIdx, pos - 1)));
                            continue;
                        }

                        // constraint - difference variables

                        if (nodeNeighbourPosVar[pos] == 1) {
                            // constraint: diff == 1 - nodePosVar[pos]
                            // rearrange: diff + nodePosVar[pos] == 1
                            MPVariable diffVar = solver.makeBoolVar("");
                            MPConstraint c = solver.makeConstraint(1, 1);
                            c.setCoefficient(diffVar, 1.0);
                            c.setCoefficient(nodePosVar[pos], 1.0);
                            this.diff.put(new DiffKey(ancestralIdx, childIdx, pos), diffVar);

                        } else if (nodeNeighbourPosVar[pos] == 0) {
                            this.diff.put(new DiffKey(ancestralIdx, childIdx, pos), nodePosVar[pos]);
                        }

                        // gap penalty constraints
                        if (pos == 0) {
                            // pen[0] == diff[0]
                            pen[pos] = solver.makeBoolVar("");
                            MPConstraint c = solver.makeConstraint(0, 0);
                            c.setCoefficient(pen[pos], 1.0);
                            c.setCoefficient(this.diff.get(new DiffKey(ancestralIdx, childIdx, pos)), -1.0);
                        } else {

                            if (nodeNeighbourPosVar[pos - 1] == 1 && nodeNeighbourPosVar[pos] == 0) {
                                pen[pos] = nodePosVar[pos];

                            } else if (nodeNeighbourPosVar[pos - 1] == 0 && nodeNeighbourPosVar[pos] == 1) {
                                pen[pos] = solver.makeBoolVar("");
                                MPConstraint constraint = solver.makeConstraint(1,1);
                                constraint.setCoefficient(pen[pos], 1);
                                constraint.setCoefficient(nodePosVar[pos], 1);

                            } else if (nodeNeighbourPosVar[pos - 1] == 1 && nodeNeighbourPosVar[pos] == 1) {
                                pen[pos] = solver.makeBoolVar("");
                                MPConstraint constraint = solver.makeConstraint(0,Double.POSITIVE_INFINITY);
                                constraint.setCoefficient(pen[pos], 1.0);
                                constraint.setCoefficient(nodePosVar[pos - 1], -1.0);
                                constraint.setCoefficient(nodePosVar[pos], 1.0);

                            } else if (nodeNeighbourPosVar[pos - 1] == 0 && nodeNeighbourPosVar[pos] == 0) {
                                pen[pos] = solver.makeBoolVar("");
                                MPConstraint constraint = solver.makeConstraint(0, Double.POSITIVE_INFINITY);
                                constraint.setCoefficient(pen[pos], 1.0);
                                constraint.setCoefficient(nodePosVar[pos], -1.0);
                                constraint.setCoefficient(nodePosVar[pos - 1], 1.0);
                            }
                        }

                        double penCoeff = objective.getCoefficient(pen[pos]);
                        objective.setCoefficient(pen[pos],  penCoeff + treeNeighbourAlphaPen[pos][childIdx]);
                        DiffKey diffKey = new DiffKey(ancestralIdx, childIdx, pos);
                        double diffCoeff = objective.getCoefficient(this.diff.get(diffKey));
                        objective.setCoefficient(this.diff.get(diffKey),  diffCoeff + this.nodeWeights[pos]);

                    } else {

                        if (this.nodesToSkip.contains(pos)) {
                            continue;
                        }

                        //Absolute difference constraints
                        // diff_pos[pos] <= node_pos_var[pos] + node_neighbor_pos_var[pos]
                        MPConstraint c1 = solver.makeConstraint(Double.NEGATIVE_INFINITY, 0);
                        c1.setCoefficient(diffPos[pos], 1.0);
                        c1.setCoefficient(nodePosVar[pos], -1.0);
                        c1.setCoefficient(nodeNeighborPosVarAncestor[pos], -1.0);

                        // diff_pos[pos] >= node_pos_var[pos] - node_neighbor_pos_var[pos]
                        MPConstraint c2 = solver.makeConstraint(0.0, Double.POSITIVE_INFINITY);
                        c2.setCoefficient(diffPos[pos], 1.0);
                        c2.setCoefficient(nodePosVar[pos], -1.0);
                        c2.setCoefficient(nodeNeighborPosVarAncestor[pos], 1.0);

                        // diff_pos[pos] >= node_neighbor_pos_var[pos] - node_pos_var[pos]
                        MPConstraint c3 = solver.makeConstraint(0.0, Double.POSITIVE_INFINITY);
                        c3.setCoefficient(diffPos[pos], 1.0);
                        c3.setCoefficient(nodeNeighborPosVarAncestor[pos], -1.0);
                        c3.setCoefficient(nodePosVar[pos], 1.0);

                        // diff_pos[pos] <= 2 - node_neighbor_pos_var[pos] - node_pos_var[pos]
                        MPConstraint c4 = solver.makeConstraint(Double.NEGATIVE_INFINITY, 2.0);
                        c4.setCoefficient(diffPos[pos], 1.0);
                        c4.setCoefficient(nodeNeighborPosVarAncestor[pos], 1.0);
                        c4.setCoefficient(nodePosVar[pos], 1.0);

                        c1.setIsLazy(true);
                        c4.setIsLazy(true);

                        pen[pos] = solver.makeBoolVar("");
                        if (pos == 0) {
                            MPConstraint c5 = solver.makeConstraint(0, 0);
                            c5.setCoefficient(pen[pos], 1.0);
                            c5.setCoefficient(diffPos[pos], -1.0);
                        } else {

                            // detect if sequence has changed
                            MPConstraint c0 = solver.makeConstraint(0, Double.POSITIVE_INFINITY);
                            c0.setCoefficient(pen[pos], 1);
                            c0.setCoefficient(diffPos[pos], -1);

                            // dead columns have no diff variable (diff is always 0 there)
                            if (!this.deadNodes.contains(pos - 1)) {
                                c0.setCoefficient(diffPos[pos - 1], 1);
                            }

//                            c0.setCoefficient(diffPos[pos - 1], 1);

                            List<MPVariable> parentEdgesBypassingI = new LinkedList<>();
                            List<MPVariable> childEdgesBypassingI = new LinkedList<>();
                            // get the set of edges that leave i-1 AND BYPASS i

                            if (!this.deadNodes.contains(pos - 1)) {
                                for (int posTo : getForwardEdges(pos - 1)) {

                                    if (posTo > pos) {
                                        MPVariable parentEdge;
                                        MPVariable childEdge;
                                        if (getBackwardEdges(posTo).length == 1) {
                                            parentEdge = nodePosVar[posTo];
                                            childEdge = nodeNeighborPosVarAncestor[posTo];
                                        } else {
                                            parentEdge = this.edges.get(new EdgeKey(pos - 1, posTo, ancestralIdx));
                                            childEdge = this.edges.get(new EdgeKey(pos - 1, posTo, childIdx));
                                        }
                                        parentEdgesBypassingI.add(parentEdge);
                                        childEdgesBypassingI.add(childEdge);
                                    }
                                }
                            }

                            // get the set of edges that enter i and bypass i-1
                            List<MPVariable> parentEdgesBypassingIMinus1 = new LinkedList<>();
                            List<MPVariable> childEdgesBypassingIMinus1 = new LinkedList<>();

                            if (!this.deadNodes.contains(pos)) {
                                for (int posFrom : getBackwardEdges(pos)) {

                                    if (posFrom < pos - 1) {

                                        MPVariable parentEdge;
                                        MPVariable childEdge;
                                        if (getBackwardEdges(pos).length == 1) {
                                            parentEdge = nodePosVar[pos];
                                            childEdge = nodeNeighborPosVarAncestor[pos];
                                        } else {
                                            parentEdge = this.edges.get(new EdgeKey(posFrom, pos, ancestralIdx));
                                            childEdge = this.edges.get(new EdgeKey(posFrom, pos, childIdx));
                                        }

                                        parentEdgesBypassingIMinus1.add(parentEdge);
                                        childEdgesBypassingIMinus1.add(childEdge);
                                    }
                                }
                            }

                            MPConstraint parentConstraint = solver.makeConstraint(-1, Double.POSITIVE_INFINITY);
                            parentConstraint.setCoefficient(pen[pos], 1.0);
                            parentConstraint.setCoefficient(diffPos[pos], -1.0);
                            addConstraintSum(parentConstraint, parentEdgesBypassingI, -1);
                            addConstraintSum(parentConstraint, parentEdgesBypassingIMinus1, -1);

                            MPConstraint childConstraint = solver.makeConstraint(-1, Double.POSITIVE_INFINITY);
                            childConstraint.setCoefficient(pen[pos], 1.0);
                            childConstraint.setCoefficient(diffPos[pos], -1.0);
                            addConstraintSum(childConstraint, childEdgesBypassingI, -1);
                            addConstraintSum(childConstraint, childEdgesBypassingIMinus1, -1);

                        }

                        double existingPen = objective.getCoefficient(pen[pos]);
                        objective.setCoefficient(pen[pos], existingPen +  treeNeighbourAlphaPen[pos][childIdx]);

                        double existingDiff = objective.getCoefficient(diffPos[pos]);
                        objective.setCoefficient(diffPos[pos], existingDiff + this.nodeWeights[pos]);

                    }
                }
            }
        }
    }

    /**
     * Create a unique key for an edge in the POG associated with a specific ancestor.
     * Allows this to be used as a key in hash maps.
     */
    record EdgeKey(int from, int to, int ancestorIdx) {}
    record DiffKey(int ancestorIdx, int childIdx, int pos) {}

}
