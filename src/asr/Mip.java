package asr;

import bn.ctmc.*;
import bn.ctmc.matrix.*;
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
import util.CachedOrToolsLoader;

public class Mip {

    private static final double MAX_PENALTY = 1000.0;
    public static double MIN_MU_LAMBDA_VALUE = 0.001;
    public static double MAX_MU_LAMBDA_VALUE = 100;
    private static final int GAP = 0;
    private static final int NON_GAP = 1;
    private static final int VIRTUAL_START = -1;
    private static final int VIRTUAL_NODES = 2;
    private static final double RATIO = 0.2;
    private static final double BETA = 1.0;
    private static final int MIN_LEAVES_FOR_KERNEL_FIT = 4;
    private static final double DEFAULT_KERNEL_TAU = 1.0;
    private static final double DEFAULT_KERNEL_ALPHA = 0.05;

    private final HashMap<Integer, Integer[]> extantBinarySeqs;
    private final POAGraph alnPog;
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
    private final int[] nodeWeights;
    private HashMap<Integer, MPVariable[]> ancestorPositionVars;
    private MPObjective objective;
    private final HashMap<EdgeKey, MPVariable> edges = new HashMap<>();
    private final HashMap<DiffKey, MPVariable> diff = new HashMap<>();
    private final int virtualEndIdx;
    private final HashSet<Integer> deadNodes;
    HashMap<Integer, Set<Integer>> nodesForcedToZero;
    HashMap<Integer, Integer> insertionPoints;
    HashMap<Integer, HashMap<Integer, HashMap<Integer, Double>>> weightedAncestralPogs;
    private final HashMap<Integer, Double> objD;   // Weight * RATIO * diff
    private final HashMap<Integer, Double> objP;   // gap-opening penalty * pen
    private final HashMap<Integer, Double> objE;   // BETA * edge cost * edge
    private final HashMap<Integer, int[]> siteConst;
    private boolean verbose = false;
    private int timeLimit = 60 * 60 * 1000; // default time limit in milliseconds (1 hour)

    public Mip(POGTree pogTree, EnumSeq.Alignment<Enumerable> aln, String solverName, String substModelName,
               int nThreads, boolean useBranchLengths, boolean verbose, int timeLimit) {

        this.tree = pogTree.getTree();
        this.extantBinarySeqs = createBinarySeqMap(aln, tree);
        this.alnPog = new POAGraph(aln);
        this.nPos =  aln.getWidth();
        this.objD = new HashMap<>();
        this.objP = new HashMap<>();
        this.objE = new HashMap<>();
        this.siteConst = new HashMap<>();
        this.aln = aln;
        this.nThreads = nThreads;
        this.solverName = solverName;
        this.substModelName = substModelName;
        this.useBranchLengths = useBranchLengths;
        this.nodeWeights = new int[nPos];
        Arrays.fill(this.nodeWeights, 1);
        this.virtualEndIdx = nPos;
        this.deadNodes = this.identifyGapOnlyColumns();
        this.identifyNodesToSkip();
        this.nodesForcedToZero = findNodesSetToZero();
        this.insertionPoints = findInsertionPoints();
        this.weightedAncestralPogs = kernelAncestorPogs();
        this.treeNeighbourAlphaPen = calcLogDistPenalties();
        this.verbose = verbose;
        this.timeLimit = timeLimit;
    }

    /**
     * Run the MIP solver for indel inference and return the ancestral sequences.
     * @return A HashMap where the key is the ancestor index and the value is an array of integers
     * representing the inferred ancestral sequence.
     */
    public HashMap<Integer, Integer[]> runMPSolverIndelInference() {

        if (verbose) {
            System.out.println("Loading native libraries for Google-OR Tools..." + "\n");
        }

        //Loader.loadNativeLibraries(); // link to Google-OR Tools
        CachedOrToolsLoader.loadNativeLibraries();
        this.solver = MPSolver.createSolver(solverName);

        if (this.solver == null) {
            GRASP.usage(6, "Could not create MIP solver with " + solverName);
        }

        objective = solver.objective();

        if (!this.deadNodes.isEmpty()) {
            System.out.println("WARNING: input alignment has columns with only gap characters." + "\n");
        }

        if (verbose) {
            System.out.println("Constructing MIP indel model using " + solverName + "..." + "\n");
        }
        createAncestralPositionVariables();
        createEdgeVariables();
        addPenaltyConstraints();
        objective.setMinimization();

        if (verbose) {
            solver.enableOutput();
        }

        int actualThreadsUsed = this.nThreads;
        if (solverName.equalsIgnoreCase("SCIP")) {
            // SCIP creates concurrent solvers - there appears to be a bug where other workers
            // are not terminated when a solution is found.
            if (verbose) System.out.println("SCIP solver chosen - using single thread for solving." + "\n");
            solver.setSolverSpecificParametersAsString("lp/initalgorithm = d");
            solver.setNumThreads(1);
            actualThreadsUsed = 1;
        } else if (solverName.equalsIgnoreCase("Gurobi")) {
            if (verbose) System.out.println("Gurobi solver chosen." + "\n");
            solver.setSolverSpecificParametersAsString("Presolve=-1,FeasibilityTol=1e-06, IntFeasTol=1e-05, OptimalityTol=1e-06, Method=1, DegenMoves=0, Threads=" + this.nThreads);
            //solver.setSolverSpecificParametersAsString("Presolve=-1,Threads=" + this.nThreads);
        }

        if (verbose) {
            System.out.println(solverName + "(" + solver.solverVersion().strip() + ") model build complete. Starting solver with " + actualThreadsUsed + (actualThreadsUsed == 1 ? " thread..." : " threads..." + "\n"));
        }

        solver.setTimeLimit((long) timeLimit * 60 * 1000); // convert to milliseconds

        MPSolver.ResultStatus resultStatus = solver.solve();

        if (resultStatus == MPSolver.ResultStatus.OPTIMAL) {
            if (verbose) {
                System.out.println("Optimal solution found");
                System.out.printf("Indel solution found in %d min, %d sec%n", TimeUnit.MILLISECONDS.toMinutes(solver.wallTime()),
                        TimeUnit.MILLISECONDS.toSeconds(solver.wallTime()) - TimeUnit.MINUTES.toSeconds(TimeUnit.MILLISECONDS.toMinutes(solver.wallTime())));
                printObjectiveComponents();
            }
        } else if (resultStatus == MPSolver.ResultStatus.FEASIBLE) {
            if (verbose) {
                System.out.println("Feasible solution found");
                System.out.printf("Indel solution found in %d min, %d sec%n", TimeUnit.MILLISECONDS.toMinutes(solver.wallTime()),
                        TimeUnit.MILLISECONDS.toSeconds(solver.wallTime()) - TimeUnit.MINUTES.toSeconds(TimeUnit.MILLISECONDS.toMinutes(solver.wallTime())));
                printObjectiveComponents();
            }
        } else if (resultStatus == MPSolver.ResultStatus.INFEASIBLE) {
            System.err.println("Indel model is infeasible given the input alignment.");
            return null;
        } else if (resultStatus == MPSolver.ResultStatus.NOT_SOLVED) {
            System.err.println("No solution found or a solution could not be identified with the given time limit.");
            return null;
        }

        return extractSolutionMPSolver(ancestorPositionVars);
    }

    /**
     * Create integer position variables for ancestor sequences bounded between 0 and 1. These represent the
     * actual sequence positions for each ancestor in the tree.
     */
    private void createAncestralPositionVariables() {

        HashMap<Integer, MPVariable[]> ancestorSeqVars = new HashMap<>();
        for (int ancestorIdx : tree.getAncestors()) {
            MPVariable[] seqVars = new MPVariable[nPos];
            ancestorSeqVars.put(ancestorIdx, seqVars);
        }

        this.ancestorPositionVars = ancestorSeqVars;
    }

    /**
     * Create edge variables for the MIP model. These variables represent the edges in the ancestral POGs and
     * are used to enforce constraints related to the presence or absence of sequence positions in ancestor sequences.
     */
    private void createEdgeVariables() {

        final double INF = Double.POSITIVE_INFINITY;
        // bypass map: for each node in the global POG, which edges bypass it
        HashMap<Integer, List<EdgeKey>> bypassMapByNode = computeBypassMap();

        // ---- site variables --------------------------------------------------------------
        for (int ancestorIdx : tree.getAncestors()) {

            // the actual decision variables for the ancestor sequence positions
            MPVariable[] seqVars = new MPVariable[alnPog.maxsize()];
            // the constant values for the ancestor sequence positions, -1 if a decision variable,
            // 0 if forced absent, 1 if forced present
            int[] consts = new int[seqVars.length];
            this.ancestorPositionVars.put(ancestorIdx, seqVars);
            this.siteConst.put(ancestorIdx, consts);

            for (int nodeIdx = 0; nodeIdx < seqVars.length; nodeIdx++) {

                // skip this node (i.e., use the previous node's state)
                if (this.nodesToSkip.contains(nodeIdx)) {
                    seqVars[nodeIdx] = seqVars[nodeIdx - 1];
                    consts[nodeIdx] = consts[nodeIdx - 1];
                    continue;
                }

                // all-gap column: constant 0
                if (this.deadNodes.contains(nodeIdx)) {
                    seqVars[nodeIdx] = solver.makeBoolVar("");
                    seqVars[nodeIdx].setUb(0);
                    consts[nodeIdx] = 0;
                    continue;
                }

                // grab all the edges that bypass this node in the ancestor's POG,
                List<EdgeKey> bypassing = bypassMapByNode.get(nodeIdx);
                // The set of nodes that are forced to be absent, this is based on the most parsimonious insertion point
                // which is the MRCA of all leaves that have a non-gap character at this site.
                // If the ancestor is outside of the insertion subtree, then it is forced to be absent.
                Set<Integer> forced = this.nodesForcedToZero.get(nodeIdx);


                // Is this site forced absent for this ancestor?
                if (forced != null && forced.contains(ancestorIdx)) {
                    if (bypassing.isEmpty()) {
                        throw new IllegalStateException("Ancestor " + ancestorIdx + " site " + nodeIdx
                                + " is forced absent but no edge bypasses it");
                    }
                    seqVars[nodeIdx] = solver.makeBoolVar("");
                    seqVars[nodeIdx].setUb(0);
                    consts[nodeIdx] = 0;
                    continue;
                }

                // if there are no bypassing edges, then this site must be present for this ancestor
                if (bypassing.isEmpty()) {
                    seqVars[nodeIdx] = solver.makeBoolVar("");
                    seqVars[nodeIdx].setLb(1);
                    consts[nodeIdx] = 1;
                    continue;
                }

                // Otherwise, we have a bypassing edge, so we need to create a constraint that ensures that either
                // the site is present or one of the bypassing edges is used.
                // site + sum(bypassing edges) == 1
                consts[nodeIdx] = -1;
                seqVars[nodeIdx] = solver.makeBoolVar("");
                // each variable has a matching coefficient
                MPVariable[] vars = new MPVariable[bypassing.size() + 1];
                double[] coefs = new double[vars.length];
                vars[0] = seqVars[nodeIdx];
                coefs[0] = 1;
                int n = 1;
                for (EdgeKey key : bypassing) {
                    EdgeKey edgeKey = new EdgeKey(key.from(), key.to(), ancestorIdx);
                    MPVariable e = this.edges.get(edgeKey);
                    if (e == null) {
                        e = solver.makeBoolVar("");
                        this.edges.put(edgeKey, e);
                    }
                    vars[n] = e;
                    coefs[n] = 1;
                    n++;
                }
                addRow(1, 1, vars, coefs);
            }
        }

        // ---- single insertion (Dollo): child <= parent; a carrier leaf forces its parent present ----
        for (int ancestorIdx : tree.getAncestors()) {
            MPVariable[] parentVars = this.ancestorPositionVars.get(ancestorIdx);
            for (int childIdx : tree.getChildren(ancestorIdx)) {
                for (int nodeIdx = 0; nodeIdx < alnPog.maxsize(); nodeIdx++) {

                    // don't consider nodes that are skipped or dead, since they are not part of the optimization
                    if (this.nodesToSkip.contains(nodeIdx) || this.deadNodes.contains(nodeIdx)) continue;

                    Set<Integer> forced = this.nodesForcedToZero.get(nodeIdx);
                    // if the ancestor site is forced absent, then we don't need to add a constraint for this child
                    if (forced != null && forced.contains(ancestorIdx)) continue;

                    MPVariable parent = parentVars[nodeIdx];

                    if (tree.isLeaf(childIdx)) {
                        // Extants are input data, parent site must be present if we're inside the insertion
                        // subtree and the leaf has a non-gap character at this site.
                        if (this.extantBinarySeqs.get(childIdx)[nodeIdx] == NON_GAP) {
                            parent.setLb(1);
                        }
                        continue;
                    }

                    // child forced absent
                    if (forced != null && forced.contains(childIdx)) continue;

                    // any case where the consts are >= 0 implies there is no decision variable for this site,
                    // so we don't need to add a constraint
                    int pc = this.siteConst.get(ancestorIdx)[nodeIdx];
                    int cc = this.siteConst.get(childIdx)[nodeIdx];
                    if (pc == 1 || cc == 0) continue;
                    if (pc >= 0 && cc >= 0) continue;

                    // constraint: child <= parent ; if child is present, parent must be present
                    MPVariable child = this.ancestorPositionVars.get(childIdx)[nodeIdx];
                    addRow(Double.NEGATIVE_INFINITY, 0, new MPVariable[]{child, parent}, new double[]{1, -1});
                }
            }
        }

        // ---- edge costs: BETA * (w - best) per edge used -------------------------------------
        for (int ancestorIdx : tree.getAncestors()) {

            // the weighted ancestral POG for this ancestor
            HashMap<Integer, HashMap<Integer, Double>> pog = this.weightedAncestralPogs.get(ancestorIdx);
            MPVariable[] seq = this.ancestorPositionVars.get(ancestorIdx);

            for (Map.Entry<Integer, HashMap<Integer, Double>> e : pog.entrySet()) {
                int from = e.getKey();
                HashMap<Integer, Double> values = e.getValue();
                if (values.isEmpty()) continue;

                double min = Double.POSITIVE_INFINITY;
                for (double weight : values.values()) {
                    // The weighted -ln p(site b| site a)
                    // The minimum weight is the best edge for this site, so we subtract it from all edges
                    // to make the best edge cost 0
                    min = Math.min(min, weight);
                }

                for (Map.Entry<Integer, Double> f : values.entrySet()) {
                    int to = f.getKey();
                    double cost = f.getValue() - min;
                    if (cost == 0) continue;

                    double weighted = BETA * cost;
                    EdgeKey edgeKey = new EdgeKey(from, to, ancestorIdx);

                    // adjacent, or only jumps over dead sites
                    boolean adjacent = true;
                    for (int p = from + 1; p < to; p++) {
                        if (!this.deadNodes.contains(p)) {
                            adjacent = false;
                            break;
                        }
                    }

                    if (adjacent) {
                        if (this.nodesToSkip.contains(to)) continue;       // inside a skipped block

                        // need to create a variable to represent this edge,
                        // and a constraint to ensure that it is only used if both sites are present
                        MPVariable edge = solver.makeBoolVar("");
                        this.edges.put(edgeKey, edge);

                        // edge >= seq[from] + seq[to] - 1 ; virtual start/end count as the constant 1
                        double lb = -1;
                        MPConstraint row = solver.makeConstraint(0, INF);
                        row.setCoefficient(edge, 1);
                        if (from < 0) {
                            // virtual start which is always present i.e. a value of 1
                            lb += 1;
                        } else {
                            // make sure we add any coefficients already present for seq[from]
                            row.setCoefficient(seq[from], row.getCoefficient(seq[from]) - 1);
                        }

                        if (to >= nPos) {
                            lb += 1;
                        }
                        else {
                            row.setCoefficient(seq[to], row.getCoefficient(seq[to]) - 1);
                        }
                        row.setLb(lb);

                        addTerm(objE, edge, weighted);
                    } else {
                        // Simply add the cost of this edge to the objective function
                        // if it is active it's weight will be added to the objective.
                        MPVariable edge = this.edges.get(edgeKey);         // bypass edge: already created above
                        if (edge != null) addTerm(objE, edge, weighted);
                    }
                }
            }
        }
    }

    /**
     * Add penalty constraints to the MIP model. These constraints enforce the relationship between
     * the difference variables, gap-opening variables, and the ancestor position variables for each
     * ancestor-child pair in the tree.
     */
    private void addPenaltyConstraints() {

        final double INF = Double.POSITIVE_INFINITY;
        final double NINF = Double.NEGATIVE_INFINITY;

        // k=parent, l=child, d=difference, pen=gap-opening penalty
        for (int anc : tree.getAncestors()) {
            MPVariable[] k = ancestorPositionVars.get(anc);
            int[] kc = siteConst.get(anc);

            for (int child : tree.getChildren(anc)) {

                boolean leaf = tree.isLeaf(child);
                // child can be a leaf or an ancestor, so need to use actual integer values or decision variables
                Integer[] x = leaf ? extantBinarySeqs.get(child) : null;
                MPVariable[] l = leaf ? null : ancestorPositionVars.get(child);
                int[] lc = leaf ? null : siteConst.get(child);

                // ---------------- difference and penalty variables ----------------
                MPVariable[] d = new MPVariable[nPos];
                MPVariable[] pen = new MPVariable[nPos];

                for (int pos = 0; pos < nPos; pos++) {

                    // skip all gap columns
                    if (deadNodes.contains(pos)) continue;

                    // assign the difference penalty to previous node for skipped nodes
                    if (nodesToSkip.contains(pos)) {             // merged block: shares the head's diff
                        d[pos] = d[pos - 1];
                        continue;
                    }

                    // if this site is always present, this applies to every ancestor and child, so no penalty is incurred
                    if (kc[pos] == 1) continue;
                    // If there are no decision variables and the parent and child are both constant and equal, then no penalty is incurred
                    if (!leaf && kc[pos] >= 0 && kc[pos] == lc[pos]) continue;   // both constant and equal

                    // ---------------- difference variable ----------------
                    if (leaf) {
                        if (x[pos] == NON_GAP) {                 // diff = 1 - k
                            d[pos] = solver.makeBoolVar("");
                            addRow(1, 1, new MPVariable[]{d[pos], k[pos]}, new double[]{1, 1});
                        } else {
                            // diff = k
                            d[pos] = k[pos];
                        }
                    } else {
                        // this is just the absolute difference between the parent and child
                        d[pos] = solver.makeBoolVar("");
                        MPVariable[] v = {d[pos], k[pos], l[pos]};
                        addRow(NINF, 0, v, new double[]{1, -1, -1}).setIsLazy(true);   // d <= k + l
                        addRow(0, INF,  v, new double[]{1, -1,  1});                   // d >= k - l
                        addRow(0, INF,  v, new double[]{1,  1, -1});                   // d >= l - k
                        addRow(NINF, 2, v, new double[]{1,  1,  1}).setIsLazy(true);   // d <= 2 - k - l
                    }

                    // ---------------- gap-opening variable ----------------
                    if (pos == 0) {
                        // first position is trivially the same as the difference variable, since
                        // there is no previous position to compare to
                        pen[pos] = d[pos];
                    } else {
                        int prev = pos - 1;
                        if (leaf) {
                            boolean xp = x[prev] == NON_GAP;
                            boolean xc = x[pos] == NON_GAP;
                            if (xp && !xc) {
                                // (1,0): pen = k[pos]
                                pen[pos] = k[pos];
                            } else if (!xp && xc) {
                                // (0,1): pen = 1 - k[pos]
                                pen[pos] = solver.makeBoolVar("");
                                addRow(1, 1, new MPVariable[]{pen[pos], k[pos]}, new double[]{1, 1});
                            } else if (xp) {
                                // (1,1): pen >= k[prev] - k[pos]
                                pen[pos] = solver.makeBoolVar("");
                                addRow(0, INF, new MPVariable[]{pen[pos], k[prev], k[pos]}, new double[]{1, -1, 1});
                            } else {
                                // (0,0): pen >= k[pos] - k[prev]
                                pen[pos] = solver.makeBoolVar("");
                                addRow(0, INF, new MPVariable[]{pen[pos], k[pos], k[prev]}, new double[]{1, -1, 1});
                            }
                        } else {
                            // ancestral cases
                            pen[pos] = solver.makeBoolVar("");

                            // pen >= diff[pos] - diff[prev]   (diff[prev] == null means constant 0)
                            if (d[prev] != null) {
                                addRow(0, INF, new MPVariable[]{pen[pos], d[pos], d[prev]}, new double[]{1, -1, 1});
                            } else {
                                addRow(0, INF, new MPVariable[]{pen[pos], d[pos]}, new double[]{1, -1});
                            }

                            // capture the case where the gap opening pattern switches.
                            // pen >= l[prev] + (1-k[prev]) + (1-l[pos]) + k[pos] - 3
                            addRow(-1, INF, new MPVariable[]{pen[pos], l[prev], k[prev], l[pos], k[pos]},
                                    new double[]{1, -1, 1, 1, -1});
                            // pen >= l[pos] + (1-k[pos]) + (1-l[prev]) + k[prev] - 3
                            addRow(-1, INF, new MPVariable[]{pen[pos], l[pos], k[pos], l[prev], k[prev]},
                                    new double[]{1, -1, 1, 1, -1});
                        }
                    }

                    // ---------------- objective components ----------------
                    addTerm(objD, d[pos],   nodeWeights[pos] * RATIO);
                    addTerm(objP, pen[pos], treeNeighbourAlphaPen[pos][child]);
                }
            }
        }
    }

    /** objective += coef * v, remembering which component the term belongs to. */
    private void addTerm(HashMap<Integer, Double> component, MPVariable v, double coef) {
        if (v == null || coef == 0) return;
        component.merge(v.index(), coef, Double::sum);
        objective.setCoefficient(v, objective.getCoefficient(v) + coef);   // setCoefficient replaces, so accumulate
    }

    /** lb <= sum(coefs[i] * vars[i]) <= ub. Repeated variables are accumulated. */
    private MPConstraint addRow(double lb, double ub, MPVariable[] vars, double[] coefs) {
        MPConstraint r = solver.makeConstraint(lb, ub);
        for (int i = 0; i < vars.length; i++) {
            r.setCoefficient(vars[i], r.getCoefficient(vars[i]) + coefs[i]);
        }
        return r;
    }

    private void printObjectiveComponents() {
        double d = componentValue(objD), p = componentValue(objP), e = componentValue(objE);
        System.out.printf("Objective components: diff=%.6f  gapOpen=%.6f  edge=%.6f Solver objective: %.6f%n \n",
                d, p, e, objective.value());
    }

    /**
     * Compute the value of a component of the objective function by summing the products of the
     * coefficients and the solution values of the corresponding variables.
     * @param component A HashMap where the key is the variable index and the value is the
     *                  coefficient for that variable in the component.
     * @return The computed value of the component in the objective function.
     */
    private double componentValue(HashMap<Integer, Double> component) {
        double s = 0;
        for (Map.Entry<Integer, Double> e : component.entrySet()) {
            s += e.getValue() * solver.variable(e.getKey()).solutionValue();
        }
        return s;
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
     * Identify nodes in the alignment POG that can be skipped in the MIP model.
     */
    private void identifyNodesToSkip() {
        for (int nodeIdx = 0; nodeIdx < nPos - 1; nodeIdx++) {
            if (this.deadNodes.contains(nodeIdx)) continue;

            int[] fwd = getForwardEdges(nodeIdx);
            // if the node has a single forward edge to the next node and that next node has a single
            // backward edge from this node, then we can skip the next node in the MIP model.
            if (fwd.length == 1 && fwd[0] == nodeIdx + 1 && getBackwardEdges(nodeIdx + 1).length == 1) {
                this.nodesToSkip.add(nodeIdx + 1);
            }
        }

        // weight of a block head = block size
        Arrays.fill(this.nodeWeights, 1);
        int head = -1;
        for (int p = 0; p < nPos; p++) {
            if (this.deadNodes.contains(p)) { head = -1; continue; }
            if (this.nodesToSkip.contains(p)) this.nodeWeights[head] += 1;
            else head = p;
        }
    }

    private int[] sortDistinctLeafEdges(List<List<Integer>> leafEdgePairs) {

        HashSet<Integer> distinct = new HashSet<>();
        for (List<Integer> pairs : leafEdgePairs) {
            distinct.addAll(pairs);
        }
        return distinct.stream().sorted().mapToInt(Integer::intValue).toArray();
    }


    /** leafEdgePairs.get(i) = encoded (start, end) edges of the leaf tree node leafIndices[i]. */
    private List<List<Integer>> getLeafEdgePairs(int[] leafIndices) {
        List<List<Integer>> leafEdgePairs = new ArrayList<>(leafIndices.length);
        for (int leafIdx : leafIndices) {                      // same order as leafNumber
            List<Integer> pairs = new ArrayList<>();
            HashMap<Integer, ArrayList<Integer>> outEdges = recordLeafEdges(leafIdx);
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
        List<Integer> sizes = new ArrayList<>();          // sizes.get(b) = number of out-edges of block b
        List<Integer> blockOfEdges = new ArrayList<>();   // block number of each edge
        int prevStart = Integer.MIN_VALUE;
        for (int edge : sortedEdges) {
            int start = edge / (aln.getWidth() + VIRTUAL_NODES) - 1;
            if (start != prevStart) {
                sizes.add(0);
                prevStart = start;
            }
            sizes.set(sizes.size() - 1, sizes.get(sizes.size() - 1) + 1);
            blockOfEdges.add(sizes.size() - 1);
        }

        List<int[]> result = new ArrayList<>();
        result.add(blockOfEdges.stream().mapToInt(Integer::intValue).toArray());
        result.add(sizes.stream().mapToInt(Integer::intValue).toArray());
        return result;
    }



    private HashMap<Integer,  HashMap<Integer, HashMap<Integer, Double>>> kernelAncestorPogs() {

        // data structures required
        int[] leafIndices = tree.getLeaves();
        int nLeaves = leafIndices.length;
        HashMap<Integer, Integer> leafNumber = new HashMap<>();
        for (int i = 0; i < nLeaves; i++) {
            leafNumber.put(leafIndices[i], i);
        }
        List<List<Integer>> leafEdgePairs = getLeafEdgePairs(leafIndices);
        int[] edges = sortDistinctLeafEdges(leafEdgePairs);
        List<List<Integer>> edgesUsed = collectEdges(edges, leafEdgePairs);
        List<int[]> groupEdgesBySite = groupEdgesBySite(edges);
        int[] blockOfEdges = groupEdgesBySite.get(0);
        int[] blockSize = groupEdgesBySite.get(1);
        int nEdges = edges.length;

        // work out parameters for the kernel function with a grid search over tau and alpha;
        // too few leaves to fit anything, so fall back to fixed defaults
        double tau;
        double alpha;
        if (nLeaves < MIN_LEAVES_FOR_KERNEL_FIT) {
            tau = DEFAULT_KERNEL_TAU;
            alpha = DEFAULT_KERNEL_ALPHA;
        } else {
            double[] params = fitKernelParams(edges, edgesUsed, blockOfEdges, blockSize, leafIndices, leafNumber);
            tau = params[0];
            alpha = params[1];
        }
        if (verbose) {
            System.out.println("Kernel parameters: tau=" + tau + ", alpha=" + alpha + "\n");
        }

        double decayFactor = Math.exp(-1.0 / tau);
        HashMap<Integer, double[]> supportFromBelow = supportFromBelow(decayFactor, edgesUsed, leafNumber, nEdges);
        HashMap<Integer, double[]> supportFromEverywhere = supportFromAllLeaves(supportFromBelow, decayFactor, nEdges);

        HashMap<Integer,  HashMap<Integer, HashMap<Integer, Double>>> result = new HashMap<>();
        for (int i : tree.getAncestors()) {
            double[] costs = edgeCosts(supportFromEverywhere.get(i), blockOfEdges, blockSize, alpha);
            HashMap<Integer, HashMap<Integer, Double>> pog = new HashMap<>();
            for (int e = 0; e < nEdges; e++) {
                int start = edges[e] / (aln.getWidth() + VIRTUAL_NODES) - 1;
                int end = edges[e] % (aln.getWidth() + VIRTUAL_NODES) - 1;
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
//        if (GRASP.VERBOSE) {
//            System.out.println("tau = " + bestTau + ", alpha = " + bestAlpha + ", log-likelihood = " + bestValue);
//        }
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


    private double[][] calcLogDistPenalties() {

        double[][] treeNeighbourAlphaPen = new double[this.aln.getWidth()][this.tree.getSize()];
        double[] sorted = Arrays.stream(tree.getValidDistances()).sorted().toArray();
        double[] penLogSorted = new double[sorted.length];
        for (int i = 0; i < sorted.length; i++) {
            double value = sorted[i];
            if (value == 0.0) {
                value = 1e-6; // Avoid log(0)
            }
            double pen = Math.log(1.0 + 1.0 / value);
            penLogSorted[i] = pen;


        }

        double[] logSorted = penLogSorted;
        int n = logSorted.length;
        double medianBranchLength;
        if (n % 2 == 0) {
            medianBranchLength =  (logSorted[n / 2 - 1] + logSorted[n / 2]) / 2.0;
        } else {
            medianBranchLength =  logSorted[n / 2];
        }

        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
                if (tree.getParent(bpidx) == -1) {
                    continue; // ignore root
                }
                double value = tree.getDistance(bpidx);
                if (value == 0.0) {
                    value = 1e-6; // Avoid log(0)
                }
                double penalty = Math.log(1.0 + 1.0 / value);
                treeNeighbourAlphaPen[colIdx][bpidx] = penalty / medianBranchLength;
            }
        }

        return treeNeighbourAlphaPen;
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

    private PIPSubstModel createGapSubstModel(double mu, double lambda) {
        PIPSubstModel gapModel;
        switch (substModelName) {
            case "JTT" -> gapModel = new JTTPIP(mu, lambda);
            case "JC" -> gapModel = new JCPIP(mu, lambda);

            default -> throw new IllegalArgumentException("Unrecognized gap substitution model: " + substModelName);
        }
        return gapModel;
    }

    private HashMap<Integer, Set<Integer>> findNodesSetToZero() {

        HashMap<Integer, Set<Integer>> forcedZero = new HashMap<>();
        Map<String, Integer> alnMap = aln.getMap();
        Set<Integer> allAncestors = new HashSet<>();
        for (int ancestorIdx : tree.getAncestors()) {
            allAncestors.add(ancestorIdx);
        }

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



    /** intermediate site -> the edges (from, to) that jump over it (ancestor index is a placeholder). */
    private HashMap<Integer, List<EdgeKey>> computeBypassMap() {
        HashMap<Integer, List<EdgeKey>> map = new HashMap<>();
        for (int i = 0; i < alnPog.maxsize(); i++) map.put(i, new ArrayList<>());

        for (int from = VIRTUAL_START; from < alnPog.maxsize(); from++) {
            if (from != VIRTUAL_START && this.deadNodes.contains(from)) continue;
            for (int to : getForwardEdges(from)) {
                for (int mid = from + 1; mid < to; mid++) {
                    if (!this.deadNodes.contains(mid)) {
                        map.get(mid).add(new EdgeKey(from, to, 0));
                    }
                }
            }
        }
        return map;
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

    /**
     * Create a unique key for an edge in the POG associated with a specific ancestor.
     * Allows this to be used as a key in hash maps.
     */
    record EdgeKey(int from, int to, int ancestorIdx) {}
    record DiffKey(int ancestorIdx, int childIdx, int pos) {}


//    void calcColRates() {
//        System.out.println("Inferring positions");
//        Prediction bepIndels = Prediction.PredictByParsimony(pogTree); // Prediction.PredictByBidirEdgeParsimony(pogTree);
//        bepIndels.getJoint(GRASP.MODEL, GRASP.RATES);
//
//        System.out.println("Retrieving POGS");
//        Map<Object, POGraph> pogs = bepIndels.getAncestors(GRASP.Inference.JOINT);
//        String[] ancnames = new String[pogs.size()];
//        Object[][] ancSeqsGappy = new Object[pogs.size()][];
//        Object[][] ancSeqsNoGap = new Object[pogs.size()][];
//        System.out.println("Extracting column rates");
//        GRASP.extractAncestralSequences(ancSeqsGappy, ancSeqsNoGap, pogs, bepIndels, ancnames);
//        Double[] columnRates = new Double[aln.getWidth()];
//        double[] rateSampleCollection = TrAVIS.calculateColumnIndelRates(bepIndels.getTree(), aln, ancSeqsGappy, columnRates);
//        double[] rates;
//        double[] ratePriors;
//        RateModel zig;
//
//        if (rateSampleCollection.length > 0) {
//            System.out.println("Fitting zero-inflated gamma mixture model to column indel rate samples...");
////                    zig = RateModel.bestfit(Arrays.stream(rateSampleCollection).toArray(), 42);
//            ZeroInflatedGamma gd = ZeroInflatedGamma.fitMLE(Arrays.stream(rateSampleCollection).toArray(),42);
//            ZeroInflatedGamma gd1 = new ZeroInflatedGamma(gd.getZIP(), gd.getShape(), 1.0/gd.getShape(), 42);
////                    double[] test = zig.getMeanGammaRates(GRASP.NUM_GAMMA_CATEGORIES);
////                    System.out.println(Arrays.toString(test));
//            System.out.println(gd1.getTrAVIS());
////                    System.out.println(gd1.getTrAVIS());
//            rates = gd1.getMeanGammaRates(GRASP.NUM_GAMMA_CATEGORIES);
//            System.out.println(Arrays.toString(rates));
//
//        } else {
//            rates = new double[GRASP.NUM_GAMMA_CATEGORIES];
//            Arrays.fill(rates, 1.0);
//        }
//
//        ratePriors = new double[GRASP.NUM_GAMMA_CATEGORIES];
//        Arrays.fill(ratePriors, Math.log(1.0 / GRASP.NUM_GAMMA_CATEGORIES));
//
//        double[][] rateAdjustedDists = new double[rates.length][tree.getSize()];
//        int[] columnRateCategories = null;
//
//        if (GRASP.RANDOM_RATES) {
//            System.out.println("Random indel rates selected - assigning random rates to each column...");
//        } else if (GRASP.SIMPLE_RATES) {
//            double[] gapOccupancy = new double[aln.getWidth()];
//            for (int i = 0; i < aln.getWidth(); i++) {
//                gapOccupancy[i] = 1 - (aln.getOccupancy(i) / (double) aln.getHeight());
//            }
//
//            int numSections = rates.length;
//            Binner splitter = new Binner.QuantileBinner(numSections, false);
//            splitter.fit(gapOccupancy, true);
//            System.out.println(Arrays.toString(splitter.getBinEdges()));
//            columnRateCategories = new int[aln.getWidth()];
//            for (int i = 0; i < aln.getWidth(); ++i) {
//                double occupancy = gapOccupancy[i];
//                int rateCategory = splitter.transform(occupancy);
//                columnRateCategories[i] = rateCategory;
//            }
//
//        } else {
//            if (verbose) {
//                System.out.println("Optimising indel parameters for distance-based MIP...");
//            }
//            double[] optimalParams = IndelPeeler.optimiseMuLambda(MIN_MU_LAMBDA_VALUE, MAX_MU_LAMBDA_VALUE, substModelName,
//                    tree, aln);
//
//            PIPSubstModel gapModel = createGapSubstModel(optimalParams[0], optimalParams[1]);
//            if (GRASP.VERBOSE) {
//                System.out.println("Computing column priors under different indel rate categories...");
//                for (int i = 0; i < rates.length; i++) {
//                    System.out.println("Rate category " + i + ": " + rates[i]);
//                }
//            }
//
//
//            Set[] nonGappedLeaveSets = new Set[aln.getWidth()];
//            Set[] ancestorsToRootFromMRCA = new Set[aln.getWidth()];
//            Map<String, Integer> alnMap = aln.getMap();
//            for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
//                Set<Integer> S = IdxTree.findNonGappedLeaves(tree, aln, colIdx, alnMap);
//                nonGappedLeaveSets[colIdx] = S;
//                int mrca = IdxTree.findMRCA(tree, S);
//                Set<Integer> A = IdxTree.getAllAncestorsToRoot(mrca, tree);
//                ancestorsToRootFromMRCA[colIdx] = A;
//            }
//            double[][] columnPriors = IndelPeeler.computeColumnPriors(tree, gapModel, rates, GRASP.NTHREADS,
//                    aln.getWidth(), aln, nonGappedLeaveSets, ancestorsToRootFromMRCA, alnMap);
////
//            if (GRASP.VERBOSE) {
//                System.out.println("Computing prefix sums for indel segment assignment...");
//            }
//            double[][] prefix_sums = IndelSegmentation.computePrefixSums(columnPriors);
//
//            if (GRASP.VERBOSE) {
//                System.out.println("Assigning optimal indel rate segments...");
//            }
//
//            int[][] segments = IndelSegmentation.assignSegments(columnPriors.length, ratePriors,
//                    prefix_sums);
//
//            columnRateCategories = IndelSegmentation.expandSegmentOrder(segments);
//
//        }
//
//        for (int rateIdx = 0; rateIdx < rates.length; rateIdx++) {
//            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
//                // adjust each length by the assigned rate category
//                double adjustedDist = rates[rateIdx] * tree.getDistance(bpidx);
//                rateAdjustedDists[rateIdx][bpidx] = adjustedDist;
//            }
//        }
//
//        calcLogDistPenalties(columnRateCategories, rates, rateAdjustedDists, treeNeighbourAlphaPen);
//
//    }
//
//    /**
//     * Create a latent states belonging to a Gaussian mixture model for the number of null starts in each
//     * sequence. This is used to estimate the indel rate for each sequence and assign a penalty
//     * to each sequence based on the number of gap openings.
//     */
//    void calcSeqRates() {
//        Object[] entryObjects = new Object[aln.getHeight()];
//        String[] entryStrings = new String[aln.getHeight()];
//        Set<Object> entrySet = new HashSet<>();
//        Double[] entryValues = new Double[aln.getHeight()];
//        EnumSeq[] seqs = aln.getArray();
//        for (int i = 0; i < aln.getHeight(); i++) {
//            int bpidx = tree.getIndex(seqs[i].getName());
//            if (bpidx < 0) {
//                System.err.println("no node found with name : " + seqs[i].getName());
//            } else {
//                entryStrings[i] = seqs[i].getName();
//                entryObjects[i] = entryStrings[i];
//                entrySet.add(tree.getLabel(bpidx));
//                // train on the number of gap openings
//                entryValues[i] = (double) seqs[i].getNNullStarts();
//            }
//        }
//        int numLatentStates = 3;
//        Object[] stateLabels = new Object[numLatentStates];
//        for (int i = 0; i < stateLabels.length; i++) {
//            stateLabels[i] = (char) ('A' + i);
//        }
//        SubstModel model = new JC(1.0, stateLabels);
//        TreeInstance ti = tree.getInstance(entryObjects, entryValues);
//
//        PhyloBN pbn = PhyloBN.withGDTs(tree, model, 1, false, 42);
//        GDT gdt = pbn.getMasterGDT();
//        gdt.setTieVariances(GDT.VARIANCE_TIED_POOLED);
//        gdt.randomize(entryValues, 42);
//
//        pbn.trainEM(entryStrings, new Object[][]{entryValues}, 42);
//        System.out.println("Learned parameters specified as:");
//        System.out.println(pbn.getMasterJSON().toString());
//
//        List<Map.Entry<Object, GaussianDistrib>> stateDists = new ArrayList<>();
//        for (Object state : stateLabels) {
//            Object[] cond = new Object[]{state};
//            GaussianDistrib dist = (GaussianDistrib) gdt.getDistrib(cond);
//            stateDists.add(Map.entry(state, dist));
//        }
//
//        stateDists.sort((a, b) -> Double.compare(b.getValue().getMean(), a.getValue().getMean()));
//        Map<Object, Double> penaltyMap = new LinkedHashMap<>();
//        for (int i = 0; i < stateDists.size(); i++) {
//            double penalty = (1 + i);
//            penaltyMap.put(stateDists.get(i).getKey(), penalty);
//        }
//
//        MaxLhoodJoint mlj = new MaxLhoodJoint(pbn);
//        mlj.decorate(ti);
//        Object[][] save = new Object[tree.getSize()][entryObjects.length];
//        int bpcnt = 0;
//        for (int bpidx : tree) {
//            Object d = mlj.getDecoration(bpidx);
//            if (!entrySet.contains(tree.getLabel(bpidx))) {
//                if (d != null) {
//                    save[bpcnt][0] = (tree.isLeaf(bpidx) ? "" : "N") + tree.getLabel(bpidx);
//                    save[bpcnt][1] = d;
//                    bpcnt += 1;
//                }
//            } else {
//                double bestLogProb = Double.NEGATIVE_INFINITY;
//                int bestIndex = -1;
//                for (int i = 0; i < stateDists.size(); i++) {
//                    GaussianDistrib stateDist = stateDists.get(i).getValue();
//                    double logProb = Math.log(stateDist.get(d));
//                    if (logProb > bestLogProb) {
//                        bestIndex = i;
//                        bestLogProb = logProb;
//                    }
//                }
//                Object bestState = stateDists.get(bestIndex).getKey();
//                save[bpcnt][0] = (tree.isLeaf(bpidx) ? "" : "N") + tree.getLabel(bpidx);
//                save[bpcnt][1] = bestState;
//                bpcnt += 1;
//            }
//        }
//
//        for (int colIdx = 0; colIdx < aln.getWidth(); colIdx++) {
//            for (int bpidx = 0; bpidx < tree.getSize(); bpidx++) {
//                if (tree.getParent(bpidx) == -1) {
//                    continue; // ignore root
//                }
//
//                double penalty = Math.log(1.0 + 1.0 / tree.getDistance(bpidx));
//                Object seqGapState = save[bpidx][1];
//                double gapOpeningPenalty = penaltyMap.get(seqGapState);
//                treeNeighbourAlphaPen[colIdx][bpidx] = penalty * gapOpeningPenalty;
//                String label = (tree.isLeaf(bpidx) ? "" : "N") + tree.getLabel(bpidx);
//
//            }
//        }
//    }

}
