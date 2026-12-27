<div align="center">

# GRASP — Command-Line Interface

`version 27-Dec-2026`

</div>

---

## Table of Contents

- [What can GRASP do?](#what-can-grasp-do)
- [Quick Setup — Download & Run](#quick-setup--download--run)
- [Building from Source — Maven](#building-from-source--maven)
- [Building from Source — IntelliJ](#building-from-source--intellij)
- [Running GRASP](#running-grasp)
- [MIP Indel Inference](#mip-indel-inference)
- [Important Command-Line Options](#important-command-line-options)
- [Full CLI Reference](#full-cli-reference)
- [Developing in IntelliJ](#developing-in-intellij-no-jar-build)

---

## What can GRASP do?

GRASP accepts an alignment (**FASTA** or **Clustal**) and a phylogenetic tree (**Newick**) with matching labels, and infers ancestor sequences by joint or marginal maximum-likelihood reconstruction. Along the way it also infers insertion/deletion (indel) events, represented internally as **partial-order graphs (POGs)**, and identifies the single most-supported path through each ancestor's graph.

It can save:
- All ancestor sequences (joint reconstruction), or one sequence with character-state distributions (marginal reconstruction)
- Partial-order graphs as JSON or DOT (viewable in GraphViz)
- The tree, re-saved with assigned ancestor labels

> **Note:** GRASP was built primarily for protein sequences. The CLI also supports DNA models, but DNA-specific functionality (codon-centric analysis, custom background stats, etc.) hasn't been extensively tested or developed yet.

### Main indel inference methods in GRASP

| Approach | Behavior |
|---|---|
| **Bi-directional edge (BE)** — *default* | Efficient; can represent ambiguous indel histories in a single POG |
| **Mixed Integer Programming (MIP)** | More conservative and computationally heavier, but guarantees a globally optimal solution across all sites simultaneously |

On top of BE and MIP, indels can also be coded as **Position Specific (PS)** or **Simple Indel Coding (SIC)**, and inferred by **Parsimony (P)** or **Maximum Likelihood (ML)** — six combined methods in total, plus the two MIP solvers, **SCIP** and **Gurobi** (both reach the same optimum; Gurobi is substantially faster, but its free academic licence is for non-commercial use only — see [MIP Indel Inference](#mip-indel-inference)).

> Under 1,000 sequences usually finishes in under 10 minutes. Up to ~10,000 sequences is doable on a server (a "gappy" alignment slows things down). A clean alignment can run on a modern laptop with 16GB RAM in under a day.

---

## Quick Setup — Download & Run

1. **Install Java 17+.** Any OS works — macOS, Windows, Linux.
2. **Download the jar** from the [bnkit releases page](https://github.com/bodenlab/bnkit/releases).
3. **Sanity-check it:**

   ```console
   java -jar bnkit.jar -h
   ```

   You should see the full help text print to the console.

---

## Building from Source — Maven

1. Clone [bnkit](https://github.com/bodenlab/bnkit) in full. Needs **JDK 17+**. (JUnit 6 is only needed if you're a developer running the test suite.)
2. Confirm Maven is installed:

   ```console
   mvn -h
   ```

   If that fails, install it from [maven.apache.org](https://maven.apache.org/download.cgi), or via a package manager (`apt` on Ubuntu/Debian, `brew` on macOS).

3. From the repo root, build the jar:

   ```console
   mvn package -f poms/pom.xml -DskipTests
   ```

   `-DskipTests` skips the test suite which is fine unless you're developing. The jar is placed in `target/GRASP-<version>.jar`.

---

## Building from Source — IntelliJ

1. **File → New → Project From Version Control**
2. URL: `http://github.com/bodenlab/bnkit`
3. Choose a save directory
4. **File → Project Structure → Artifacts** → click `+` → *Jar → From modules with dependencies*
5. Select module `asr`, main class `asr.GRASP` → **OK** → **Apply**
6. **Build → Build Artifacts → `bnkit:jar` → Build**
7. Output lands in `out/artifacts/bnkit_jar`

---

## Running GRASP

1. **Get the jar** — build it or download it (above). You can also run it directly:

   ```console
   java -jar ~/Downloads/grasp.jar
   ```

2. **Wrap it in a launcher script** called `grasp`:

   ```bash
   #!/bin/sh
   java -jar -Xmx16g </path/to/grasp.jar> $@
   ```

   > 💡 **Memory tip:** `-Xmx` sets the max memory heap. For large and/or gappy alignments budget more — **60GB** (`-Xmx60000m`) is a reasonable recommendation.

3. **Make it executable:**

   ```console
   chmod 755 grasp
   ```

4. **Put it on your PATH:**

   ```console
   mv grasp /usr/local/bin
   ```

5. **Confirm it works:**

   ```console
   grasp -h
   ```

### Example invocation

```console
grasp --aln 500_2112_dhad_18032019.aln \
      --nwk r_500_2112_dhad_18032019.nwk \
      --output-folder recon_0500 \
      --verbose --threads 5
```

---

## MIP Indel Inference

By default GRASP uses **bi-directional edge parsimony (BEP)** — fast and accurate on large datasets, but the paths through ancestral sequences are not guaranteed to be optimal. **MIP** considers every site and branchpoint under one objective function to guarantee a globally optimal solution.

Select it with `--indel-method MIP`, and choose the solver with `--mip-solver`:

| Solver | Type | Notes |
|---|---|---|
| **SCIP** *(default)* | Open-source, bundled | `--mip-solver SCIP` — no extra install needed. Always runs on a single thread, whatever `--threads` is set to |
| **Gurobi** | Commercial | `--mip-solver Gurobi` — substantially faster, handles very large datasets. Needs a Gurobi licence: free [academic licences](https://www.gurobi.com/academics) are for non-commercial use (see below). Install per [Gurobi's setup guide](https://support.gurobi.com/hc/en-us/articles/14799677517585-Getting-Started-with-Gurobi-Optimizer); GRASP auto-detects it |

**Choosing a solver.** Both solvers solve exactly the same model and reach the same optimal objective value, so the choice is about speed and licensing, not the quality of the answer. (If several ancestral histories tie for the optimum, the two solvers may return different ones with the same score.)

- **Gurobi** is much faster on large problems. Its free academic licences are meant for non-commercial use — teaching, coursework and academic research — and are available to students, staff and faculty of accredited institutions, as set out on [Gurobi's academic page](https://www.gurobi.com/academics). 
- **SCIP** is open source and bundled with GRASP (i.e. no separate installation step), so it needs no licence from a third party and has no such restriction. However, it is slower and does not support multi-threading.

```console
grasp --aln family.aln --nwk family.nwk --indel-method MIP --mip-solver Gurobi --threads 8
```

### What the MIP optimises

For every ancestor and every alignment site, the model decides whether the site holds a residue or a gap. It minimises the sum of three costs over the whole tree at once:

| Cost | What it penalises |
|---|---|
| **Difference** | Each site where an ancestor and a neighbouring node (parent or child) disagree. Runs of sites that always occur together are treated as one block and weighted by its length. Each difference costs 0.2 |
| **Gap opening** | Each place where a gap starts or ends along a branch. The cost is `log(1 + 1/t)` for branch length `t` (floored at 1e-6), divided by the median of this value over all branches, so a branch of typical length costs 1 |
| **Edge support** | Using an edge between two sites that the extant sequences make unlikely. Edge costs are `-log p`, where `p` comes from a distance-weighted vote of all extant sequences (near relatives count for more). The two kernel parameters, `tau` (how fast votes fade with distance in tree hops) and `alpha` (a pseudo-count), are fitted to the data by hiding each leaf in turn and predicting its edges from the others. With fewer than 4 sequences fixed defaults are used (`tau = 1`, `alpha = 0.05`). Each edge is charged how much worse it is than the best edge leaving the same site |

Residues follow a **single-insertion** rule: each column's residue is inserted once, on the branch above the most recent common ancestor of the sequences that have it. Nodes outside that subtree cannot hold the residue, and inside it a residue can be lost but never regained. Columns that are all gaps are ignored.

The 0.2 difference weight and the edge-support weight (1.0) are fixed in the code.

### Time limit and output

- `--solver-time-limit <minutes>` (default 720). When the limit is reached, the best solution found so far is used.
- **Fallback to BEP.** If the solver finds no solution (the time limit runs out before a feasible solution is found, or the model is infeasible), GRASP prints `Defaulting to bi-directional edge parsimony for indel inference` and carries on with BEP instead.
- With `--verbose`, GRASP prints the fitted kernel parameters and, after solving, the value of each of the three costs next to the solver's objective.

---

## Important Command-Line Options

**Site-specific evolutionary rates** — `--rates-file <filename>`
Improves accuracy on diverse families using per-site rates (e.g. from IQ-TREE2). Tab-separated:

```
# Columns are tab-separated with following meaning:
#   Site:   Alignment site ID
#   Rate:   Site rate estimated by maximum likelihood
Site    Rate
1       2.51550
2       12.89129
3       34.31350
4       2.44313
```

**Indel inference method** — `--indel-method <methodname>`
Default `BEP`. See the [method table](#indel-methods) below.

**MIP solver** — `--mip-solver <SCIP|Gurobi>`
Only used with `--indel-method MIP`. Default `SCIP`. See [MIP Indel Inference](#mip-indel-inference).

**Substitution model** — `--substitution-model <modelname>`
Default `JTT`. `Dayhoff`, `LG`, `WAG`, `QPFAM` also available for protein; `JC` and `Yang` for DNA.

**Empirical base frequencies** — `--empirical-freqs <filename>`
TSV of stationary character frequencies:

```
Character Proportion
A 0.25
C 0.25
T 0.25
G 0.25
```

**Threads** — `--threads <number>`
Default `4`. More threads only help up to a point.

---

## Full CLI Reference

### Required

| Flag | Description |
|---|---|
| `-a, --aln <file>` | Multiple-sequence alignment, FASTA or CLUSTAL format |
| `-n, --nwk <file>` | Phylogenetic tree, Newick format, with labels matching the alignment |

### Common optional flags

| Flag | Description |
|---|---|
| `-o, --output-folder` | Where output files are written (default: cwd, or input folder if set) |
| `-i, --input-folder` | Skip indel inference; load a prior reconstruction |
| `-pre, --prefix` | Stub prepended to result filenames (default: alignment file's prefix) |
| `-sa, --save-as` | Which output formats to generate (see [table](#output-formats)) |
| `--save-all` | Generate `FASTA`, `CLUSTAL`, `TREE`, `DISTRIB`, `ASR` and `DOT`. `TREES` and the POAG output (`--save-poag`) are only saved when requested |
| `-rf, --rates-file` | Position-specific substitution rates (recommended for diverse/distant trees) |
| `-ef, --empirical-freqs` | Stationary character frequencies for the substitution model |
| `-j` / `-m <branchpoint-id>` | Joint reconstruction (default) or marginal at a specific branchpoint (`3` or `N3`) |
| `-s, --substitution-model` | Substitution model (default `JTT`) |
| `-t, --threads <number>` | Number of threads (default 4, must be positive) |
| `--onlyindel` | Skip character-state inference; infer indels only and save the indel solution as FASTA. Overrides `-j` / `-m`, whatever their order on the command line |
| `--include-extants` | Also write the extant sequences to the FASTA output (gapped, or ungapped with `--nogap`). Not available with `--input-folder`, which does not load the alignment |
| `--nogap` | Exclude the gap character from FASTA output |
| `--nonibble` | Keep POG indices that can't form a start-to-end path (don't trim them) |
| `--orphans` | Keep orphaned indel trees (don't remove them) |
| `--exclude-noedge` | Remove "non-existing edge" as a parsimony option in BEP |
| `--mip-solver <SCIP\|Gurobi>` | Solver used by `--indel-method MIP` (default `SCIP`) |
| `--solver-time-limit <minutes>` | Maximum time the MIP solver may run (default 720). The best solution found is used; if none was found, GRASP falls back to BEP |
| `--gamma-cat <number>` | Number of discrete gamma categories for indel rates (default 20) |
| `--random-rates`, `--simple-rates`, `--seq-rates`, `--col-rates` | Experimental indel-rate options (in development) |
| `--supported-path` | `DIJKSTRA` (default) or `ASTAR` |
| `--save-tree` | Skip inference; re-save the tree with GRASP's depth-first ancestor labels (starting `N0`) |
| `--save-poag [branchpoint-id]` | Skip inference; save the input alignment as a POAG under a given ancestor (default `N0`) |
| `--seed` | Random seed |
| `--verbose` / `--time` | Print progress (for MIP: kernel parameters and cost breakdown) / print total runtime |
| `-h, --help` | Print help |

### Command-line behaviour

- Short options use one dash (`-a`) and long options two (`--aln`). Option names, and values such as method, solver, model and format names, are not case-sensitive.
- An option that needs a value but is last on the line, or is followed by another option, is an error. So are numbers that are not numbers, or not positive (threads, time limit, gamma categories).
- A word that is not an option and not the value of one is an error, rather than being silently ignored.
- `--save-as` takes one or more formats and needs at least one.
- `-h` / `--help` always prints the full help, whatever else is on the line. Other errors print the message and point to `--help`.
- The alignment, tree and input folder are checked to exist before anything is loaded.

### Indel methods

| Method | What it is |
|---|---|
| `BEP` *(default)* | Bi-directional edge, maximum parsimony |
| `BEML` | Bi-directional edge, maximum likelihood (uniform / JC-like model) |
| `SICP` | Simple indel-coding, maximum parsimony (Simmons & Ochoterena) |
| `SICML` | Simple indel-coding, maximum likelihood (uniform model) |
| `PSP` | Position-specific, maximum parsimony |
| `PSML` | Position-specific, maximum likelihood (uniform model) |
| `MIP` | Globally optimal parsimony-based indel history, using an edge-support-weighted objective (see [MIP Indel Inference](#mip-indel-inference)). Choose the solver with `--mip-solver` (`SCIP` default, or `Gurobi`, which needs a local install) |

Method names are matched exactly (ignoring case).

### Substitution models

| Model | Type | Notes |
|---|---|---|
| `JTT` | Protein | Jones–Taylor–Thornton — default |
| `Dayhoff` | Protein | Dayhoff–Schwartz–Orcutt |
| `LG` | Protein | Le–Gasquel |
| `WAG` | Protein | Whelan–Goldman |
| `QPFAM` | Protein | Q.PFAM |
| `JC` | DNA | Jukes–Cantor |
| `Yang` | DNA | Yang's general reversible process model |

### Output formats

| Format | Contains |
|---|---|
| `FASTA` | Most-preferred-path sequences per ancestor, gapped or not; with `--include-extants` the extant sequences follow |
| `CLUSTAL` | Most-preferred-path sequences per ancestor, gapped |
| `TREE` | Phylogenetic tree with ancestor nodes labelled |
| `DISTRIB` | Per-position character distributions (marginal reconstruction only), indexed by POG |
| `ASR` | Full reconstruction as JSON — POGs of ancestors + extants, and tree (`ASR.json`) |
| `DOT` | Ancestor partial-order graphs in DOT format (view with GraphViz) |
| `TREES` | Position-specific trees with ancestor states labelled (not available for marginal reconstruction) |

The POAG (partial-order alignment graph of the input alignment) is written by `--save-poag`, not by `--save-as`.

`--save-as DISTRIB` needs marginal reconstruction (`-m`); in joint mode it is skipped with a warning.

### Full usage synopsis

```text
Usage: asr.GRASP
        [-a | --aln <filename>]
        [-n | --nwk <filename>]
        {-o | --output-folder <foldername>}
        {-i | --input-folder <foldername>}
        {-pre | --prefix <stub>}
        {-rf | --rates-file <filename>}
        {-ef | --empirical-freqs <filename>}
        {-s | --substitution-model <JTT(default)|Dayhoff|LG|WAG|QPFAM|JC|Yang>}
        {-t | --threads <number>}
        {-j | --joint (default)}
        {-m | --marginal <branchpoint-id>}
        {--indel-method <methodname>}   (BEP default, BEML, SICP, SICML, PSP, PSML, MIP)
        {--supported-path <methodname>} (DIJKSTRA default, ASTAR)
        {--mip-solver <SCIP (default)|Gurobi>}
        {--solver-time-limit <minutes>} (default 720)
        {--gamma-cat <number>} (default 20)
        {--nogap} {--include-extants} {--seed <seed>} {--nonibble} {--orphans} {--exclude-noedge}
        {--onlyindel}
        {--save-as <list-of-formats>}   (FASTA CLUSTAL TREE DISTRIB ASR DOT TREES)
        {--save-all}
        {--save-tree}
        {--save-poag {<branchpoint-id>}}
        {--time} {--verbose} {--help}
```

---

## Developing in IntelliJ

It can be useful to run GRASP from within IntelliJ IDEA without having to build a
jar file. This is especially useful for debugging and development. The following steps will help you set up GRASP in IntelliJ:

1. **File → New → Project From Version Control** — URL: `http://github.com/bodenlab/bnkit`
2. **Run → Edit Configurations → `+` → Application** — name it (e.g. *GRASP*), set main class to `asr.GRASP`
3. **Run it** — green arrow, `Ctrl-R`, or Run → Run GRASP
4. **Fix the SDK if needed** — requires Java 17+ in project settings
5. **Add CLI arguments** — Run → Edit Configurations → "Program arguments" textbox

---
