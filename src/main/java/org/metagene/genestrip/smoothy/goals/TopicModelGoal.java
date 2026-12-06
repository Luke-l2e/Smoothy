package org.metagene.genestrip.smoothy.goals;

import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.smoothy.SmoothyConfigKey;
import org.metagene.genestrip.smoothy.SmoothyProject;
import org.metagene.genestrip.smoothy.model.*;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import java.util.*;

/**
 * Fits the {@link TopicModel} to every sample of the project, giving per sample the share of its k-mers
 * and the relative abundance of each topic (Sections 3.1 to 3.6 of the smoothy paper).
 * <p>
 * The two inputs are the per-genome path counts, supplied by {@link LoadKMerGenomePathCountsGoal} so
 * that they are counted once per database and not once per run, and the per-node k-mer counts
 * c<sub>n</sub> the match result reports for each sample - {@link CountsPerTaxid#getKMers()}, the k-mers
 * and not the reads, for the reasons Section 3.1 gives. Both have to come from the same database: the
 * paths are read off its tree, and its nodes are what the counts of either side refer to. The goal is
 * therefore registered once for Genestrip's database and once for the FT database, each with the match
 * result and the path counts of its own database.
 * <p>
 * The result maps each sample key, as the match result has it, to the fitted model.
 *
 * @param <P> the project type
 */
public class TopicModelGoal<P extends SmoothyProject> extends ObjectGoal<Map<String, TopicModelResult>, P> {
    private final ObjectGoal<Map<String, long[]>, P> pathCountsGoal;
    private final ObjectGoal<Map<String, MatchingResult>, P> matchResGoal;
    private final ObjectGoal<Database, P> dbGoal;

    /**
     * Creates the goal.
     *
     * @param project        the project this goal belongs to
     * @param key            the key identifying this goal
     * @param pathCountsGoal the goal supplying the per-genome path counts of the database
     * @param matchResGoal   the goal supplying the match result per sample, against the same database
     * @param dbGoal         the goal supplying that database, whose tree gives the genomes' paths
     * @param deps           any further goals this goal depends on
     */
    @SafeVarargs
    public TopicModelGoal(P project, GoalKey key, ObjectGoal<Map<String, long[]>, P> pathCountsGoal,
                          ObjectGoal<Map<String, MatchingResult>, P> matchResGoal, ObjectGoal<Database, P> dbGoal,
                          Goal<P>... deps) {
        super(project, key, Goal.append(deps, pathCountsGoal, matchResGoal, dbGoal));
        this.pathCountsGoal = pathCountsGoal;
        this.matchResGoal = matchResGoal;
        this.dbGoal = dbGoal;
    }

    @Override
    protected void doMakeThis() {
        Map<String, long[]> pathCounts = pathCountsGoal.get();
        SmallTaxTree dbTaxTree = dbGoal.get().getTaxTree();
        ConsistencyWeight consistencyWeight = new ConsistencyWeight(
                doubleConfigValue(SmoothyConfigKey.CONSISTENCY_SEVERITY),
                doubleConfigValue(SmoothyConfigKey.CONSISTENCY_REACH_THRESHOLD),
                doubleConfigValue(SmoothyConfigKey.CONSISTENCY_MEMBER_FLOOR));
        Rank gateRank = (Rank) configValue(SmoothyConfigKey.CONSISTENCY_RANK);
        TopicModel model = new TopicModel(genomePaths(dbTaxTree, pathCounts), pathCounts,
                longConfigValue(SmoothyConfigKey.TOPIC_THRESHOLD), doubleConfigValue(SmoothyConfigKey.BACKGROUND_SHARE),
                intConfigValue(SmoothyConfigKey.MAX_ITERATIONS), doubleConfigValue(SmoothyConfigKey.CONVERGENCE_TOLERANCE),
                consistencyWeight);

        Map<String, TopicModelResult> results = new LinkedHashMap<>(); // In the order of the samples.
        for (Map.Entry<String, MatchingResult> sample : matchResGoal.get().entrySet()) {
            TopicModelResult result = model.fit(nodeCounts(sample.getValue()), consistencyWeight.isActive()
                    ? nodeConsistency(sample.getValue(), dbTaxTree, gateRank) : Collections.emptyMap());
            report(sample.getKey(), result);
            results.put(sample.getKey(), result);
        }
        set(results);
    }

    /**
     * Reads each genome's path to the root off the database's tree, as tax ids from the node the genome
     * sits at up: its own node if the database stored it, else the taxon or ancestor it was filed at.
     *
     * @param dbTaxTree  the tax tree of the database the counts were measured on
     * @param pathCounts the per-genome path counts, keyed as {@link KMerGenomePathCountsGoal} keys them
     * @return per genome, under its key in {@code pathCounts}, the tax ids from the node its path starts
     * at (index 0) up to the root (last index)
     * @throws IllegalStateException if a genome is not in the tree or its path does not match its counts,
     *                               i.e. counts and tree belong to different databases
     */
    protected static Map<String, String[]> genomePaths(SmallTaxTree dbTaxTree, Map<String, long[]> pathCounts) {
        Map<String, String[]> paths = new HashMap<>();
        for (Map.Entry<String, long[]> genomeCounts : pathCounts.entrySet()) { // genome h -> κ_h along path(h)
            String genome = genomeCounts.getKey();
            // A stored genome's own node, or the node an unstored one sits at.
            SmallTaxIdNode pathStart = dbTaxTree.getNodeByTaxId(KMerGenomePathCountsGoal.nodeOf(genome));
            if (pathStart == null) {
                throw new IllegalStateException("Genome " + genome + " of the path counts is not in the database's tree.");
            }
            String[] path = pathToRoot(pathStart);
            if (path.length != genomeCounts.getValue().length) {
                throw new IllegalStateException("The path of genome " + genome + " in the database's tree does not"
                        + " match its counts: " + path.length + " nodes for " + genomeCounts.getValue().length
                        + " counts.");
            }
            paths.put(genome, path);
        }
        return paths;
    }

    /**
     * Returns the tax ids from the given node up to the root, the node itself first.
     *
     * @param start the node the path starts at
     * @return the tax ids along the path, index 0 being {@code start} and the last the root
     */
    private static String[] pathToRoot(SmallTaxIdNode start) {
        List<String> path = new ArrayList<>();
        for (SmallTaxIdNode pathNode = start; pathNode != null; pathNode = pathNode.getParent()) {
            path.add(pathNode.getTaxId());
        }
        return path.toArray(new String[0]);
    }

    /**
     * Returns the sample's k-mer count per node, c<sub>n</sub> of the paper: the k-mer occurrences in the
     * sample's reads that the database stores at that very node, not accumulated over its subtree, and
     * whether or not their read was classified. A k-mer read five times counts five times, the same unit
     * as the path counts κ<sub>h</sub>.
     *
     * @param matchingResult the sample's match result
     * @return the k-mers reported per node tax id
     */
    protected static Map<String, Long> nodeCounts(MatchingResult matchingResult) {
        Map<String, Long> counts = new HashMap<>();
        for (Map.Entry<String, CountsPerTaxid> nodeStats : matchingResult.getTaxid2Stats().entrySet()) {
            // The entry without a tax id holds the totals over all nodes, not a node of its own.
            if (nodeStats.getKey() != null) {
                counts.put(nodeStats.getKey(), nodeStats.getValue().getKMers());
            }
        }
        return counts;
    }

    /**
     * Returns per node what the consistency weight of Equation (9) needs: the distinct k-mers the sample
     * shows there ({@link CountsPerTaxid#getUniqueKMers()}, counted exactly by Genestrip), the distinct
     * k-mers the database stores there ({@link CountsPerTaxid#getDbKMers()}) and whether the node is inside
     * the rank gate.
     *
     * @param matchingResult the sample's match result
     * @param dbTaxTree      the tax tree of the database the sample was matched against
     * @param gateRank       the rank ρ at and below which the weight is considered, or null for every node
     * @return the consistency data per node tax id
     */
    protected static Map<String, NodeConsistency> nodeConsistency(MatchingResult matchingResult,
                                                                  SmallTaxTree dbTaxTree, Rank gateRank) {
        Map<String, NodeConsistency> consistency = new HashMap<>();
        for (Map.Entry<String, CountsPerTaxid> nodeStats : matchingResult.getTaxid2Stats().entrySet()) {
            if (nodeStats.getKey() != null) {
                CountsPerTaxid stats = nodeStats.getValue();
                consistency.put(nodeStats.getKey(), new NodeConsistency(stats.getUniqueKMers(), stats.getDbKMers(),
                        isGated(dbTaxTree.getNodeByTaxId(nodeStats.getKey()), gateRank)));
            }
        }
        return consistency;
    }

    /**
     * Whether a node is at rank ρ or below. A node without a comparable rank of its own - "no rank",
     * "clade" - is below ρ if an ancestor is at or below it, as a strain without rank under a species
     * is. A {@link Rank#REFINED} node of the finer tree is treated alike and judged by the taxon above
     * it: its rank sits below every taxonomic one, although a cluster of a genus's children is at the
     * genus's depth, not below a species.
     *
     * @param node     the node, or null if the tree does not know it
     * @param gateRank ρ, or null for every node
     * @return whether the node is inside the rank gate
     */
    protected static boolean isGated(SmallTaxIdNode node, Rank gateRank) {
        if (gateRank == null) {
            return true;
        }
        for (SmallTaxIdNode pathNode = node; pathNode != null; pathNode = pathNode.getParent()) {
            Rank rank = pathNode.getRank();
            if (rank == gateRank) {
                return true;
            }
            if (rank != null) {
                // REFINED - nodes for ft are skipped because they can belong to almost any rank. That's why the next not-refined node above it has to be checked.
                if (rank == Rank.REFINED) {
                    continue;
                }
                if (rank.isBelow(gateRank)) {
                    return true;
                }
                if (rank.isAbove(gateRank)) {
                    return false;
                }
            }
        }
        return false;
    }

    private void report(String sample, TopicModelResult result) {
        if (getLogger().isInfoEnabled()) {
            long applied = result.getNodeWeights().stream().filter(NodeWeight::isApplied).count();
            if (!result.getNodeWeights().isEmpty()) {
                getLogger().info("Sample " + sample + ": consistency weight applied at " + applied + " of "
                        + result.getNodeWeights().size() + " gated nodes; " + result.getWeightedCount() + " of "
                        + result.getFittedCount() + " k-mers remain after weighting.");
            }
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Sample " + sample + ": " + result.getTopics().size() + " topics fitted to "
                    + result.getFittedCount() + " k-mers in " + result.getIterations() + " iterations.");
        }
        if (!result.isConverged() && getLogger().isWarnEnabled()) {
            getLogger().warn("Sample " + sample + ": the fit did not converge within "
                    + intConfigValue(SmoothyConfigKey.MAX_ITERATIONS) + " iterations, which near-identical topics"
                    + " cause. Its last estimate is used.");
        }
        if (!result.getUncoveredNodes().isEmpty() && getLogger().isWarnEnabled()) {
            getLogger().warn("Sample " + sample + ": no topic reaches the nodes " + result.getUncoveredNodes()
                    + ", so their counts are left out. Do the match result and the path counts belong to the same"
                    + " database?");
        }
        if (!result.getTopicsWithoutRow().isEmpty() && getLogger().isInfoEnabled()) {
            getLogger().info("Sample " + sample + ": " + result.getTopicsWithoutRow().size() + " admitted nodes are no"
                    + " topics, every genome beneath them having a topic of its own.");
        }
    }
}
