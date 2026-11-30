package org.metagene.genestrip.smoothy.goals;

import org.junit.Test;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

/**
 * Tests {@link TopicModelGoal#isGated(SmallTaxTree.SmallTaxIdNode, Rank)} on hand-built trees shaped like
 * the ones the finer tree's refinement leaves behind.
 */
public class TopicModelGoalTest {
    private static SmallTaxTree.SmallTaxIdNode node(String taxId, Rank rank, SmallTaxTree.SmallTaxIdNode... subNodes) {
        return new SmallTaxTree.SmallTaxIdNode(taxId, taxId, rank, subNodes.length == 0 ? null : subNodes);
    }

    /**
     * A refined node is judged by the taxon above it, not by its own rank, which sits below every
     * taxonomic one. The tree, as the refinement names it:
     * <pre>
     * viruses (acellular root)
     * └─ genus (GENUS)
     *    └─ genome1/.../genome2 (REFINED)
     *       ├─ genome1/genome2 (REFINED)
     *       │  ├─ genome1 (GENOME)
     *       │  └─ genome2 (GENOME)
     *       └─ other (REFINED)
     * </pre>
     * The refined nodes sit at the genus's depth: inside a genus gate, outside a species gate. Without a
     * gate every node is inside it, and a gate rank nothing compares to admits no node.
     */
    @Test
    public void refinedNodeIsJudgedByTheTaxonAboveIt() {
        SmallTaxTree.SmallTaxIdNode genome1 = node("genome1", Rank.GENOME);
        SmallTaxTree.SmallTaxIdNode genome2 = node("genome2", Rank.GENOME);
        SmallTaxTree.SmallTaxIdNode refinedGenome1Genome2 = node("genome1/genome2", Rank.REFINED, genome1, genome2);
        SmallTaxTree.SmallTaxIdNode other = node("other", Rank.REFINED);
        SmallTaxTree.SmallTaxIdNode refined = node("genome1/.../genome2", Rank.REFINED, refinedGenome1Genome2, other);
        SmallTaxTree.SmallTaxIdNode genus = node("genus", Rank.GENUS, refined);
        SmallTaxTree.SmallTaxIdNode root = node("viruses", Rank.ACELLULAR_ROOT, genus);

        assertTrue(TopicModelGoal.isGated(genome1, Rank.SPECIES));

        assertTrue(TopicModelGoal.isGated(refinedGenome1Genome2, Rank.GENUS));
        assertFalse(TopicModelGoal.isGated(refinedGenome1Genome2, Rank.SPECIES));

        assertTrue(TopicModelGoal.isGated(refined, Rank.GENUS));
        assertFalse(TopicModelGoal.isGated(refined, Rank.SPECIES));

        assertTrue(TopicModelGoal.isGated(other, Rank.GENUS));
        assertFalse(TopicModelGoal.isGated(other, Rank.SPECIES));

        // Edge cases
        assertTrue(TopicModelGoal.isGated(other, null)); // gate rank null --> true
        assertFalse(TopicModelGoal.isGated(root, Rank.NO_RANK)); // gate rank not comparable --> false
    }
}