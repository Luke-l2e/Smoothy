package org.metagene.genestrip.smoothy.goals;

import org.junit.Test;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import static org.junit.Assert.assertSame;

/**
 * Tests {@link KMerGenomePathCountsGoal#otherLeafOrSelf(SmallTaxIdNode)} on hand-built trees shaped like
 * the ones the finer tree's refinement leaves behind.
 */
public class OtherLeafTest {
    private static SmallTaxIdNode node(String taxId, Rank rank, SmallTaxIdNode... subNodes) {
        return new SmallTaxIdNode(taxId, taxId, rank, subNodes.length == 0 ? null : subNodes);
    }

    @Test
    public void unrefinedNodeIsItself() {
        SmallTaxIdNode taxon = node("1", Rank.SPECIES, node("2", Rank.STRAIN), node("3", Rank.STRAIN));
        assertSame(taxon, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
        SmallTaxIdNode leaf = node("4", Rank.STRAIN);
        assertSame(leaf, KMerGenomePathCountsGoal.otherLeafOrSelf(leaf));
    }

    @Test
    public void refinedNodeGivesItsOtherLeaf() {
        // taxon -> {x/OTHER -> {x, OTHER}, y}, as the refinement names it.
        SmallTaxIdNode other = node("0003", Rank.REFINED);
        SmallTaxIdNode xOther = node("0001", Rank.REFINED, node("2", Rank.STRAIN), other);
        SmallTaxIdNode taxon = node("1", Rank.SPECIES, xOther, node("3", Rank.STRAIN));
        assertSame(other, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
        assertSame(xOther, other.getParent());
    }

    @Test
    public void otherLeafDeepInTheDendrogramIsFound() {
        // taxon -> {x/y -> {x, y}, z/.../OTHER -> {z, w/OTHER -> {w, OTHER}}}
        SmallTaxIdNode other = node("0004", Rank.REFINED);
        SmallTaxIdNode taxon = node("1", Rank.GENUS,
                node("0001", Rank.REFINED, node("2", Rank.SPECIES), node("3", Rank.SPECIES)),
                node("0002", Rank.REFINED, node("4", Rank.SPECIES),
                        node("0003", Rank.REFINED, node("5", Rank.SPECIES), other)));
        assertSame(other, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
    }

    @Test
    public void otherLeafOfAChildIsNotTheNodes() {
        // The dendrogram of taxon has no OTHER; its child x was refined in turn and has one. That one is
        // x's, not taxon's.
        SmallTaxIdNode x = node("2", Rank.SPECIES,
                node("0002", Rank.REFINED, node("5", Rank.STRAIN), node("0003", Rank.REFINED)), node("6", Rank.STRAIN));
        SmallTaxIdNode taxon = node("1", Rank.GENUS,
                node("0001", Rank.REFINED, x, node("3", Rank.SPECIES)), node("4", Rank.SPECIES));
        assertSame(taxon, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
    }
}
