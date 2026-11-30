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

    /**
     * A node without refined children has no OTHER leaf, so it is its own answer - with real children
     * and as a leaf without any.
     * <pre>
     * 1 (SPECIES)        <- expected for 1
     * ├── 2 (STRAIN)
     * └── 3 (STRAIN)
     *
     * 4 (STRAIN, leaf)   <- expected for 4
     * </pre>
     */
    @Test
    public void unrefinedNodeIsItself() {
        SmallTaxIdNode taxon = node("1", Rank.SPECIES, node("2", Rank.STRAIN), node("3", Rank.STRAIN));
        assertSame(taxon, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
        SmallTaxIdNode leaf = node("4", Rank.STRAIN);
        assertSame(leaf, KMerGenomePathCountsGoal.otherLeafOrSelf(leaf));
    }

    /**
     * The common case: a species refined with OTHER clustered next to one of its children. Also checks
     * that the OTHER leaf's parent is the cluster above it, so its path runs through that cluster.
     * <pre>
     * 1 (SPECIES)
     * ├── 0001 x/OTHER (REFINED)
     * │   ├── 2 (STRAIN)
     * │   └── 0003 OTHER (REFINED)   <- expected
     * └── 3 (STRAIN)
     * </pre>
     */
    @Test
    public void refinedNodeGivesItsOtherLeaf() {
        SmallTaxIdNode other = node("0003", Rank.REFINED);
        SmallTaxIdNode xOther = node("0001", Rank.REFINED, node("2", Rank.STRAIN), other);
        SmallTaxIdNode taxon = node("1", Rank.SPECIES, xOther, node("3", Rank.STRAIN));
        assertSame(other, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
        assertSame(xOther, other.getParent());
    }

    /**
     * The OTHER leaf several clusters down, behind a cluster without OTHER that the search has to leave
     * and go on past.
     * <pre>
     * 1 (GENUS)
     * ├── 0001 x/y (REFINED)               no OTHER below
     * │   ├── 2 (SPECIES)
     * │   └── 3 (SPECIES)
     * └── 0002 z/.../OTHER (REFINED)
     *     ├── 4 (SPECIES)
     *     └── 0003 w/OTHER (REFINED)
     *         ├── 5 (SPECIES)
     *         └── 0004 OTHER (REFINED)     <- expected
     * </pre>
     */
    @Test
    public void otherLeafDeepInTheDendrogramIsFound() {
        SmallTaxIdNode other = node("0004", Rank.REFINED);
        SmallTaxIdNode taxon = node("1", Rank.GENUS,
                node("0001", Rank.REFINED, node("2", Rank.SPECIES), node("3", Rank.SPECIES)),
                node("0002", Rank.REFINED, node("4", Rank.SPECIES),
                        node("0003", Rank.REFINED, node("5", Rank.SPECIES), other)));
        assertSame(other, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
    }

    /**
     * The dendrogram of the genus has no OTHER; its child x was refined in turn and has one. That one is
     * x's, not the genus's, so the search stops at x and the genus is its own answer.
     * <pre>
     * 1 (GENUS)                            <- expected
     * ├── 0001 (REFINED)
     * │   ├── 2 = x (SPECIES)              a real child: not searched
     * │   │   ├── 0002 (REFINED)
     * │   │   │   ├── 5 (STRAIN)
     * │   │   │   └── 0003 OTHER (REFINED) x's OTHER leaf
     * │   │   └── 6 (STRAIN)
     * │   └── 3 (SPECIES)
     * └── 4 (SPECIES)
     * </pre>
     */
    @Test
    public void otherLeafOfAChildIsNotTheNodes() {
        SmallTaxIdNode x = node("2", Rank.SPECIES,
                node("0002", Rank.REFINED, node("5", Rank.STRAIN), node("0003", Rank.REFINED)), node("6", Rank.STRAIN));
        SmallTaxIdNode taxon = node("1", Rank.GENUS,
                node("0001", Rank.REFINED, x, node("3", Rank.SPECIES)), node("4", Rank.SPECIES));
        assertSame(taxon, KMerGenomePathCountsGoal.otherLeafOrSelf(taxon));
    }
}
