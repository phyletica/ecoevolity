# Extend RJ SPR move to weight reattachment based on distance

Challenges:

-   Polytomies create inherent asymmetry in weighted attachment points

    -   If pruned node came from big poly and gets attached to a bifurcating
        part of tree, the total weight (denominator) of reverse move can be
        much larger

    -   So, we need to account for this

-   Grouping nodes with their rootward branch doesn't work well
    -   No matter how you measure discrete distance, there will always be
        different weights for some nodes and their branch, so we can't just do
        a 50/50 draw to decide to attach to node or branch
    -   We could decide branch/node *before* we choose target (based on number
        of node vs branch attachment points, which should be easily calculable)
        and then only deal with branches or nodes when doing the weighted draw

# Update simulator tools to simulate DNA
