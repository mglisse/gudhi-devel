# Proving optimality of partial matchings

Write $a_i,b_j$ for the deletion costs and $c_{ij}$ for the real pair costs, all raised to the Wasserstein power $q$. A partial matching pays once for each real pair and once for each deleted point. The distance is the $q$-th root of the minimum total cost.

For any row and column prices satisfying

$$u_i\le a_i,\qquad v_j\le b_j,\qquad u_i+v_j\le c_{ij},$$

the sum $D=\sum_i u_i+\sum_j v_j$ is a lower bound. Indeed each matching pays at least the sum of the prices, and the difference is exactly the sum of the nonnegative slacks of its chosen pairs and deletions. The proofs below use this observation in different ways. They are derivations for this implementation, with no claim of novelty.

## Arbitrary exponents

The input coordinates, $1\le p\le\infty$ and $1\le q<\infty$ are binary64 values. The general solver preserves the distance enclosure. It may decline a request when its budget or numerical range is exhausted. For example, a very small distance raised to a high order can underflow even after rescaling. Only the matching is claimed optimal on success in strict mode. Neither root extraction nor the final distance is claimed correctly rounded.

### Powers and norms

For nonnegative $x$, a finite positive binary exponent $e$ has finitely many integer and fractional bits. Compute $x^{2^k}$ by successive squaring for $k\ge0$ and by successive square roots for $k<0$. Multiply the factors corresponding to set bits. In either direction of IEEE rounding, induction gives a one-sided bound because every operation on these nonnegative operands is monotone. Splitting the exponent into its integral and fractional bits is exact. The code only halves positive integers and doubles fractional remainders, subtracting one when appropriate.

Write $r=\max(|\Delta x|,|\Delta y|)$ and $s=\min(|\Delta x|,|\Delta y|)$. For $r>0$ the general finite norm is

$$r(1+(s/r)^p)^{1/p}.$$

First round **both** coordinate differences in the desired direction. The exact norm at this rounded input is a bound by monotonicity. Now hold these two rounded inputs fixed while evaluating the formula. This order of reasoning matters because $r$ also appears in the denominator. The base of the outer power is at least one, so rounding $1/p$ in the same direction is safe. For the final $q$-th root use the opposite direction for $1/q$ when the base is below one. When $p=q$, direct addition of the two powered differences avoids a root. Deletion of a bar of lifetime $h$ costs $(dh)^q$ with $d=2^{1/p}/2$.

The optimizer can use library powers on proposals. Every accepted result uses directed bounds, including the essential part, rooted interval, inverse scaling and relative tolerance check. An inexact power-of-two change of coordinates is rejected. Each metric instance belongs to one solve. There is no global parameter state.

### Economical tree pruning

For any valid $p$, $\|(x,y)\|_p^q\ge \max(|x|,|y|)^q$. Use the maximum of the two coordinate gaps to a box or a point. If that gap is $g=2^k t$ with $1\le t<2$, convexity for $q\ge1$ gives

$$g^q\ge 2^{kq}\left(t_0^q+q(t_0^q/t_0)(t-t_0)\right),$$

where $t_0=1+\lfloor 8(t-1)\rfloor/8$. The tangent is evaluated only to the right of $t_0$, so downward coefficient bounds suffice. The screen tabulates powers of two by repeated multiplication of lower bounds on $2^q$ or $(1/2)^q$. A zero entry is always safe. Simple exponents use direct expressions. This filter reduces the number of long chains of square roots. The certified tree still evaluates every potentially winning leaf cost with the requested ground norm and order.

### Common endpoints beyond the standard exponents

For $p=1$ the sorted padded assignment works for every order. At $q=1$ the alternating chains below work for every ground norm. In the exact increment comparison use $c=2d$ and enclose it between dyadic numbers when its exact value is unavailable. The comparison is monotone because $h+b\ge0$. If it is ambiguous even after comparing the integer coefficients, the general solver can take over.

For $q>1$, replace every squared difference in the ordered dual below by $|x-y|^q$ and each deletion by $(dx)^q$. Convexity still gives the Monge inequality by the same telescoping proof. Given $h\ge0$, the function

$$f(u)=|h-u|^q-(du)^q$$

decreases up to $u=h/(1-d^{q/(q-1)})$ and increases afterwards. Indeed, above $h$ the derivative has the sign of $(1-h/u)^{q-1}-d^q$. Bracket $1-d^{q/(q-1)}$ using directed powers with $q/(q-1)=1+1/(q-1)$. Compare the resulting interval times $u$ against $h$ without dividing by a possibly tiny number. Include both bracketing neighbors and all ambiguous positions in the minimum. If more than eight consecutive positions need checking, decline that certificate. A squared-cost problem supplies only the initial corridor. The final recurrence and the full dual use the actual exponents.

### Ties and strict comparisons

For general exponents an exchange arc has a lower bound given by the lower cost of the new decision minus the upper cost of the old one. Stable finite prices under downward relaxation certify that the true cycles are nonnegative. If relaxation fails to stabilize, compare entire paths. Represent each cost by an unordered pair of exact absolute coordinate differences, using half-lifetimes twice for deletion. Cancel equal terms before adding directed intervals. At order one, proportional vectors have proportional cost, so a group with zero signed vector sum cancels as well.

Two other checks can decide a difference narrower than the working precision.

* If the positive and negative lists admit a componentwise comparison, monotonicity gives the sign. Any strict component suffices for strict inequality at finite $p$. At $p=\infty$ retain only the maximum component. At $p=1$ use the sum instead. The code tries a sorted pairing. Failure to find a comparison is inconclusive.
* For integer $p$ dividing $2q$, with $2q$ integral, the square of a powered cost in lattice units is $(|\Delta x|^p+|\Delta y|^p)^{2q/p}$. The infinity norm reduces to one component. For $q\le8$ the implementation also tries the signed radical comparison below. The cutoff controls integer sizes.

Only strict improvements trigger repairs. If no comparison can decide the sign, the solver reports failure. These tests give sufficient conditions. Identities between real powers may remain unresolved.

## Starting the general solver

On equal-sized inputs with at least 64 points, the automatic and strict modes can try a nearest-neighbor bijection. Each row's winner must have an upward cost no greater than the downward second choice or the downward deletion cost. If the winners are distinct, their exact costs form feasible row prices with all column prices zero. Their sum equals the primal cost. A cheap sample can skip this attempt.

For large inputs, alternating median partitions group nearby points into blocks of at most 16 before constructing adjacency lists. The indices saved with the coordinates are preserved. For sufficiently dense, balanced inputs, strict mode uses up to ten auction passes to initialize shortest paths. It switches earlier when the powered gap is small. If the auction exhausts its bid budget, discard the incomplete plan and restart shortest paths. Neither the order of the points nor the warm start affects the proof requirements.

## Common endpoints at order two

The finite intervals share a single birth in both diagrams. A common death is handled by reflecting the intervals. Subtract the common birth in the mathematical notation, so $x_i,y_j$ below are lifetimes. Sort both lists in decreasing order. For $p=2,\infty$ put $k=1/2,1/4$ respectively. Then $a(x)=kx^2$, $b(y)=ky^2$ and $c(x,y)=(x-y)^2$. When $p=1$, deleting is equivalent to pairing with zero and a padded rank matching already suffices.

### Propose a path cheaply

Uncrossing two reversed real pairs weakly improves their squared cost and leaves deletions unchanged. An optimum therefore occurs among ordered partial matchings. Represent one by a monotone path through a prefix table. Each move consumes one X, one Y, or one of each. The ordinary recurrence is

$$F_{ij}=\min(F_{i-1,j}+a_i,\ F_{i,j-1}+b_j,\ F_{i-1,j-1}+c_{ij}).$$

Use $F_{00}=0$ and omit unavailable entries. For radius $r$, recursively average adjacent entries of each input list, keeping an odd last entry, until the shorter list has at most $2r$ entries. Solve that small table. At each finer level double the indices of the path, widen in both coordinates, and run the recurrence inside the resulting corridor. The last pass uses the **original doubles**. Its upward-rounded traceback cost is a feasible upper bound. Coarsening affects the proposal only.

More precisely, if the coarse path visits columns $[l_i,h_i]$ in row $i$, fine row $t$ covers columns from $2l_{\lfloor\max(0,t-r)/2\rfloor}-r$ to $2h_{\lceil\min(n,t+r)/2\rceil}+r$, clipped to the table. These row limits are monotone. Each coarse horizontal increment contributes to at most $O(r)$ fine rows, so a level uses $O(r(n+m))$ cells. The sizes decrease geometrically. A fixed-radius proposal, including reconstruction, takes linear time and memory after sorting.

**The corridor need not contain an optimum.** The bound below works for every ordered candidate, including candidates that skipped useful edges.

### Compute the full lower bound in linear time

Temporarily renumber the candidate's real pairs as $(x_i,y_i)$ in order. Write $X_0,Y_0$ for the deleted points. Define

$$A(x)=\min\left(kx^2,\min_{y\in Y_0}((x-y)^2-ky^2)\right),$$

and define $B(y)$ symmetrically using $X_0$. An empty inner minimum is infinite. Starting with $u_i=A(x_i)$, impose the two directed inequalities

$$u_i\le u_j+c_{ij}-c_{jj}\quad\text{for adjacent }i,j.$$

Here $c_{ij}$ indexes the renumbered real pairs. The sum of the weights in a two-cycle is $2(x_i-x_j)(y_i-y_j)\ge0$. Every walk on the chain can be shortened to a simple path without increasing its weight. Thus one forward pass followed by one backward pass of relaxation gives the largest feasible row prices under the caps. Each relaxation lowers the target to the minimum of its current price and the source price plus the directed weight.

The adjacent inequalities imply **all** real pair inequalities when $v_j=c_{jj}-u_j$. For $i>j$, summing the consecutive inequalities gives

$$u_i-u_j\le\sum_{t=j+1}^{i}(c_{t,t-1}-c_{t-1,t-1})
\le\sum_{t=j+1}^{i}(c_{tj}-c_{t-1,j})=c_{ij}-c_{jj}.$$

The second inequality holds because the increment $(x_t-y)^2-(x_{t-1}-y)^2$ increases with $y$ when $x_t\le x_{t-1}$, and $y_{t-1}\le y_j$. The reverse direction follows by reversing both lists.

Give every deleted X its deletion price. Give each deleted Y price $B(y)$. Lower each matched column price to $\min(c_{ii}-u_i,B(y_i))$. These caps enforce every deletion constraint and every constraint involving deleted points. Lowering column prices preserves the other inequalities. A valid lower bound is therefore

$$D=\sum_{x\in X_0}kx^2+\sum_{y\in Y_0}B(y)
+\sum_i\min(c_{ii},u_i+B(y_i)).$$

For an optimal candidate this construction is tight in exact arithmetic. An optimal transport dual exists by finite assignment duality. Complementary slackness with this candidate gives tight real pairs and tight deletion prices. Its row prices satisfy all the chain constraints and caps, so the largest feasible row prices cannot force a loss on any matched contribution. The deleted Y prices are also tight.

### Implementation details

For fixed $x$, the quadratic $(x-y)^2-ky^2$ is minimized at $y=x/(1-k)$. The nearest deleted points on either side suffice. Query in decreasing order to find both neighbors by one advancing pointer. If interval comparisons cannot bracket the minimizer reliably, the continuous minimum $-kx^2/(1-k)$ is always safe. Keep separate scans for the matched and deleted Y queries.

All terms in the displayed bound are monotone in the caps and in the edge weights used for relaxation. The code evaluates lower bounds on those quantities, including negative squared terms, by rounding downward. It only needs lower bounds on the abstract chain solution. The rounded row prices themselves need not solve every difference constraint exactly. The primal pass rounds upwards. After essential costs, roots and rescaling, require $U\le(1+\delta)L$ on distance.

The implementation tries radii 1, 4, 16 and 64 as needed, subject to size and memory limits. Small instances and failed certificates use the previous pruned recurrence. That fallback can require quadratic time. A traceback beyond the storage cap can trigger the general solver. The linear work bound applies to each fixed-radius attempt.

### Proving optimality without comparing total costs

For every matched pair, check that a lower bound on $u_i+B(y_i)$ is at least an upper bound on $c_{ii}$. For a deleted $y$, check that the inner minimum over deleted $x$ is at least $ky^2$. The second check must omit the self-cap $ky^2$ from the left side to avoid an artificial comparison between two rounded versions of the same term. Together these tests prove that every term in $D$ attains the primal contribution. In particular there is no need to prove equality between a long downward sum and a long upward sum.

A failed test may come from the proposal, the width of the corridor, or rounding. In strict mode the following steps apply.

1. Recompute the finest level, subtracting the minimum finite value of each finished row before moving on. All continuations leave through one entry of that row, so subtracting the same constant from every entry preserves the real-arithmetic decisions. It can recover small differences lost after large deletions. The shifted totals never enter the bounds. Recheck the new path using the original input.
2. If necessary, apply the same linear check using integer lifetimes in a common power-of-two unit, scaling squared costs by $1/k$. If the path really is suboptimal, solve that corridor with integer costs and verify again. The original feasible upper bound remains valid. An optimum on the verified path also gives a lower bound by evaluating the recurrence there with downward rounding.
3. Widen only if needed. The last resort within this specialization is an integer recurrence over the full pruned band. The band omits only states whose unavoidable deletion costs already exceed a feasible bound. If a necessary traceback would exceed the storage budget, the general solver can take over.

The fixed-radius checks and proposals use linear space and linear work in the number of endpoints after sorting, counting arithmetic operations. Integer operation cost depends on the coordinate range. The full pruned band still permits quadratic worst-case time.

## Common endpoints at order one

Consider increasing lifetimes and their signed prefix count $S$, increasing by one at an X point and decreasing by one at a Y point. Separate its crossings by the half-integer level crossed. Successive crossings at one level alternate in direction. On each resulting chain one can delete an event or pair it with the previous one.

To see sufficiency, take an arbitrary matching and track the signed prefix count $D$ of its deleted points. Transport across an interval of length $h$ costs at least $h|S-D|$. Decompose this bound and every jump of $D$ by unit levels. A stretch where $S$ and $D$ disagree at a level has two endpoints, since these counts agree initially and finally. Two crossings of $S$ can be paired at the cost of the stretch. A crossing of $S$ and one of $D$ pay at least the deletion cost at the former, as deletion cost is 1-Lipschitz. Two crossings of $D$ need no new assignment. Coincident jumps may be processed as separate zero-length events. Thus the independent chain solutions are feasible and attain the lower bound on the best possible cost.

In units of twice the cost per coordinate tick the deletion cost is $ch$, where $c=1$ for the infinity norm and $c=\sqrt{2}$ for the Euclidean norm. Let $F_i$ be the optimal cost of a chain prefix and write $F_i-F_{i-1}=a+cb$ for integers $a,b$. At the next height $h$, with gap $g$ to its predecessor, the new increment is

$$\min(ch,\ 2g-a-cb).$$

By induction $|b|$ is at most the previous height. Thus $h+b\ge 0$. To decide whether to pair, compare $2g-a$ with $c(h+b)$. In the Euclidean case a positive left side can be compared by squaring both sides exactly. This gives a linear exact pass even with irrational deletion costs. It runs only if the floating-point intervals leave at least one decision uncertain. The existing distance enclosure still bounds any optimal result.

## General diagrams

The design of the sparse optimizer with a full dual recheck draws on Baptiste Genest and David Coeurjolly, [Scalable Exact Optimal Transport Assignments](https://arxiv.org/abs/2612.22399), Sections 4, 5 and 8.3. The implementation and the following residual check use GUDHI's own code.

### Exclude edges before doing exact arithmetic

The candidate comes from the sparse shortest augmenting path solver. It can stop adding edges when the powered relative gap is below $10^{-10}$ or it cannot find another improving pair. This threshold is a performance heuristic. The proof is separate.

The geometric pass computes column prices clipped to downward deletion costs and lower bounds on the row minima over **all** real and deletion alternatives. Those prices form a feasible dual. Let $H$ bound the cost of the current matching from above and $D_-$ bound the sum of these prices from below. Every optimal solution has total slack at most $G=H-D_-$. Every alternative used by any optimum thus has slack at most $G$.

Round $G$ upwards. Query each row for all columns with $c_{ij}-v_j\le u_i+G$, using the existing box tree, downward costs and an upward threshold. Test both types of deletion similarly. The code uses an infinite cutoff if the lower bound may have been clamped at zero. If the upward cost already equals the lower bound, a separate proof is unnecessary.

### Residual graph of the remaining exchanges

Let $*$ be the diagonal reservoir. Vertices are the Y points and $*$. A row currently paired with column $k$ has current cost $w_i=c_{ik}$. A deleted row has $k=*$ and $w_i=a_i$. Ignore unchanged decisions.

| Possible change | Arc | Cost increase |
|---|---|---|
| Give row $i$ to a different column $j$ | $k\to j$ | $c_{ij}-w_i$ |
| Delete a currently paired row | $k\to *$ | $a_i-w_i$ |
| Delete a currently paired column $j$ | $*\to j$ | $b_j$ |
| Use a currently deleted column $j$ | $j\to *$ | $-b_j$ |

The last arc is always available. New decisions in the other three rows need only be included if they survived the slack test. In particular every optimum can be compared to the candidate using the retained arcs. The changes conserve flow at each column since each must end up used exactly once or deleted. They therefore form a circulation, including at the reservoir, and their total cost equals the change in objective.

Find node prices $d$ satisfying $d_v\le d_u+w_{uv}$ for every arc. Summing these inequalities around cycles proves that every circulation has nonnegative cost. No optimum can beat the candidate. Queue exhaustion proves feasibility. When this first pass exceeds its relaxation budget we compare whole paths and look for improvements as described below.

### Cost arithmetic and limitations

For the standard exponents, use the following exact arithmetic. Choose a common power-of-two unit one bit smaller than the smallest input significand unit, so every coordinate is an even integer in that unit. Use Boost.Multiprecision integers for the retained graph. This makes diagonal midpoints integral too. For ground norms 1, 2 and infinity at orders 1 and 2, the powered costs are exact integers in the corresponding units except Euclidean distances at order one.

For $q=1,p=2$, retain the integer radicand. Equal lengths within an exchange cancel exactly. For other exchanges enclose each root by integer square roots after shifting the radicand left 128 bits. Subtract the current upper endpoint from the alternative lower endpoint. If these conservative arc weights admit feasible prices, the true arc weights do too. The check on individual arcs is sufficient. A negative cycle under these lower bounds leaves the true sign open.

After a successful general sparse check the proven matching is evaluated downwards and upwards for the distance interval. The result guarantees an optimal matching, subject to the stated IEEE and strict-rounding assumptions. It does not imply a correctly rounded distance or a unique matching. Essential points are solved separately by sorted finite endpoints within each type. Incompatible multiplicities give infinite distance and no plan.

### Comparing paths and repairing the matching

For each vertex keep the actual path giving its best label so far, starting with the empty path at zero. Labels decrease strictly. A path is stored as a list of arc references, so an update to a predecessor never invalidates another label. In the rational cases all comparisons are integer comparisons.

For Euclidean order one the fast integer score rounds each change down with error less than two units in a lattice with 64 extra bits. If the intervals for a proposed and an old label overlap, compare the difference of the two full paths. In particular a length that occurs with both signs can now cancel across different arcs.

The signed terms have the form $\pm\sqrt t$ for integer $t\ge0$. Ignore zeros. Group terms by whether the product of two radicands is a perfect square, tested using integer square root. With representative $r$, a term contributes $\pm\sqrt{rt}/\sqrt r$. Store one signed integer numerator $N$ per group. No prime factorization is needed. Groups with zero numerator disappear. To enclose a remaining group in units of $2^{-b}$ compute

$$k=\left\lfloor\sqrt{\left\lfloor 2^{2b}N^2/r\right\rfloor}\right\rfloor.$$

The magnitude is between $k$ and $k+1$ in these units, with the upper endpoint reduced to $k$ for an exact square. Restore signs, add the enclosures and increase precision only if needed. If the sign still cannot be decided, stop without making an optimality claim. This handles exact cancellation and preserves real differences near ties.

If a strict decrease revisits a vertex already on the source path, its old label is at most the value of the earlier prefix ending at that vertex. The new label is smaller, so the intervening simple cycle has strictly negative true cost. Its arcs reassign distinct rows, with conservation at each real column and the diagonal. Apply that cycle and recheck the new plan. In the sparse solver the old feasible dual is still valid. Recompute the primal upper bound before applying slack exclusion again.

When the queue empties without an improving cycle the labels satisfy all retained inequalities. This is a proof even if many assignments tie. The implementation bounds the number of retained pairs, the amount of path work, the number of repairs and the precision. It never accepts a plan merely because a limit was reached.

## Repeated points

For an exact small lattice in strict mode the integer flow solver accepts only equality of the integer lower and upper costs. At order two the last attempt allows every edge between occupied sites. The existing span cap of 40 leaves at most 820 sites per side.

The second case covers repeated points at arbitrary binary64 coordinates. For at least 128 finite points in total and at most 16 distinct locations in each diagram, make one vertex per distinct location per side and a diagonal reservoir. Connect X to Y and X to the reservoir, and connect the reservoir to Y. Give each X its multiplicity as supply and each Y its multiplicity as demand. The reservoir balances the totals.

Starting from all deletions, expose every forward arc and the reverse of each positive flow. The same path comparison routine finds improving cycles or certifies the absence of one. A cycle can move the smallest reverse flow on it. At least one reverse arc is present because the forward graph is acyclic. This preserves integrality and every vertex balance. The difference between any two feasible flows is a circulation, so the absence of a negative cycle proves optimality. Expand each shipment by consuming one unused index at each real endpoint per unit. Since every copy at a location has the same costs, this is equivalent to an optimal individual matching. The site thresholds and work budgets are implementation choices. The sparse algorithm remains available if this specialization declines the input.
