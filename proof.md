# The weight-31 cutoff for the 91-fold logical-spectroscopy product

Xinglang Zhang and Zhiqing Cui

**Partial result for [PC-90070](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90070).**
The [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/1137)
selects an exact pair of binary matrices, the
[frozen code12 data](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/codes/open/code12.json).
The cost is always physical Hamming weight. The verifier uses neither
a decoder nor a previously reported exclusion.

**Theorem.** In either sector, the nonempty zero-syndrome
supports of weight at most 31 are exactly the 1,911 individual
same-type checks: 819 of weight 18 and 1,092 of weight 19.
In particular $32\le d_X=d_Z\le58$. This is a partial result;
we do not obtain the exact distance. The upper witness is from
[Hu and Zhang's public result](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/results/code12.json).

## Coordinates and elimination

For Z, use $H_X$ for the syndrome and $H_Z$ for the stabilizers.
Use two arrays $U$ of shape $7\times7$ and $V$ of shape $3\times3$,
each entry a binary vector on $\mathbb Z/91$. The bits are ordered
as in the question: $91(7i+j)+t$ and $91(49+3r+k)+t$, respectively.
All subscripts are zero-based, and time arithmetic is modulo 91.

Let $A_{ri}$ list the offsets in the $U_{i0}$ entry of the check
indexed by $(r,0,0)$. The input test verifies the full row formula,
with $0\le r<3$, $0\le j<7$, $0\le t<91$:
$$
 \sum_{i=0}^6\sum_{a\in A_{ri}} U_{ij}(t+a)
 =
 \sum_{k=0}^2\sum_{a\in A_{kj}} V_{rk}(t-a).
$$
The formula lists each actual row once. The three diagonal entries
of $A$ have one offset each; all other entries have two. In particular
each row has 13 positions in $U$ and 5 or 6 in $V$. Transposing both
arrays without changing time is a verified involution taking the
entire row list of $H_X$ to that of $H_Z$, up to row reordering.
It exchanges both kernel and row-space conditions, preserving
physical weight. A common translation of all times preserves
each row set by the formula and transposition.

**instance.py** tests the input digests, these coordinate assertions,
orthogonality and the two ranks, both 1,911. The published weight-58 Z
word and its transpose each have zero syndrome and increase the
corresponding row-space rank to 1,912. Direct comparison shows that the
XOR of any two distinct rows on the same side has weight at least 32.

## The split into slices

Call a nonempty column of $U$ or row of $V$ an active slice.
The syndrome equation at $(r,j)$ equates two 91-bit outputs,
one from each side. With $V=0$ each active $U$ slice has to
lie in the same binary length-637 kernel, called the factor kernel.
Its exclusion through 31 is proved separately below.

For a $V$ slice, select any three of its seven output indices.
Of the 35 possible binary maps to these three outputs the counts
by nullity $0,\ldots,5$ are $1,7,13,4,5,5$. Every nonzero kernel
has minimum weight 91. The input test computes the 273-bit
kernel bases by binary elimination and tests all their sums.
The full seven-output map is injective. In particular:

- A nonempty word cannot have only $V$ active.
- With $V$ active and weight at most 31, at least five $U$
  slices are active; three zero columns would force every
  $V$ slice to vanish.
- Three known outputs determine at most one $V$ slice of weight
  at most 31. Two different choices would differ by a nonzero
  kernel word of weight at most 62. For enumeration the program
  solves the three-cell system and tests every lift.

## Mixed supports

Assume the factor exclusion. If a nonempty closed support through
weight 31 other than an individual stabilizer row exists, choose
one minimizing first the total weight and then the weight on
$U$. It has both types of slice. Adding a stabilizer row keeps
the syndrome zero. A reduction cannot yield zero, because the
original support was not that row, nor can it yield an individual
row: two distinct rows sum to weight at least 32. Hence a reduction
is impossible, including a tie that reduces the weight on $U$.

Give $U$ sites cost 65 and $V$ sites cost 64. For any row
the cost change is 64 times the total weight change plus the
change on $U$, the latter bounded in magnitude by 13. Thus
no stabilizer row has more than half of its cost inside the
support. This is also necessary on any partially selected support.
**mixed.cpp** tests this using transposition and the check formula.

### Local bounds

All weights in the search budget are ordinary physical counts.
Each active slice needs at least one position. Once some opposite
slices are fixed, the corresponding outputs are prescribed.

At one output, a position contributes either an edge with two
endpoints or a single endpoint. Make the graph of available edge
types on the 91 times, ignoring other cells and all restrictions
on which sites can be used. To produce the prescribed odd times,
pair them by paths or end paths at single positions where these
are available. Any actual realization gives such a pairing:
add an auxiliary vertex for the singles, decompose the edges
into trails between odd-degree vertices and cycles, and split
trails at that vertex. A single termination costs at least one.
A connecting path costs at least the precomputed graph distance.
The recursive minimum of these costs is a lower bound. With
singles available no edge path of length two or more needs to be
tried, since two terminations cost two. Without singles the odd
times must have even cardinality. For eight or more odd times
we use the cheaper bound $\lceil(n+i)/2\rceil$, with $n$ odd
times and $i$ of them isolated from the other odd times in the
edge graph. Indeed a pair containing an isolated endpoint costs
at least two, and each single costs at least one.

For any one or two outputs prescribed to be zero we also find
a lower bound on the least weight of a nonempty homogeneous piece.
Fix the first occupied fiber and translate a selected position
of it to time zero. Choose any outstanding odd time and branch
on every remaining incident position, forbidding the earlier
choices at that node to avoid duplication. A shortest word does
not need to continue after closure. The only other cutoff uses
the preceding graph bound against the remaining budget.
The tests exhaust weights through 8 on $U$ and 10 on $V$, stopping
at a first hit. On $U$, the lower bounds are 3 for any one output
and 9 for any two. On $V$, for a single output they are
$3,3,3,4,4,4,4$, and for two outputs they are 11 except for the
pair $(4,5)$ where the bound is 7. In particular one active
$V$ row alone is impossible: five $U$ columns would cost at least 45.

For residual weights one through three we precompute possible
weights for each single output or pair of outputs, including the
case of two identical indices. Enumerate each support up to
translation by requiring a position at zero in its first occupied
fiber. For a nonzero output pair, anchor at any set bit of the
first nonempty output and store every such translation. A lookup
may therefore use just one anchor. The all-zero pair is handled
directly. The program stores a bit for each possible weight in a
hash bucket, always by union, so collisions can only weaken a bound.

In $U$ columns $j\ge3$, all outputs on the $V$ side of the
equation come from binomials. Thus each of the first three $U$
fibers has even weight, by the three diagonal monomials. We also
record these three parities for the short tests, using the exact
residual parity where required.

### The global enumeration

Start with every pattern of active slices of both kinds. Inactive
slices are already fixed at zero. Let $l_i$ be valid lower bounds
on the remaining slice weights. When a cell becomes prescribed,
take the maximum with its local bounds and skip any unattainable
weights through three. All-zero constraints on three or more
cells exclude a nonempty slice at this cutoff by the triple or
factor argument. A sum of bounds above the budget rules out
the state.

Whenever three $U$ columns are known, fix the next unknown $V$
row by solving as above and checking the other prescribed cells.
Otherwise number the $U$ slices from 0 to 6 and the $V$ slices
from 7 to 9. For each remaining slice put
$b_i=2[ i<7 ]-2c_i$, where $c_i$ counts its currently known outputs.
For a putative completion of slice weights $w_i$, choose the least
pair $(w_i+b_i,i)$ in lexicographic order. To cover the possibility
that $k$ wins with weight $w$, every other remaining slice $j$
must satisfy
$$ w_j\ge\max\{l_j,\ w+b_k-b_j+[j<k]\}. $$
Add these bounds to $w$ to determine the allowable range for $w$.
The sum is nondecreasing. Enumerate every possible winning slice
with this weight cap, and retain the resulting bounds on the
others when descending. Each completion has a winner, so the
scores affect work but cannot miss a case.

For the first slice one selected position of its first occupied
fiber can be put at time zero. This translation preserves the
scores, which at the root depend only on the active pattern and
weights. Some jobs split on the second selected position, taking
the singleton separately. Within a slice, an odd residual time
forces at least one unused incident site. As in the homogeneous
test, branch on the first selected one in the list and forbid
earlier alternatives. After closure offer the current choice and
also start another piece at its least unused site if the homogeneous
lower bound permits. This last step is needed for general slices.
Every offered slice is checked against its entire prescribed output,
weight and parity requirements. The row-overlap test applies to
the selected positions before recursion. Each branch either fixes a
slice or spends a position from a finite local cap.

The verifier retained 36 initial patterns and used 57,060 initial
jobs, visiting 62,211,546 slice states and 1,685,942,799 local
enumeration nodes. No complete support survived. This excludes
a mixed counterexample conditional on the factor exclusion.
Controls that remove the overlap restriction for an orbit of
checks of weight 18 or 19 are required to find a surviving support
of the corresponding weight.

## Pure supports: factor exclusion

We now prove the exclusion used above, independently of the mixed
calculation. In a $U$ column let $u_i$ be the 91-bit word on fiber
$i$, and let $m_i=|u_i|$ for $i=0,1,2$. A site $(i,t)$ hits output
$r$ at times $t-a$ for $a\in A_{ri}$. The three outputs must be zero.
Suppose a nonzero word of weight $w\le31$ exists. Since each of the
three diagonal entries is a monomial and every other entry a binomial,
each $m_r$ is even. In output $r$ call a time occupied if it receives
any hits, including hits that cancel. There are $2w-m_r$ hits and
every occupied time has at least two. Thus the number of occupied
times satisfies
$$ q_r\le w-m_r/2\le31-m_r/2. \tag{1} $$

### A cyclic system of forbidden times

Use the selector technique of Hu and Zhang (code12), with the
following particular spaces. Their role is to produce a covering
by shortened binary codes; they impose no periodicity on the word.
Work modulo $X^{91}+1$ over the binary field. The five polynomials
$h$ are specified here by their sets of exponents:
$$
\begin{gathered}
 \{12,9,8,7,6,4,0\},\quad \{12,11,9,6,5,4,3,1,0\},\\
 \{3,1,0\},\quad\{3,2,0\},\quad\{1,0\}.
\end{gathered}
$$
Take the first $\deg h$ cyclic shifts, starting with shift zero,
of $(X^{91}+1)/h$ for each polynomial. The first three parts give
a 27-dimensional subspace and all five a 31-dimensional one.
**selectors.hpp** checks exact divisibility, cyclic invariance
of the parts, and independence even after projection onto the
first 27 or 31 bits respectively. In particular these low bits
are injective keys on each space.

A selector that vanishes on all occupied times of output $r$
identifies forbidden times by its ones. When $m_r\ge 2s>0$,
(1) forces the space of such selectors in the 31-dimensional
code to have dimension at least $s$. For each subspace of
vanishing selectors its support union is forbidden. The allowed
domain for a forbidden set $H$ consists of all $(i,t)$ such that
$t-a\notin H$ for every $a\in A_{ri}$.

Translating all sites by the same time translates each forbidden
set with them. To enumerate every nonzero selector up to translation,
choose its first nonzero polynomial part in the order above. In this
part use the least binary integer in each rotation orbit, with bit
zero least significant. Include every choice of the later parts.
This covers all orbits because the individual part spaces are
invariant. Short periods may give redundant representatives; no
division by an assumed orbit size is used.

**The zero case.** If all three $m_r$ vanish, use output zero.
A residue class modulo seven contains at least $\lceil q_0/7\rceil$
of its occupied times. Outside this class there are at most
$\lfloor 6q_0/7\rfloor\le26$. Therefore some nonzero selector in
the 27-dimensional space vanishes on the occupied times outside
that class. Erase the selector's bits *in* the class before using
its ones as forbidden times. We may arrange that the class is
zero modulo seven. When normalizing the selector as above, restore
this condition by trying the seven shifts $0,\ldots,6$ of the
normalized selector. Shortening also removes fibers 0, 1, 2.
Among the 10,324,447 tests just one has nonzero kernel. It has
dimension one, and its nonzero word has weight 99.

### Two tests on a shortened domain

Whenever a check time has just one remaining incident site, delete
it: that bit must be zero. Repeat to stability. The elimination
in **pure.hpp** inserts the remaining binary columns one at a
time and carries their preimages through every XOR. On reduction
to zero it outputs a kernel vector whose last inserted position
is new. These vectors are independent and their number equals the
number of columns minus rank, hence give the entire kernel. A
small kernel can be checked by exhausting its nonzero combinations
in binary Gray order.

For a larger kernel of dimension $k$, **packing.hpp** tries to
find $h$ disjoint information sets: each consists of $k$ distinct
sites on which the generator matrix has full rank. In each set
reduce the generator on these columns to the identity. For sets
$i=0,\ldots,h-1$ take
$$ t_i=\left\lfloor\frac{32+i}{h}\right\rfloor-1. $$
The sum of the $t_i+1$ is 32. Any nonzero word of weight at most
31 thus has between one and $t_i$ ones on at least one of these
sets. On that set, testing all sums of one to $t_i$ systematic
basis words suffices. The verifier checks the identity submatrix
and never reuses a packed coordinate. Its fast test that the
first 128 positions already have more than 31 ones is sufficient
for rejecting a sum. Otherwise it counts the entire weight.

Each test either rules out the domain or returns it for further
work. A dimension limit, too few disjoint sets, or an inconclusive
test always returns the domain. We call such a returned set of
forbidden times a *pending mask*. Counts in the rest of the proof
refer to the supplied verifier, including its deterministic order.
Other orders can change the counts without affecting coverage.

### From individual selectors to subspaces

In the 31-dimensional selector space **seed.cpp** tries 23,598,739
selectors per row. For each it tests the shortened kernel directly
through dimension 17. One copy of the pending list goes to the
$m_r=2$ test below. The rest of this section concerns the other
copy, to which we apply disjoint packing through dimension 64 with
at least five sets.

| Row | Pending after direct test | After packing | Distinct translates |
|:---:|---:|---:|---:|
| 0 | 511,562 | 16,822 | 1,530,466 |
| 1 | 528,887 | 20,601 | 1,874,355 |
| 2 | 519,226 | 17,230 | 1,567,594 |

If a putative word survives, each nonzero vanishing selector lies
among these translates. Indeed if a translate had been ruled out,
the corresponding translate of the word would have contradicted
that exclusion. We can now make progressively stronger tests for
higher $m_r$.

**Two dimensions.** A plane has nonzero members $x,y,x+y$.
**planes.cpp** considers all such triples among the translates.
For efficiency, divide the pending representatives into consecutive
batches and include all rotations of each batch. For any triple
choose a member from the earliest batch meeting the triple, and
translate the whole triple until this member is a representative
$x$ in that batch. The other two then lie in the same or later
batches, since each expanded batch is invariant. Enumerate $y$
there and require $x+y$ to be in this suffix, keeping the smaller
of the two possible $y$ keys. Since addition of the 31-bit keys is
XOR and they are injective, this loses no plane. The forbidden
union is $\operatorname{supp}(x)\cup\operatorname{supp}(y)$.

Test each such union through kernel dimension 11, normalize the
remaining unions by least rotation, deduplicate and try the same
packing test as for single selectors. The pending unions are
necessary both for $m_r=4$ and for the subsequent extensions.

| Row | Plane trials | Unions after direct test | After packing |
|:---:|---:|---:|---:|
| 0 | 85,373,305 | 838,867 | 3,044 |
| 1 | 161,676,015 | 6,285,345 | 45,016 |
| 2 | 90,297,325 | 962,727 | 3,594 |

**Combining two parents.** We give the complete rule for
**extend.cpp**, used at dimensions $d=2,3$. The input stores
support unions, not bases. Recover every $d$-space with a given
union $H$ by eliminating the selector generators outside $H$.
Enumerate the entire kernel of that restriction, then take the
span of each increasing independent $d$-tuple with union exactly
$H$. At each step a new vector need only be the least in its
coset modulo the preceding span. Every space is reached by
choosing the least member outside the preceding span each time.

Two distinct hyperplanes of a $(d+1)$-space meet in a
$(d-1)$-space $L$. For every recovered parent, index all its
hyperplanes $L$, retaining one additional generator modulo $L$.
Align $L$ by the least pair of its least and greatest nonzero
vectors over all rotations. This is an exact key: it specifies
a line or two distinct nonzero elements spanning the plane.
Use **every** rotation realizing this key. Retain the least
representative of the additional coset in that orientation.
Thus for parents with a common $L$ there is a simultaneous choice
of orientation in the list. Two distinct retained cosets $a,b$
over the same $L$ span a $(d+1)$-space with $L$.

Check that **every** hyperplane of this larger space has a
pending union up to rotation. Three contain $L$: the two parents
and the extension by $a+b$. For the others, the defining linear
functional restricts nontrivially to $L$. Choose its kernel $D$
there (zero for a line, one of the three lines for a plane)
and $t\in L\setminus D$. Test
$$ \langle D,a+\alpha t,b+\beta t\rangle,
   \qquad \alpha,\beta\in\{0,1\}. $$
These are all possibilities by restriction of the functional.
This gives seven or fifteen hyperplanes in total. In particular
the use of supports in place of actual parents can add work but
cannot exclude a required extension.

**Three dimensions.** By (1), $m_r\ge6$ implies that all seven
conditions hold for some three-dimensional space. The counts
are as follows. In the last column, for the two outer rows
$r=0,2$ we allow packing through dimension 84 with at least four
information sets. For the middle row we again use 64 and five.
Small kernels are exhausted directly.

| Row | Pairs along a line | Passing | Distinct unions | Pending |
|:---:|---:|---:|---:|---:|
| 0 | 2,898,220 | 2,451 | 133 | 0 |
| 1 | 96,599,626 | 936,321 | 43,917 | 7,951 |
| 2 | 7,468,168 | 3,957 | 209 | 0 |

Consequently **$m_0,m_2\le4$** without any further condition.
This is why it will suffice to go up one more dimension on
the middle row only.

### Sparse projections

We use the following elementary elimination test many times
(**lifting.hpp**, **fiber.cpp**, **sparse.hpp**, **sparse.cpp**).
Prescribe exact or allowed weights in one or more of the first
three fibers. All other allowed sites are called free. Reduce
the free columns by binary elimination as above. Project each
prescribed column modulo the free span by eliminating pivot bits.
Carry the corresponding correction on the free sites.

For a choice of prescribed sites to be feasible, its projected
column sum must be zero. For such a choice, the XOR of the
corrected sites gives one solution. Adding the entire kernel
on the free sites gives **all** solutions. We test the actual
physical weights of these lifts. A positive weight at most 31
prevents an exclusion. The implementation can work with a fixed
linear 64-bit tag of the residual: only zero tags are tried.
The tag is the XOR of fixed numbers assigned to the set bits of
the eliminated remainder. Even if a tag vanishes for a nonzero
remainder, the extra lift tests cannot cause a false exclusion.
In particular a weight test need not certify a syndrome to
*defer* a mask.

The allowed weights on a prescribed fiber are zero, two, four
or six as specified by each test. Test every pair of positions.
For four, partition the increasing list into its first two and
last two, and similarly take three ordered pairs for six. The
pair lists are sorted by their last index when used for ordered
generation. In the single-fiber weight-four check we instead
sort by tag and match two pairs of equal tag whose index intervals
do not overlap. For several fibers, meet the two parts of a
selection on equal tags. Hash chains retain every match. This
is exhaustive even with repeated tags or two empty parts.

An intermediate stage may limit the free dimension or the number
of matches. With $n$ allowed prescribed bits and full and free
kernel dimensions $k$ and $d$, the rank of the projected system
is $n-(k-d)$. Some stages prefer large values of this rank minus
$2d$, or skip a test altogether when this estimate is small.
A skipped or unfinished test retains the mask. Terminal checks
have no such escape: failure to exclude a single remaining case
stops verification.

### Resolving the cases

**Maximum at most two.** The all-zero case was handled above.
If $m_r=2$, (1) gives a nonzero vanishing selector for row $r$.
For each row separately, start from the individual masks left
after the dimension-17 test. First impose $m_r=2$ alone (free
dimension cap 10), then also impose weights zero or two in both
other monomial fibers. The latter step may defer a mask with
projected rank minus twice the free dimension below 20.

| Row | After fixing one weight | After imposing the other bounds |
|:---:|---:|---:|
| 0 | 7,727 | 5 |
| 1 | 9,440 | 27 |
| 2 | 8,023 | 5 |

For just one positive weight check these 37 masks with the
other two fibers removed. For two or more positive weights,
choose any two corresponding rows. Their masks must be on
the two short lists, each up to rotation. One absolute
rotation suffices to normalize the first; try all 91 relative
rotations of the second. On the intersection of domains use
weight two on the first fiber and weights zero or two on the
other two. All
$$37+91(5\cdot27+5\cdot5+27\cdot5)=26{,}882$$
cases pass.

**At least one weight is four or more.** Recall that only $m_1$
can exceed four. If $m_r=4$, apply the exact-four test alone to
the pending plane unions for $r$, deferring when the free
dimension exceeds five. This leaves respectively 1,407, 37,102
and 1,756 masks for rows 0, 1, 2. Write $B_0,B_2$ for the two
outer lists. These restrictions on the outer rows are necessary
even when $m_1$ is larger than four.

For the middle row we further reduce the lists as follows.
At these intermediate sparse tests we use projected rank minus
twice the free dimension at least 16 and free dimension at most
10. We cap tag matches at five million for the first two tests
and ten million for the third, per mask.

1. If $m_1=4$, impose two of the three conditions
   $m_0\le4,\ m_1=4,\ m_2\le4$, choosing the two by the
   rank estimate. Of the 37,102 masks, 1,841 remain.
2. If $m_1\ge6$, the 7,951 pending three-dimensional unions
   are necessary. Imposing $m_0,m_2\le4$ leaves 7,863.
3. If $m_1=6$, test the last list with $m_1=6$ and either
   $m_0\le4$ or $m_2\le4$ chosen by the estimate. There
   are 296 masks left.
4. If $m_1\ge8$, return to the list of 7,863, **not** the
   exact-six list. By (1) there is a four-dimensional space
   of vanishing selectors. Every one of its fifteen hyperplanes
   must have a union on the 7,863 list up to rotation, since
   the outer weights are at most four. The common-plane test
   recovers 7,894 parents, tests 824,562 pairs and retains
   56,910 extensions with 515 distinct normalized unions.

Call the combined, deduplicated list of 1,841, 296 and 515 masks
$B_1$; its size is 2,651. The following final tests cover every
remaining case.

If just one weight is at least four, impose weights zero or two on
the other two fibers. For row 0 or 2, test its list with weight
exactly four. For row 1, check the three middle lists separately:
impose respectively weight four, weight six, and **no** restriction
on that fiber. In the last test a free middle fiber only enlarges
the space. The terminal sparse calculations all succeed.

If at least two weights are at least four, their corresponding
lists must give a pair of domains containing the word. For each
pair of lists consider every relative rotation, just as for the
smaller masks. Apply the full binary elimination to the intersection
with no fiber weight constraints. Check the resulting kernels by
exhaustive sums through dimension 16 and by disjoint information
sets above 16. The verifier requires success in every case.
In the table the second column is $91|B_i||B_j|$. The other
columns count intersections of positive kernel dimension, those
needing information sets, and the largest dimension, respectively.

| Rows | Intersections | Positive | Packed | Maximum |
|:---:|---:|---:|---:|---:|
| 0, 2 | 224,832,972 | 139 | 0 | 14 |
| 1, 0 | 339,426,087 | 175,972 | 21 | 21 |
| 1, 2 | 423,619,196 | 209,140 | 666 | 39 |

Thus no nonzero factor word through 31 exists. This completes
the pure case and justifies its use in the mixed exclusion.

## Conclusion and scope

Each individual same-type check is closed by orthogonality.
The argument above leaves no other nonempty closed support of
weight at most 31. This proves the stated counts and the
unrestricted lower bound. Combining it with the two original-coordinate
rank increments and the transposition gives the interval claimed.
We make no assumption about measurement errors or decoder behavior.
The check is a finite computation with explicit search coverage,
not a formal proof in a proof assistant.

## Sources and relation to prior work

- Qingyun Qian, [Physics Commons #1137](https://github.com/OpenRSI-Foundation/physics-commons/issues/1137),
  fixed instance and distance problem. The input and witness links
  above are pinned to the same AgentQED revision.
- J. Y. Lee, [Logical Spectroscopy: Lifted-Product Codes with Addressable Bases](https://arxiv.org/abs/2607.05386v2),
  Table I and Appendix F, and the
  [QEDist catalogue](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/docs/catalogue.md),
  case LS-P91-3X7. The earlier upper bound was 70. The different
  5,278-site code with 1,480 logical qubits is not used here.
- H.-Y. Hu and S.-X. Zhang, [Agent Is All You Need](https://arxiv.org/abs/2612.06857v2),
  Table I and the supplementary discussion of code12. They report
  $31\le d\le58$, with an independent lower check at 19. Their
  [method notes](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/memory/entries/0016_code12/NOTE.md)
  and [computational tools](https://github.com/hongyehu/AgentQED/tree/9b904f7cbbcc7733502c8e97a350c23fd4544800/memory/entries/0016_code12/tools)
  describe the slice search, cyclic selectors, plane tests and
  unresolved weight-31 domains.
We build on those ideas, including their secondary weight on $U$,
short catalogs and the two specific selector codes. Our proof closes
the weight-31 gap by exploiting simultaneous restrictions on the three
monomial fibers, testing all required subspaces up to dimension four,
and resolving the remaining affine and paired-domain searches.
The minimal-counterexample argument strengthens a logical exclusion
to a classification of low-weight closed supports. The released
implementation does not invoke the upstream solvers. See the work
log for comparisons during development.
