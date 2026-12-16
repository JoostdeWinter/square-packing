# Extending a periodic certificate by a rational displacement

The starting point is a certified periodic tensor field after its integer extension and **before** its optional central reduction. Let its side be $L=k+\alpha$, with density $f$. Distances in this note are physical lengths. The verifier stores $d,A$ in grid units and divides them by the positive scale $S$.

## The translated join

Set $p=1.414214$, so $p^2>2$, and $B=A+p$. Let $m$ be the verified depth of the boundary band. Choose

$$
 m+\max(0,d)\le A<B\le L-m+\min(0,d).
$$

In one dimension define $I(x)$ to contain $x$ when $x\le B$, and $x-d$ when $x\ge A$, for $0\le x\le L+d$. Take both entries where both inequalities hold. The seam constraints ensure each entry is in $[0,L]$. On the new square define

$$
 h(x,y)=\max_{u\in I(x),\ v\in I(y)} f(u,v).
$$

Each coordinate projection of a unit square has length at most $\sqrt2$. If its maximum is at most $B$, retain that coordinate throughout. Otherwise its minimum exceeds $A$, so subtract $d$ throughout. The two choices together translate the entire tile into the old board. The new density pointwise dominates the translated old density on the tile, apart from irrelevant rectangular boundaries. Hence its captured mass is at least one. This argument also allows **negative** displacements. The positive-displacement join follows the method in de Winter's issue #1246, PROOF.md §3.

## Central reduction and arithmetic

When the old density is a constant $u\ge 1$ on $[m,L-m]^2$, the seam constraints ensure every branch of $h$ has value $u$ on $[m,L+d-m]^2$. Reduce the density to one only on the concentric square of side $\max(0,L+d-2m-2p)$. Any tile meeting this smaller square is entirely inside the larger constant patch because its coordinate projections have length at most $\sqrt2<p$. Its new captured mass is still at least one. Tiles avoiding the smaller square lose no mass.

The routine `joined_mass` in `join.py` expands the verified periodic extension. It partitions the axes at the seam endpoints and the original and shifted cell boundaries in the regions where each copy is used. It checks every segment lies inside each chosen cell. It groups segments with identical lists of cell indices, integrates the maximum by exact integer width products, divides by $S^2D$, then subtracts the reduction just proved. The optional seam search uses faster wall calculations but the returned mass is always checked by this direct integration. A valid claim requires total mass strictly below the target count.
