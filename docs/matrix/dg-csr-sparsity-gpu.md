# DG CSR sparsity construction on the GPU

Scalar discontinuous Galerkin (DG) problems such as Poisson and vector DG problems such as elasticity or elastodynamics use the same cell-block sparsity pattern on the same mesh. Each degree of freedom (DoF) belongs to one cell, and each cell couples to itself and its face neighbors. For a $P_1$ basis, Poisson has 4 DoFs per cell in 3D and 3 in 2D. Elasticity has $3\times4=12$ in 3D and $2\times3=6$ in 2D.

Both DG modules in ArcaneFEM use the same GPU algorithm in their respective `_buildCsrSparsity()` methods.

## Theory

Let $D(K)$ be the ordered list of DoF IDs for cell $K$, and let $q=|D(K)|$ be the number of DoFs per cell. If the basis has $n_b$ scalar functions and the field has $n_c$ components, then $q=n_b n_c$. The linear basis has $n_b=d+1$ scalar functions in spatial dimension $d$.

| DG problem | Field | Linear DoFs per cell | 2D |
| --- | --- | ---: | ---: |
| Poisson | One scalar unknown | $q=d+1$ | 3 |
| Elasticity | $d$ displacement components | $q=d(d+1)$ | 6 |

A basis function associated with $K$ vanishes in the interior of every other cell, so each cell integral contributes only to the block with rows and columns in $D(K)$. For trial field $u$ and test field $v$, the cell terms are

$$
a_K^{\text{Poisson}}(u,v) = \int_K \nabla u\cdot\nabla v\,\mathrm{d}x,
\qquad
a_K^{\text{elasticity}}(u,v) = \int_K \sigma(u):\varepsilon(v)\,\mathrm{d}x,
$$

where $\sigma$ is the stress and $\varepsilon$ is the strain.

On an interior face $F$ shared by cells $K$ and $L$, both traces enter the face integral. In either symmetric interior penalty formulation, the face penalty term has the form

$$
\int_F \eta_F \langle [u],[v]\rangle\,\mathrm{d}s,
\qquad [u]=u_K-u_L,\qquad [v]=v_K-v_L,
$$

where $\eta_F$ is the face penalty coefficient and $\langle\cdot,\cdot\rangle$ is multiplication for scalar fields or the dot product for vector fields. Expanding the product of jumps gives

$$
\langle [u],[v]\rangle = \langle u_K,v_K\rangle - \langle u_L,v_K\rangle
- \langle u_K,v_L\rangle + \langle u_L,v_L\rangle.
$$

The four terms can contribute to the $(K,K)$, $(K,L)$, $(L,K)$, and $(L,L)$ blocks respectively, with test cell first and trial cell second. The other interior-face terms also use traces from these two cells. Boundary faces have one adjacent cell, so their contributions stay in its diagonal block. Reserving full $q\times q$ blocks leaves room for every possible coupling even when some coefficients evaluate to zero.

## Algorithm: count -> scan -> fill

Let $d_K$ be the number of faces of $K$ with exactly two incident cells and a valid opposite cell. For each row $r$ in $D(K)$, the builder reserves $q$ entries for the cell itself and $q$ entries for each such face. The row length is

$$
s_r = q(1+d_K), \qquad r\in D(K).
$$

For $N$ local DoF rows, the total number of allocated entries is

$$
\mathrm{nnz} = \sum_{r=0}^{N-1}s_r = q^2\sum_K (1+d_K).
$$

1. Count: One GPU work item per cell walks that cell's faces through Arcane's cell-to-face and face-to-cell views. It writes $s_r$ for each of the cell's DoF rows using their local IDs.
2. Scan: An exclusive prefix sum produces the row offsets $p_r = \sum_{i=0}^{r-1} s_i$, with $p_0=0$. Row $r$ occupies the half-open interval $[p_r,p_{r+1})$. Scanning the $N$ row lengths plus a trailing zero gives `rows_index[N] = nnz`. The host reads this final offset to allocate `columns`.
3. Fill: One GPU work item per cell writes $D(K)$ first in each of its rows, then appends the DoFs of each opposite cell in face order. The same face checks as in the count step ensure the fill uses exactly the reserved space.

Each DoF row belongs to one cell, and the scan assigns disjoint intervals to the rows. Each work item therefore writes its own part of both arrays without atomic updates.
