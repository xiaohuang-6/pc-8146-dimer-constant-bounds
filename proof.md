# Rigorous Two-Sided Bounds on the Cubic-Lattice Dimer Constant $\ell_3$ via General Diagonal Sublattices and Multi-Cycle Reflection Positivity

## Relationship to PC-8146 (Scope Statement)

PC-8146 asks whether the exact number $Z(L,M,N)$ of perfect matchings (close-packed dimer coverings, equivalently domino tilings) of the free-boundary $L\times M\times N$ simple cubic grid graph can be computed in time polynomial in $LMN$ uniformly as all three side lengths grow (or shown hard under a standard complexity assumption).

This note records a **partial result** — it does **not** settle the polynomial-time decidability of exact box counts $Z(L,M,N)$ (which remains open, cf. Pak 2018 [11] and Klivans–Saldanha 2025/2026 [12]; see [13–17] for related finite 3D dimer literature, [18] for an earlier upper bound, and [19, 20] for non-rigorous numerical estimates). Instead, it proves two genuinely new, fully certified, two-sided improvements on the asymptotic thermodynamic entropy per site (the cubic-lattice dimer constant)
$$\ell_3 := \lim_{\substack{L,M,N \to \infty \\ LMN\text{ even}}} \frac{1}{LMN} \log Z(L,M,N),$$
whose existence and sequence-independence were proved by Hammersley [1] (and whose equality with the even periodic torus limit was proved by Friedland–Peled [2, Theorem 4.1 and (4.7)]). All logarithms are natural.

- **Upper bound (Theorems 1–3):** We generalize Q. He's rectangular diagonal transfer-matrix upper bound [3, Theorem 1] ($\ell_3 \le 0.452130$ from $(m,n)=(5,5)$ at iteration $p=2$) to *arbitrary* finite-index sublattices $L \subset \mathbb{Z}^2$ avoiding $D-D$, prove symmetry compression under $G_L = (\mathbb{Z}^2/L)\rtimes K_L$ (where $K_L \le S_3$ can be $S_3$ or $C_3$ for hexagonal/Eisenstein quotients achieving $L_1$ girth $12$ at only $N=27$ and $N=28$ sites rather than $N=36$), prove the even-$N$ midpoint reduction and exact bipartite Collatz–Wielandt single-pass certification criterion, and certify exact `__uint128_t` integer upper bounds across **all sectors** of $(5,0,5)$ ($N=25$, $13/13$ sectors: $\ell_3 \le 0.4520095976$, unrounded `0.452009597555070...`, reproducing the earlier reported numerical precision of Huang et al., *Épi* [22, Appendix A.4]: approximately `0.452009597554483`, stated bound `0.452010`, and consistent with the concurrent Quantavane (12 Dec 2026) bound `0.4520096` [23]) and $(9,3,3)$ ($N=27$, $14/14$ sectors: $\ell_3 \le 0.4517860883$). Against the earlier published upper bound `0.452010` [22], this is an upper-bound gain of `0.0002239117` (exact; approximately `0.00022351` against the tighter concurrent Quantavane comparator `0.4520096` [23], exact `0.0002235117` vs `0.4520096` or `0.0002235099` vs its unrounded `ln(86802398578601/2^{30})/25 = 0.45200959815234875...`, and `0.0002235093` vs Épi's unrounded `0.452009597554483`; `0.0003439117` below He's August 2026 bound `0.452130` [3]).
- **Lower bound (Theorem 4):** We strictly improve Y. Lavi's analytic lower bound [4] ($\ell_3 \ge \frac{1}{2}\log\frac{3125}{1296}+\frac{47}{10000} = 0.444775842629\ldots$, which retained only the $4$ plaquette $3$-edge paths in the Heilmann–Lieb/Csikvári path identity) by retaining $36$ five-edge paths ($6$-cycles: $12$ planar $1\times 2$ rectangles and $24$ bent $3$D $6$-cycles) and $128$ seven-edge paths ($8$-cycles: $16$ cube, $16$ planar $3\times 1$, $32$ staggered, and $64$ straight), bounded via coordinate bond-cut reflection positivity and an exact neighbor-partition identity. Certified in 256-bit outward-rounded interval arithmetic (`flint.arb`), this yields
  $$\ell_3 \ge 0.4456302465,$$
  improving Lavi [4] by more than $+8.54\times 10^{-4}$, Csikvári [5] ($0.441075842629\ldots$) by more than $+4.55\times 10^{-3}$, and Minc–Schrijver [6, 21] ($B_0 = \frac{1}{2}\log\frac{3125}{1296} = 0.440075842629\ldots$) by more than $+5.55\times 10^{-3}$.

---

## Part I. General Diagonal Sublattice Upper Bounds

Let $\mathbf{e}_1,\mathbf{e}_2,\mathbf{e}_3$ be the standard basis of $\mathbb{Z}^3$, and let $D := \{(0,0),(1,0),(0,1)\} \subset \mathbb{Z}^2$. Let $L \subset \mathbb{Z}^2$ be a finite-index sublattice of index $N := |\mathbb{Z}^2/L| \ge 4$ such that
$$L \cap (D - D) = \{(0,0)\}, \qquad D - D = \{\pm(1,0),\pm(0,1),\pm(1,-1)\}. \tag{1}$$
Write $V_L := \mathbb{Z}^2/L$, and denote the image of $D$ in $V_L$ again by $D$ (by (1), its three elements are distinct). Define the $N\times N$ biadjacency matrix $A_L$ indexed by $V_L$ via
$$\langle u \mid A_L \mid v \rangle := \mathbf{1}_D(v - u),$$
and the $2^N\times 2^N$ transfer matrix $T_L$ indexed by subsets $U, V \subseteq V_L$ via
$$\langle U \mid T_L \mid V \rangle := \begin{cases} \operatorname{per} A_L[U, V_L \setminus V] & \text{if } |U| + |V| = N, \\ 0 & \text{otherwise}, \end{cases}$$
with $\operatorname{per}(\emptyset) = 1$. Let $\rho(T_L)$ be its spectral radius and $\operatorname{pm}(G)$ the number of perfect matchings of a finite graph $G$.

### Theorem 1 (General Diagonal Sublattice Upper Bound)
For every sublattice $L \subset \mathbb{Z}^2$ of index $N = |\mathbb{Z}^2/L|$ satisfying (1),
$$\ell_3 \le \frac{1}{N} \log \rho(T_L). \tag{2}$$

*Proof.* Let $\bar{\mathbf{v}}_1, \bar{\mathbf{v}}_2 \in \mathbb{Z}^2$ be a $\mathbb{Z}$-basis of $L$ (so $|\det(\bar{\mathbf{v}}_1, \bar{\mathbf{v}}_2)| = N$), and lift them to the height-zero plane $x_1+x_2+x_3=0$ by setting
$$\mathbf{v}_j := (\bar{v}_{j,1}, \bar{v}_{j,2}, -\bar{v}_{j,1}-\bar{v}_{j,2}) \in \mathbb{Z}^3 \qquad (j=1,2).$$
For any integer $p \ge 2$ and integers $0 \le j, k \le p$, define the lattice
$$H_{j,k} := \mathbb{Z}(2^j \mathbf{v}_1) \oplus \mathbb{Z}(2^k \mathbf{v}_2) \oplus \mathbb{Z}(2^p \mathbf{e}_3) \subset \mathbb{Z}^3,$$
and the quotient graph $G_{j,k} := \mathbb{Z}^3 / H_{j,k}$, where two cosets are adjacent iff they contain representatives at Euclidean distance $1$.

1. **Simplicity, $6$-regularity, and bipartiteness.** Every generator of $H_{0,0}$ has even coordinate sum ($0, 0, 2^p$), so coordinate-sum parity descends to $G_{0,0}$, making $G_{0,0}$ bipartite. Suppose a nonzero difference $\mathbf{w}$ of two elements of $\{\mathbf{0}, \pm\mathbf{e}_1, \pm\mathbf{e}_2, \pm\mathbf{e}_3\}$ lies in $H_{0,0}$. Its coordinate sum is even and lies in $\{-2,0,2\}$. Since every element of $H_{0,0}$ has coordinate sum divisible by $2^p \ge 4$, the sum must be $0$, so $\mathbf{w} \in \{\pm(\mathbf{e}_1-\mathbf{e}_2), \pm(\mathbf{e}_1-\mathbf{e}_3), \pm(\mathbf{e}_2-\mathbf{e}_3)\}$. Projecting to the first two coordinates places a nonzero element of $D-D$ in $L$, contradicting (1). Thus the six neighbors $[\mathbf{x}\pm\mathbf{e}_i]$ of every vertex of $G_{0,0}$ are distinct and non-equal to $[\mathbf{x}]$, so $G_{0,0}$ is simple, $6$-regular, and bipartite. Since $H_{j,k} \subseteq H_{0,0}$, the same holds for every $G_{j,k}$.

2. **Transfer-matrix trace identity.** The group isomorphism
   $$\Phi: G_{0,0} \longrightarrow V_L \times \mathbb{Z}/2^p\mathbb{Z}, \qquad [(x_1,x_2,x_3)] \longmapsto \big((x_1,x_2)+L,\; x_1+x_2+x_3 \bmod 2^p\big),$$
   maps each edge $\{[\mathbf{x}], [\mathbf{x}+\mathbf{e}_i]\}$ from height $h$ to height $h+1$ with lateral displacement $(1,0)$, $(0,1)$, or $(0,0) \in D$. Thus the biadjacency matrix between consecutive diagonal layers $L_h = \Phi^{-1}(V_L\times\{h\})$ and $L_{h+1}$ is exactly $A_L$. Recording for each perfect matching $M$ of $G_{0,0}$ the subset $S_h(M) \subseteq V_L$ of vertices in $L_h$ matched into $L_{h+1}$, the compatibility count between $S_h=U$ and $S_{h+1}=V$ is $\operatorname{per} A_L[U, V_L\setminus V] = \langle U|T_L|V\rangle$ when $|U|+|V|=N$ and $0$ otherwise. Summing over cyclic trajectories yields
   $$\operatorname{pm}(G_{0,0}) = \operatorname{tr}(T_L^{2^p}) \le 2^N \rho(T_L)^{2^p}, \tag{3}$$
   where the inequality bounds the trace by the sum of the $2^N$ eigenvalues of $T_L^{2^p}$ (with algebraic multiplicity), each of modulus at most $\rho(T_L)^{2^p}$ [7, pp. 50–51].

3. **$2$-lift inequality.** Since $\mathbf{v}_1,\mathbf{v}_2,\mathbf{e}_3$ are linearly independent (determinant $\pm N \ne 0$), each inclusion $H_{j+1,k} \subset H_{j,k}$ has index $2$. Picking a transversal $R$ of $H_{j,k}$ in $\mathbb{Z}^3$ and setting $\mathbf{g} := 2^j\mathbf{v}_1 \in H_{j,k}\setminus H_{j+1,k}$, the map $(r, c) \mapsto [r + c\mathbf{g}]_{H_{j+1,k}}$ identifies $V(G_{j+1,k})$ with $V(G_{j,k})\times\{0,1\}$. For each edge $\{[r_1],[r_2]\}$ of $G_{j,k}$ (say $r_1 + \sigma\mathbf{e}_i - r_2 \in H_{j,k}$), either this difference lies in $H_{j+1,k}$ (giving parallel edges $\{(r_1,0),(r_2,0)\}$ and $\{(r_1,1),(r_2,1)\}$) or in $\mathbf{g}+H_{j+1,k}$ (giving crossed edges $\{(r_1,0),(r_2,1)\}$ and $\{(r_1,1),(r_2,0)\}$), and no other edges appear. Hence $G_{j+1,k}$ is a $2$-lift of $G_{j,k}$ in the sense of Csikvári [8, Definition 4.1], and similarly $G_{j,k+1}$ is a $2$-lift of $G_{j,k}$. By Csikvári's $2$-lift inequality [8, Lemma 4.2], for any bipartite graph $G$ and $2$-lift $H$ of $G$, $m_k(H) \le m_k(G \cup G)$ for all $k$; taking $k = |V(G)|$ gives $\operatorname{pm}(H) \le \operatorname{pm}(G)^2$. Applying this $2p$ times along $G_{0,0} \to G_{1,0} \to \dots \to G_{p,0} \to G_{p,1} \to \dots \to G_{p,p}$ yields
   $$\operatorname{pm}(G_{p,p}) \le \operatorname{pm}(G_{0,0})^{2^{2p}} \le \big(2^N \rho(T_L)^{2^p}\big)^{2^{2p}}. \tag{4}$$

4. **Free-boundary cube packing in a fundamental domain of $H_{p,p}$.** Let
   $$\Pi_p := \big\{\alpha_1(2^p\bar{\mathbf{v}}_1) + \alpha_2(2^p\bar{\mathbf{v}}_2) : \alpha_1,\alpha_2 \in [0,1)\big\} \subset \mathbb{R}^2, \qquad P_p' := \Pi_p \cap \mathbb{Z}^2,$$
   and $\mathcal{Q}_p := P_p' \times \{0,1,\dots,2^p-1\} \subset \mathbb{Z}^3$. Every $(x_1,x_2)\in\mathbb{Z}^2$ has a unique expression $\beta_1(2^p\bar{\mathbf{v}}_1)+\beta_2(2^p\bar{\mathbf{v}}_2)$, so subtracting $\lfloor\beta_1\rfloor(2^p\bar{\mathbf{v}}_1)+\lfloor\beta_2\rfloor(2^p\bar{\mathbf{v}}_2)\in 2^p L$ yields a unique representative in $P_p'$; adjusting the third coordinate modulo $2^p$ by multiples of $2^p\mathbf{e}_3$ gives a bijection $\mathcal{Q}_p \xrightarrow{\sim} \mathbb{Z}^3/H_{p,p}$. In particular $|P_p'| = 2^{2p}N$, $|\mathcal{Q}_p| = 2^{3p}N$, and the induced grid graph $\mathbb{Z}^3[\mathcal{Q}_p]$ embeds as a spanning subgraph of $G_{p,p}$, so $\operatorname{pm}(\mathbb{Z}^3[\mathcal{Q}_p]) \le \operatorname{pm}(G_{p,p})$.

   Fix any integer $r \ge 1$. Tile $\mathbb{R}^2$ by half-open squares $Q(a_1,a_2) := [2ra_1, 2r(a_1+1)) \times [2ra_2, 2r(a_2+1))$. Let $\mathcal{A}_p$ be the set of $(a_1,a_2)\in\mathbb{Z}^2$ with $Q(a_1,a_2)\subseteq \Pi_p$, and $\mathcal{E}_p$ the set with $Q(a_1,a_2)\cap\partial\Pi_p \ne \emptyset$. Since each $Q(a_1,a_2)$ is connected, any square meeting $\Pi_p$ without meeting $\partial\Pi_p$ lies in $\operatorname{int}(\Pi_p)\subseteq\Pi_p$; thus $P_p' \subseteq \bigsqcup_{\mathcal{A}_p\cup\mathcal{E}_p} (Q(a_1,a_2)\cap\mathbb{Z}^2)$, giving
   $$2^{2p}N = |P_p'| \le (2r)^2 |\mathcal{A}_p| + (2r)^2 |\mathcal{E}_p|.$$
   Set $M_L := \max(\|\bar{\mathbf{v}}_1\|_2, \|\bar{\mathbf{v}}_2\|_2)$. Each of the $4$ boundary segments of $\Pi_p$ has length $\le 2^p M_L$ and can be subdivided into $\lceil 2^p M_L / r \rceil$ subsegments of length $\le r$. Each subsegment spans $< 2r$ in both coordinates, hence meets at most $2$ vertical and $2$ horizontal strips of width $2r$, i.e., at most $4$ squares $Q(a_1,a_2)$. Thus $|\mathcal{E}_p| \le 16 \lceil 2^p M_L / r \rceil$, and
   $$(2r)^2 |\mathcal{A}_p| \ge 2^{2p}N - 64 r^2 \lceil 2^p M_L / r \rceil.$$
   Now let $\mathcal{B}_p := \{C(a_1,a_2,a_3) : (a_1,a_2)\in\mathcal{A}_p,\; 0 \le a_3 < \lfloor 2^p/(2r)\rfloor\}$, where $C(\mathbf{a}) := \prod_{i=1}^3 ([2ra_i, 2r(a_i+1))\cap\mathbb{Z})$. These $K_p := |\mathcal{B}_p| = |\mathcal{A}_p|\lfloor 2^p/(2r)\rfloor$ cubes are pairwise disjoint subsets of $\mathcal{Q}_p$. For every $(x_1,x_2)\in P_p'$, the vertical fiber $(\mathcal{Q}_p \setminus \bigsqcup_{C\in\mathcal{B}_p} C) \cap (\{(x_1,x_2)\}\times\mathbb{Z})$ is obtained from $[0,2^p)\cap\mathbb{Z}$ by deleting a union of blocks $[2ra_3, 2r(a_3+1))\cap\mathbb{Z}$. Because both $2^p$ and $2r$ are even, every remaining maximal contiguous vertical interval has even length and hence admits a unique perfect matching using $\mathbf{e}_3$-edges. Combining this fixed complement matching with an arbitrary perfect matching on each cube in $\mathcal{B}_p$ yields $Z(2r,2r,2r)^{K_p} \le \operatorname{pm}(\mathbb{Z}^3[\mathcal{Q}_p]) \le \operatorname{pm}(G_{p,p})$. Since $Z(2r,2r,2r) \ge 1$ (vertical matching), taking $\frac{1}{2^{3p}N}\log$ and applying (4) gives
   $$\frac{(2r)^3 K_p}{2^{3p}N} \cdot \frac{\log Z(2r,2r,2r)}{(2r)^3} \le \frac{\log 2}{2^p} + \frac{1}{N}\log\rho(T_L).$$
   Since
   $$\frac{(2r)^3 K_p}{2^{3p}N} \ge \left(1 - \frac{64r^2\lceil 2^p M_L/r\rceil}{2^{2p}N}\right)\left(1 - \frac{2r}{2^p}\right) \xrightarrow[p\to\infty]{} 1,$$
   letting $p\to\infty$ yields $\frac{1}{(2r)^3}\log Z(2r,2r,2r) \le \frac{1}{N}\log\rho(T_L)$. Letting $r\to\infty$ and invoking Hammersley's existence theorem [1, Lemma 6] establishes (2). $\square$

*Remark (Geometric advantage over rectangular quotients).* On $V_L \times \mathbb{Z}$, a nonzero vector $(x,y) \in L$ produces a non-contractible cycle of $L_1$ length $\|(x,y,-x-y)\|_1 = |x|+|y|+|x+y|$ in $\mathbb{Z}^3$. Rectangular quotients $(m,n)=(5,5)$ ($N=25$) have $L_1$ girth $10$ (from $(5,0)$), and $(6,6)$ ($N=36$, $\sim 4.20\times 10^7$ orbits in the middle sector) is the smallest rectangular quotient with $L_1$ girth $12$. By contrast, the hexagonal Eisenstein sublattices (in Hermite normal form $L = \langle (a,0), (b,d) \rangle$ with $N=ad$):
- $(a,b,d) = (9,3,3)$ ($N=27$, $K_L \cong S_3$, $|G_L|=162$) has $L_1$ girth $12$ and only $124{,}434$ orbits in sector $i=13$ ($338\times$ smaller than $(6,6)$);
- $(a,b,d) = (14,4,2)$ ($N=28$, $K_L \cong C_3$, $|G_L|=84$) has $L_1$ girth $12$, $477{,}702$ orbits in sector $i=14$, and even $N$ (so $X=Y$ at midpoint).

---

### Theorem 2 (Symmetry Compression, Midpoint Reduction, and Single-Pass Certification)
Define the point group
$$K_L := \big\{\varphi \in \operatorname{Aut}(V_L) : \exists\, t_\varphi \in V_L \text{ such that } \varphi(D) = t_\varphi + D\big\}, \qquad G_L := V_L \rtimes K_L,$$
acting on $V_L$ by $(u,\varphi)\cdot v := u + \varphi(v)$ and hence on $2^{V_L}$. (Since every automorphism fixes $(0,0)$, $K_L$ embeds into the $6$-element group $S_3$ of maps $(x,y)\mapsto (x,y), (y,x), (-x-y,y), (-x-y,x), (x,-x-y), (y,-x-y)$.)
1. **Property C and spectral radius preservation.** The orbit partition $2^{V_L}/G_L$ satisfies property C [9, Definition 1], and the compressed matrix $\langle \mathcal{O}_1 | \widehat{T}_L | \mathcal{O}_2 \rangle := \sum_{V\in\mathcal{O}_2} \langle U|T_L|V\rangle$ ($U\in\mathcal{O}_1$) satisfies $\rho(\widehat{T}_L) = \rho(T_L)$.
2. **Sector decomposition and even-$N$ midpoint reduction.** Let $\mathcal{S}_i^- := \{[U] : |U|=i\}$ and $\mathcal{S}_i^+ := \{[V] : |V|=N-i\}$ for $0\le i\le \lfloor N/2\rfloor$, with restricted blocks $X_L^{(i)}: E_i^+ \to E_i^-$ and $Y_L^{(i)}: E_i^- \to E_i^+$. Then
   $$\rho(\widehat{T}_L)^2 = \max_{0 \le i \le \lfloor N/2\rfloor} \rho\!\big(X_L^{(i)} Y_L^{(i)}\big). \tag{5}$$
   If $N$ is even and $i = N/2$, then $\mathcal{S}_{N/2}^- = \mathcal{S}_{N/2}^+$ and $X_L^{(N/2)} = Y_L^{(N/2)} = \widehat{T}_L|_{E_{N/2}^-}$, so $\rho(X_L^{(N/2)}Y_L^{(N/2)}) = \rho(X_L^{(N/2)})^2$.
3. **Exact Collatz–Wielandt single-pass certification.** For any $0 \le i \le \lfloor N/2\rfloor$, any strictly positive vectors $v^- \in \mathbb{R}_{>0}^{\mathcal{S}_i^-}$, $v^+ \in \mathbb{R}_{>0}^{\mathcal{S}_i^+}$, and any $\lambda_X, \lambda_Y > 0$:
   $$\big(X_L^{(i)} v^+ \le \lambda_X v^- \;\text{ and }\; Y_L^{(i)} v^- \le \lambda_Y v^+\big) \implies \rho\!\big(X_L^{(i)} Y_L^{(i)}\big) \le \lambda_X \lambda_Y. \tag{6}$$
   In particular, when $N$ is even and $i = N/2$, a single vector $v \in \mathbb{R}_{>0}^{\mathcal{S}_{N/2}^-}$ with $X_L^{(N/2)} v \le \lambda v$ certifies $\rho(X_L^{(N/2)}) \le \lambda$.

*Proof.*
(1) For $g=(w,\varphi)\in G_L$, define $g_* := (w - t_\varphi, \varphi)\in G_L$. For any $u, v\in V_L$,
$$\langle g\cdot u \mid A_L \mid g_*\cdot v\rangle = \mathbf{1}_D\big(\varphi(v-u) - t_\varphi\big) = \mathbf{1}_{\varphi(D)}\big(\varphi(v-u)\big) = \mathbf{1}_D(v-u) = \langle u \mid A_L \mid v\rangle.$$
Hence for $|U|+|V|=N$, the bijection $\sigma \mapsto g_*\circ\sigma\circ g^{-1}$ from bijections $U\to V_L\setminus V$ to bijections $g\cdot U \to V_L\setminus (g_*\cdot V)$ preserves the permanent, giving $\langle U|T_L|V\rangle = \langle g\cdot U|T_L|g_*\cdot V\rangle$ (and $0=0$ when $|U|+|V|\ne N$). For $U_2 = g\cdot U_1$ and any orbit $\mathcal{O}_2$, since $g_*\cdot\mathcal{O}_2 = \mathcal{O}_2$,
$$\sum_{V\in\mathcal{O}_2}\langle U_1|T_L|V\rangle = \sum_{V\in\mathcal{O}_2}\langle g\cdot U_1|T_L|g_*\cdot V\rangle = \sum_{V\in\mathcal{O}_2}\langle U_2|T_L|V\rangle.$$
Define the indicator matrix $P_L$ by $\langle U|P_L|\mathcal{O}\rangle := \mathbf{1}_{\mathcal{O}}(U)$. Property C gives $T_L P_L = P_L \widehat{T}_L$, hence $T_L^q P_L = P_L \widehat{T}_L^q$ for all $q\ge 1$. Since $P_L \mathbf{1} = \mathbf{1}$, the maximum row-sum norm satisfies $\|T_L^q\|_\infty = \|T_L^q P_L \mathbf{1}\|_\infty = \|P_L \widehat{T}_L^q \mathbf{1}\|_\infty = \|\widehat{T}_L^q\|_\infty$, and Gelfand's formula [7, Corollary 5.6.14] gives $\rho(T_L) = \rho(\widehat{T}_L)$.

(2) Since $\langle\mathcal{O}_1|\widehat{T}_L|\mathcal{O}_2\rangle$ vanishes unless $|\mathcal{O}_1|+|\mathcal{O}_2|=N$, $\widehat{T}_L^2$ decomposes as the direct sum of $X_L^{(i)}Y_L^{(i)}$ and $Y_L^{(i)}X_L^{(i)}$ for $0\le i < N/2$ (plus $X_L^{(N/2)}Y_L^{(N/2)}$ when $N$ is even). Because $\rho(XY)=\rho(YX)$ for compatible rectangular matrices [7, Problem 1.2.P17], (5) follows. When $N$ is even and $i=N/2$, $N-i=i$ so $E_{N/2}^+ = E_{N/2}^-$ and $X_L^{(N/2)} = Y_L^{(N/2)}$, yielding $\rho(X_L^{(N/2)}Y_L^{(N/2)}) = \rho(X_L^{(N/2)})^2$.

(3) Since $X_L^{(i)}$ has nonnegative entries, multiplying $Y_L^{(i)}v^- \le \lambda_Y v^+$ on the left by $X_L^{(i)}$ yields $(X_L^{(i)}Y_L^{(i)})v^- \le \lambda_Y X_L^{(i)} v^+ \le \lambda_X\lambda_Y v^-$. By the Collatz–Wielandt inequality [7, Theorem 8.1.26] (since $v^- > 0$ and $X_L^{(i)}Y_L^{(i)}$ is nonnegative), $\rho(X_L^{(i)}Y_L^{(i)}) \le \lambda_X\lambda_Y$. The even-midpoint case applies Collatz–Wielandt directly to $X_L^{(N/2)}$. $\square$

---

### Theorem 3 (Certified Upper Bounds on $\ell_3$)
By Theorems 1 and 2 together with the independently verified exact `__uint128_t` Collatz–Wielandt certificates in `certs_gz/` and 256-bit outward-rounded `flint.arb` logarithms (all verified by `verify_cert` + `verify.py`, recorded in `check_output.txt`):
1. From the rectangular quotient $L = \langle (5,0), (0,5)\rangle$ ($N=25$, $K_L \cong S_3$, $|G_L|=150$, $L_1$ girth $10$, all $13/13$ sectors $i=0,\dots,12$ certified):
   $$\ell_3 \le 0.4520095976$$
   (unrounded evaluation `0.45200959755507014320...`, reproducing the earlier reported numerical precision of Huang et al., *Épi* [22, Appendix A.4], approximately `0.452009597554483`, published rounded upward as `0.452010`, within $5.87\times 10^{-13}$; both round upward to `0.4520095976` at 10 decimal places). The concurrent result of Quantavane (12 Dec 2026) [23] likewise certifies the $5\times 5$ layer case via He's Theorem 2.1 as $\ell_3 \le \ln(86802398578601/2^{30})/25 = 0.45200959815234875\ldots \le 0.4520096$.
2. From the hexagonal Eisenstein quotient $L = \langle (9,0), (3,3)\rangle$ ($N=27$, $K_L \cong S_3$, $|G_L|=162$, $L_1$ girth $12$, all $14/14$ sectors $i=0,\dots,13$ certified):
   $$\ell_3 \le 0.4517860883.$$

This improves the earlier published upper bound of Huang et al., *Épi* [22, Appendix A.4] ($\ell_3 \le 0.452010$, 18 Oct 2026) by exactly `0.0002239117` (and Q. He's August 2026 benchmark [3, Theorem 1], $\ell_3 \le 0.452130$, by `0.0003439117`). Combined with Theorem 4 below, the cubic-lattice dimer constant is rigorously bracketed inside
$$0.4456302465 \le \ell_3 \le 0.4517860883,$$
of exact width `0.0061558418` (outward-rounded `flint.arb` ball ceiling $\le 0.0061558419$) — shrinking the earlier published rigorous bracket $[0.444775842629\ldots,\, 0.452010]$ (width $\approx 0.0072341574$) by `14.905890...%` (approximately **14.91%**, strictly $\ge 14.90\%$). Relative to the tighter concurrent Quantavane comparator (12 Dec 2026) [23], the upper gain is `0.0002235117` vs `0.4520096` (`0.0002235099` vs its exact ratio `0.45200959815234875...`, i.e. approximately `0.00022351`) and the bracket narrowing is `14.901185...%` (`14.901163...%` vs exact, approximately **14.90%**); relative to Épi's unrounded approximate value `0.452009597554483` [22, Appendix A.4], the upper gain is approximately `0.0002235093` ($\approx 0.00022351$) and the narrowing is `14.901156...%` ($\approx 14.90\%$). (For historical comparison against Q. He's `0.452130` [3] and Y. Lavi [4], width $\approx 0.0073541574$, the narrowing is `16.294397...%`, $\approx 16.29\%$.)

#### Complete Sector-by-Sector Certified Upper Bounds (`ROUND_CEILING`, 10 decimals)

| Sector $i$ | $(5,0,5)$ $|S_i^-|$ | $(5,0,5)$ $\binom{25}{i}$ | $(5,0,5)$ UB $\le$ | $(9,3,3)$ $|S_i^-|$ | $(9,3,3)$ $\binom{27}{i}$ | $(9,3,3)$ UB $\le$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 0.1787785055 | 1 | 1 | 0.1782693996 |
| 1 | 1 | 25 | 0.2365872524 | 1 | 27 | 0.2323826269 |
| 2 | 4 | 300 | 0.2806758355 | 5 | 351 | 0.2742686738 |
| 3 | 24 | 2,300 | 0.3165948296 | 28 | 2,925 | 0.3087546870 |
| 4 | 102 | 12,650 | 0.3465409015 | 128 | 17,550 | 0.3378153916 |
| 5 | 388 | 53,130 | 0.3716912173 | 536 | 80,730 | 0.3625190480 |
| 6 | 1,252 | 177,100 | 0.3927661878 | 1,912 | 296,010 | 0.3835284054 |
| 7 | 3,320 | 480,700 | 0.4102405925 | 5,612 | 888,030 | 0.4012863811 |
| 8 | 7,374 | 1,081,575 | 0.4244396020 | 13,906 | 2,220,075 | 0.4161015512 |
| 9 | 13,868 | 2,042,975 | 0.4355884367 | 29,249 | 4,686,825 | 0.4281934048 |
| 10 | 22,108 | 3,268,760 | 0.4438405312 | 52,474 | 8,436,285 | 0.4377175969 |
| 11 | 30,064 | 4,457,400 | 0.4492950876 | 80,978 | 13,037,895 | 0.4447820523 |
| 12 | 35,070 | 5,200,300 | **0.4520095976** | 107,908 | 17,383,860 | 0.4494576835 |
| 13 | — | — | — | 124,434 | 20,058,300 | **0.4517860883** |

#### Single-Sector Midpoint Comparisons (NOT claimed as all-sector bounds)

| Lattice $(a,b,d)$ | $N$ | $K_L$ | $|G_L|$ | $L_1$ girth | Sector $i$ | $|S_i^-|$ | Certified sector UB $\le$ | Note |
|---|---:|:---:|---:|---:|---:|---:|---:|---|
| $(4,0,4)$ | 16 | $S_3$ | 96 | 8 | 8 | 157 | 0.4546724564 | Reproduces He [3, Table 1] $(4,4)=0.454673$ |
| $(19,7,1)$ | 19 | $C_3$ | 57 | 10 | 9 | 1,634 | 0.4529936914 | Smaller than He $(5,4)=0.453365$ at $N=19<20$ |
| $(21,4,1)$ | 21 | $C_3$ | 63 | 10 | 10 | 5,612 | 0.4525956053 | $C_3$ quotient |
| $(14,4,2)$ | 28 | $C_3$ | 84 | 12 | 14 | 477,702 | 0.4519649916 | Even $N$ midpoint ($X=Y$); weaker than $S_3$ odd $(9,3,3)$ |

*Certification details (`verify_cert.cpp`).* Each binary `DC3L` certificate stores strictly positive `uint64_t` vectors $v^-$ (and $v^+$ when not at the midpoint of an even $N$), scaled at `scale_bits = 40` ($\max v \le 2^{40} < 2^{50}$). The independent verifier checks simplicity ($L\cap(D-D)=\{0\}$), directly verifies that every $K_L$ generator is a bijection mapping $u+D$ to $(\varphi(u)+t_\varphi)+D$ for all $u\in V_L$, verifies that the $G_L$-orbit partition covers all $\binom{N}{i}$ subsets without conflict, rejects zero entries / bad magic / wrong orbit count / truncated payloads / trailing bytes, verifies every exact `__uint128_t` output entry satisfies $< 2^{64}$ (so every cross-multiplication is $< 2^{114} < 2^{128}$, strictly overflow-free), and outputs the exact decimal rational ratios for 256-bit `flint.arb` upper-bound rounding.

*Key certificate SHA-256 digests (`certs_gz/`):*
- `lat27_s13.bin.gz`: `fed47e2531d5dfe7be6f57a2ced673704de2693d195bc5cefc59d27f8b05bc91`
- `lat25_s12.bin.gz`: `deb79f7e2d5ebed6c74b5d756bc85890440f52522c6f378d6d3447b865f37ec9`
- `lat28_s14.bin.gz`: `d37cd02338ecae08c4edeae04f5131af416bbe0b7aef1cfb0c9d0cf0ed1182b6`
- `cmp16_s8.bin.gz`: `9d54a11feab1305e95fb6415e2b0e605e5a8e7a92745edf4dce9050cd21e4793`
- `cmp19_s9.bin.gz`: `efff0bc9db51bbbe0b39730cc16ae4f2440cd1291f35b166f389260c20de42a0`
- `cmp21_s10.bin.gz`: `b23d83b2e1732f8f7362829392c4e9489c714fc4573a9a3eba090a9072fceb58`

*Finite-box cross-check:* Exact transfer-matrix counts on free-boundary boxes $Z(4,4,4)=5{,}051{,}532{,}105$ and $Z(4,4,8)=175{,}220{,}727{,}982{,}196{,}365{,}632$ match Klivans–Saldanha [12, Section 8] verbatim (and $Z(2,2,4)=121$ separately matches the small $2\times 2\times N$ transfer-matrix sequence $2, 9, 32, 121$); on small cross sections up to $21$ sites at length $72$, consecutive even-length log-ratios remain $\le 0.386 < 0.4456302465 < \ell_3$, consistent with boundary loss.

---

## Part II. Analytic Lower Bound on $\ell_3$ via 4-, 6-, and 8-Cycles

### Theorem 4 (Improved Analytic Lower Bound)
The cubic-lattice dimer constant satisfies
$$\ell_3 \ge 0.4456302465. \tag{7}$$
This strictly exceeds the previous best published lower bound of Y. Lavi [4] ($\frac{1}{2}\log\frac{3125}{1296}+\frac{47}{10000} = 0.444775842629\ldots$) by more than $+0.000854$, Csikvári [5] ($0.441075842629\ldots$) by more than $+0.004554$, and Minc–Schrijver [6, 21] ($B_0 = \frac{1}{2}\log\frac{3125}{1296} = 0.440075842629\ldots$) by more than $+0.005554$.

### Setup and Background Identities (following [4, 5])
Let $F = F_L = (\mathbb{Z}/L\mathbb{Z})^3$ be the periodic simple cubic torus for an even integer $L \ge 8$. For dimer activity $t > 0$, define the monomer–dimer partition function
$$Z_F(t) := \sum_{M\text{ matching of }F} t^{|M|}$$
and probability measure $\mathbb{P}_t(M) := t^{|M|}/Z_F(t)$. By symmetry (translations, coordinate permutations, and coordinate sign changes), the single-edge occupancy probability $q = q(t) := \mathbb{P}_t(e \in M)$ is identical for all edges $e$ of $F$, and the mean covered-vertex fraction is $p = p(t) = 6q \in (0, 1)$, defining a strictly increasing $C^1$ bijection $t \mapsto p(t)$ from $(0,\infty)$ onto $(0,1)$ with inverse $t_F(p)$.

Define the local two-edge and three-edge occupancy probabilities (independent of representative by lattice symmetry):
- $a := \mathbb{P}_t(e_1, e_2 \in M)$ for opposite edges of a coordinate plaquette, e.g. $e_1 = (0,0,0)\text{–}(1,0,0)$ and $e_2 = (0,1,0)\text{–}(1,1,0)$;
- $p_{1s} := \mathbb{P}_t(e_1, e' \in M)$ for a *straight* distance-$1$ pair, e.g. $e_1 = (0,0,0)\text{–}(1,0,0)$ and $e' = (0,1,0)\text{–}(0,2,0)$;
- $p_{1,\mathrm{stag}} := \mathbb{P}_t(e_1, e' \in M)$ for a *staggered parallel* distance-$1$ pair, e.g. $e_1 = (0,0,0)\text{–}(1,0,0)$ and $e' = (-1,1,0)\text{–}(0,1,0)$;
- $p_{1b} := \mathbb{P}_t(e_1, e' \in M)$ for a *bent* ($3$D) distance-$1$ pair, e.g. $e_1 = (0,0,0)\text{–}(1,0,0)$ and $e' = (0,1,0)\text{–}(0,1,1)$;
- $p_d := \mathbb{P}_t(e_1, e' \in M)$ for a *cube-face diagonal* parallel pair, e.g. $e_1 = (0,0,0)\text{–}(0,0,1)$ and $e' = (1,1,0)\text{–}(1,1,1)$.

Note that for any edge set $E_0$ of pairwise disjoint edges covering vertex set $V_0 = \bigsqcup_{e\in E_0} e$, we have $\mathbb{P}_t(E_0 \subseteq M) = t^{|E_0|} Z_{F - V_0}/Z_F$, so $t^{|V_0|} (Z_{F-V_0}/Z_F)^2 = \mathbb{P}_t(E_0 \subseteq M)^2$.

Put $Q := q(1-q)$ and $r := Q - t(1-p)^2$. We recall three established facts (proved in [4, 5, 10]):
1. **Entropy-gap derivative** ([4, (10)–(13)], [5, Sections 2–3]): Letting $g_F(p) := \lambda_F(p) - G_6(p)$ where $\lambda_F(p) = |V(F)|^{-1}\log Z_F(t_F(p)) - \frac{p}{2}\log t_F(p)$ and $G_6(p) = \frac{1}{2}[p\log(6/p) + (6-p)\log(1-p/6) - 2(1-p)\log(1-p)]$ (so $g_F(0)=0$, $g_F(1)=L^{-3}\log\operatorname{PM}(F_L) - B_0$ with $B_0 = \frac{1}{2}\log\frac{3125}{1296}$),
   $$g_F'(p) = -\frac{1}{2}\log\!\left(1 - \frac{r}{Q}\right). \tag{8}$$
   Substituting $p = 6q$ gives
   $$L^{-3}\log\operatorname{PM}(F_L) = B_0 + \int_0^{1/6} \Big[-3\log\!\left(1 - \frac{r(q)}{q(1-q)}\right)\Big]\,dq. \tag{9}$$
2. **Heilmann–Lieb / Csikvári path identity** ([4, (8)], [5, Lemma 2.4(c) & Proposition 2.5(c)]): For any edge $uv$ of $F$,
   $$r = \sum_{\substack{P:\, u \rightsquigarrow v \\ P \ne (uv)}} t^{|V(P)|}\left(\frac{Z_{F-V(P)}}{Z_F}\right)^2, \tag{10}$$
   summed over all simple paths $P$ from $u$ to $v$ other than the single edge $uv$. Every term is strictly positive (since $F$ is bipartite, every $u$–$v$ path has odd length). In particular $0 \le r < Q$ since $t(1-p)^2 > 0$.
3. **Coordinate bond-cut reflection principle** ([4, Lemma 2.1]): For any axis $j \in \{1,2,3\}$ and plane coordinate $c \in \mathbb{Z}$, consider the reflection $\theta(x)$ replacing $x_j$ by $2c+1 - x_j \pmod L$. The torus splits into two disjoint halves $H = \{x_j \in \{c, c-1, \dots, c-L/2+1\}\}$ and $\theta H = \{x_j \in \{c+1, c+2, \dots, c+L/2\}\}$ joined by the crossing-edge set $B$ (two parallel cuts: between $c, c+1$ and between $c+L/2, c+L/2+1$). Every edge of $B$ is fixed by $\theta$, the edges of $B$ are pairwise vertex-disjoint (as $L \ge 4$), and $\theta$ maps $F[H]$ isomorphically onto $F[\theta H]$. Conditioned on $S := M \cap B$, the residual matchings in $F[H] - V_H(S)$ and $F[\theta H] - V_{\theta H}(S)$ are independent and identically distributed under $\theta$. Writing $w_S := \mathbb{P}_t(M \cap B = S)$ and $f_S(E) := \mathbb{P}_t(E \subseteq M \mid M \cap B = S)$ for any event $E$ in $F[H]$, we obtain for all events $E_1, E_2$ in $F[H]$ and any subset $B_0 \subseteq B$:
   - **Pairwise upper bound:** $\mathbb{P}_t(E_1 \cap \theta E_2) = \sum_S w_S f_S(E_1) f_S(E_2) \le \mathbb{P}_t(E_1 \cap \theta E_1)^{1/2}\,\mathbb{P}_t(E_2 \cap \theta E_2)^{1/2}$.
   - **Constrained lower bound:** For any set $\mathcal{U}$ of configurations $S$ such that $f_S(E) = 0$ for all $S \notin \mathcal{U}$, Cauchy–Schwarz yields
     $$\mathbb{P}_t(E \cap \theta E \cap \{S\in\mathcal{U}\}) = \sum_{S\in\mathcal{U}} w_S f_S(E)^2 \ge \frac{\mathbb{P}_t(E \cap \{S\in\mathcal{U}\})^2}{\mathbb{P}_t(S\in\mathcal{U})} \tag{11}$$
     whenever $\mathbb{P}_t(S\in\mathcal{U}) > 0$.

   In particular, taking $E = \{e_1\in M\}$ and $\mathcal{U} = \{b_1, b_2 \notin S\}$ (the two crossing edges touching $e_1$) recovers Lavi's bound [4, (6)]:
   $$a(1 - 2q + a) \ge q^2 \implies a \ge a^*(q) := \frac{\sqrt{(1-2q)^2 + 4q^2} - (1-2q)}{2}. \tag{12}$$
   Notice $(a^*)'(q) = 1 + \frac{4q-1}{\sqrt{8q^2-4q+1}} > 0$ on $[0, 1/2]$ because $8q^2 - 4q + 1 - (4q-1)^2 = 4q(1-2q) > 0$ for $q\in(0,1/2)$; thus $a^*(q)$ is strictly increasing on $[0, 1/6]$.

### Lemma 1 (Two-Edge Bounds and Exact Neighbor Partition)
For every even $L \ge 8$ and every $t > 0$ (so $0 < q < 1/6$ and $0 \le r < Q = q(1-q)$):
1. $p_{1,\mathrm{stag}} \le a$ and $p_d \le a$.
2. $a + p_{1,\mathrm{stag}} + p_{1s} + 2p_{1b} \ge S(q, r) := \max\!\left(0,\; q - \frac{1}{4}\!\left((1-6q) - \frac{q(1-6q)^2}{q(1-q)-r}\right)\right)$.

*Proof.*
(1) For $p_{1,\mathrm{stag}}$, reflect across $y = \frac{1}{2}$ ($\theta_y(x,y,z)=(x,1-y,z)$): $e_1=(0,0,0)\text{–}(1,0,0)$ lies in $F[H_y]$ and $e_3=(-1,1,0)\text{–}(0,1,0)$ lies in $F[\theta_y H_y]$ with $\theta_y(e_3)=(-1,0,0)\text{–}(0,0,0)$. Both $(e_1, \theta_y e_1)$ and $(\theta_y e_3, e_3)$ are opposite-edge pairs of coordinate plaquettes, so the pairwise upper bound gives $p_{1,\mathrm{stag}} \le a^{1/2} a^{1/2} = a$. For $p_d$, reflect across $x = \frac{1}{2}$: $b_4=(0,1,0)\text{–}(0,1,1)$ lies in $F[H_x]$ and $b_2=(1,0,0)\text{–}(1,0,1)$ lies in $F[\theta_x H_x]$, and both $(b_4, \theta_x b_4)$ and $(\theta_x b_2, b_2)$ are opposite-edge plaquette pairs, giving $p_d \le a^{1/2} a^{1/2} = a$.

(2) Put $u=(0,0,0)$, $w=(0,1,0)$, and $e_1=(0,0,0)\text{–}(1,0,0)$. First partition the event $\{w \text{ uncovered}\}$ (probability $1 - p = 1 - 6q$) according to the state of its neighbor $u$:
- $u$ uncovered: probability $Z_{F-u-w}/Z_F = q/t$;
- $u$ matched to $w$: impossible;
- $u$ matched to $(0,-1,0)$: probability $\ge 0$;
- $u$ matched to one of $(\pm 1,0,0), (0,0,\pm 1)$: by symmetry fixing $u$ and $w$, these four events have equal probability $\mathbb{P}_t(w \text{ uncovered},\, e_1\in M)$.

Dropping the nonnegative $(0,-1,0)$ term yields
$$4\,\mathbb{P}_t(w \text{ uncovered},\, e_1\in M) \le (1 - 6q) - \frac{q}{t}.$$
Next partition $\{e_1 \in M\}$ (probability $q$) according to the state of $w=(0,1,0)$: $w$ cannot match $u=(0,0,0)$ (already occupied by $e_1$), and its other five neighbors $(1,1,0)$, $(-1,1,0)$, $(0,2,0)$, $(0,1,1)$, $(0,1,-1)$ contribute $a$, $p_{1,\mathrm{stag}}$, $p_{1s}$, $p_{1b}$, $p_{1b}$ respectively (verified exhaustively in `verify_lower.py`). Hence
$$a + p_{1,\mathrm{stag}} + p_{1s} + 2p_{1b} = q - \mathbb{P}_t(w \text{ uncovered},\, e_1\in M) \ge q - \frac{1}{4}\!\left((1-6q) - \frac{q}{t}\right).$$
Since $r = q(1-q) - t(1-6q)^2 < q(1-q)$, we have $1/t = (1-6q)^2 / (q(1-q) - r)$, and the LHS is manifestly nonnegative, yielding (2). $\square$

### Lemma 2 (Multi-Cycle Reflection Lower Bounds)
For every even $L \ge 8$ and every $t > 0$, define
$$d_2 := \min(1,\, 1 - 2q + a), \qquad d_3 := \min(1,\, 1 - 3q + 3a),$$
and let $d_4 := \mathbb{P}_t(b_1, b_2, b_3, b_4 \notin M)$ for the four parallel edges of a $1\times 1\times 1$ cube. Then $d_4 > 0$ satisfies $d_4^2 - (1 - 4q + 6a)d_4 + 3a^2 \le 0$ (hence $d_4 \le \min(1, \frac{B + \sqrt{B^2 - 12a^2}}{2})$ where $B = 1 - 4q + 6a$), and
$$r \ge \Phi(q; a, p_{1,\mathrm{stag}}, p_{1s}, p_{1b}) := 4a^2 + \frac{16a^4}{d_4^2} + \frac{16a^4}{d_2^2} + \frac{32p_{1,\mathrm{stag}}^4}{d_3^2} + \frac{12p_{1s}^4 + 24p_{1b}^4}{(q-a)^2} + \frac{64p_{1s}^4}{d_3^2}. \tag{13}$$

*Proof.* Fix $u=(0,0,0)$, $v=(1,0,0)$, and retain only the following disjoint subsets of distinct simple $u$–$v$ paths in (10) (all remaining terms are positive; exact counts, distinctness, matching decompositions, reflection planes, strict separation from the far cut of $F_L$ for all even $L \ge 8$, and crossing-edge pair types are independently verified by exhaustive enumeration in `verify_lower.py`):

1. **$4$ three-edge paths ($4$-cycles):** the four plaquettes containing $uv$. Each vertex set splits into two opposite plaquette edges, contributing $a^2$ each, total $4a^2$.

2. **$36$ five-edge paths ($6$-cycles) out of $44$ total** (dropping the $8$ chair cycles):
   - $12$ planar $1\times 2$ rectangles (`6cyc_str`): each admits a coordinate reflection $\theta$ fixing one matching edge $e_{\mathrm{fix}} \in B$ and swapping the other two $e_1 \in F[H]$ and $e_3 = \theta(e_1) \in F[\theta H]$, where $(e_1, e_{\mathrm{fix}})$ is of class $p_{1s}$ and $e_{\mathrm{fix}}$ shares a coordinate plaquette with a crossing edge $b_1 \in B$ touching $e_1$. Applying (11) with $E = \{e_1\in M\}$ and $\mathcal{U} = \{e_{\mathrm{fix}}\in S,\, b_1,b_2\notin S\}$ gives $\mathbb{P}_t(e_1,e_{\mathrm{fix}},e_3\in M) \ge p_{1s}^2 / \mathbb{P}_t(S\in\mathcal{U})$. By inclusion–exclusion, $\mathbb{P}_t(e_{\mathrm{fix}}\in M,\, b_1,b_2\notin M) = q - \mathbb{P}_t(e_{\mathrm{fix}},b_1\in M) - \mathbb{P}_t(e_{\mathrm{fix}},b_2\in M) + \mathbb{P}_t(e_{\mathrm{fix}},b_1,b_2\in M) \le q - a$, because $\mathbb{P}_t(e_{\mathrm{fix}},b_1\in M)=a$ and $\mathbb{P}_t(e_{\mathrm{fix}},b_1,b_2\in M) \le \mathbb{P}_t(e_{\mathrm{fix}},b_2\in M)$. (Note $q > a$ since $a$ is a proper sub-event of $\{e_1\in M\}$.) Hence each contributes $\ge p_{1s}^4/(q-a)^2$, total $12 p_{1s}^4/(q-a)^2$.
   - $24$ bent $3$D $6$-cycles (`6cyc_bent`): identical argument with $(e_1, e_{\mathrm{fix}})$ of class $p_{1b}$ and $e_{\mathrm{fix}}$ sharing a plaquette with a crossing edge touching $e_1$, yielding total $24 p_{1b}^4/(q-a)^2$.

3. **$128$ seven-edge paths ($8$-cycles) out of $552$ total in $\mathbb{Z}^3$** (and on $F_L$ for every even $L \ge 10$; on $F_8$ there are $553$, with the additional non-contractible wrap-around $8$-cycle along the $x$-axis dropped as positive; dropping $424$ in $\mathbb{Z}^3$, $425$ on $F_8$): each admits a coordinate reflection $\theta$ (with coordinate span $\le 3$, strictly separated from the far cut for every even $L \ge 8$) splitting a perfect matching of $V(P)$ into two edges $\{e_1, e_2\} \subset F[H]$ and $\{\theta e_1, \theta e_2\} \subset F[\theta H]$, with no fixed edges in $B$:
   - $16$ cube $8$-cycles (`8cyc_plaq1`): $(e_1,e_2)$ is a plaquette pair (prob $a$), and the $4$ crossing edges $b_1,\dots,b_4 \in B$ touching $\{e_1,e_2\}$ form a $1\times 1$ square ($4$ plaquette pairs of prob $a$ and $2$ diagonal pairs of prob $p_d \le a$ by Lemma 1(1)). Applying (11) gives $c_4 := \mathbb{P}_t(e_1,e_2,\theta e_1,\theta e_2\in M) \ge a^2 / d_4$, contributing $16 a^4/d_4^2$. Moreover, by symmetry and inclusion–exclusion,
     $$d_4 = 1 - 4q + 4a + 2p_d - 4c_3 + c_4 \le 1 - 4q + 6a - 3c_4 \le 1 - 4q + 6a - \frac{3a^2}{d_4},$$
     where $c_3 = \mathbb{P}_t(b_1,b_2,b_3\in M) \ge c_4$ trivially. Multiplying by $d_4 > 0$ gives $d_4^2 - (1-4q+6a)d_4 + 3a^2 \le 0$.
   - $16$ planar $3\times 1$ rectangle $8$-cycles (`8cyc_plaq3`): $(e_1,e_2)$ is a plaquette pair (prob $a$), and exactly $2$ crossing edges $b_1,b_2\in B$ touch $\{e_1,e_2\}$ (forming a plaquette pair, so $\mathbb{P}_t(b_1,b_2\notin M) = 1 - 2q + a = d_2$, as $1-2q+a \le 1$). Applying (11) gives $\ge a^2/d_2$, total $16 a^4/d_2^2$.
   - $32$ staggered $8$-cycles (`8cyc_stag1`): $(e_1,e_2)$ is of class $p_{1,\mathrm{stag}}$, and the crossing edges touching $\{e_1,e_2\}$ contain a $3$-subset $\{b_1,b_2,b_3\}$ with $2$ plaquette pairs and $1$ diagonal pair. By Bonferroni's inequality and Lemma 1(1), $\mathbb{P}_t(B_{\mathrm{touch}}\cap M=\emptyset) \le \mathbb{P}_t(b_1,b_2,b_3\notin M) \le 1 - 3q + 2a + p_d \le 1 - 3q + 3a$, and trivially $\le 1$, so $\le d_3$. Applying (11) gives total $32 p_{1,\mathrm{stag}}^4/d_3^2$.
   - $64$ straight $8$-cycles (`8cyc_str1`): identical argument with $(e_1,e_2)$ of class $p_{1s}$, yielding total $64 p_{1s}^4/d_3^2$.

Summing all terms gives (13). $\square$

### Proof of Theorem 4 (Certified Interval Minimization & Integration)
For any $q \in (0, 1/6)$ and $r_0 \in [0, Q)$, define $F(q, r_0)$ as the infimum of $\Phi(q; a, z, x, y)$ in (13) over all $(a, z, x, y)$ with $a^*(q) \le a < q$, $0 \le z \le a$, $x, y \ge 0$, and $a + z + x + 2y \ge S(q, r_0)$. (Here $d_4$ is replaced by its valid upper bound $\min(1, \frac{B+\sqrt{B^2-12a^2}}{2})$ when $B^2 - 12a^2 \ge 0$; points with $B^2-12a^2 < 0$ are infeasible.)

1. **Exact elimination of $(x, y)$ and $z$.** For fixed $(q, r_0, a)$, set $R := \max(0, S(q, r_0) - a)$, $\alpha := \frac{12}{(q-a)^2} + \frac{64}{d_3^2} > 0$, $\beta := \frac{24}{(q-a)^2} > 0$, and $\delta := \frac{32}{d_3^2} > 0$. For any $x, y \ge 0$ with $x + 2y \ge T := \max(0, R - z)$, Hölder's inequality with exponents $(4, 4/3)$ yields
   $$T \le x + 2y = (\alpha^{1/4}x)\alpha^{-1/4} + (\beta^{1/4}y)(2\beta^{-1/4}) \le (\alpha x^4 + \beta y^4)^{1/4}\big(\alpha^{-1/3} + 2^{4/3}\beta^{-1/3}\big)^{3/4},$$
   hence $\alpha x^4 + \beta y^4 \ge \gamma T^4$ where $\gamma := (\alpha^{-1/3} + 2^{4/3}\beta^{-1/3})^{-3} > 0$ (strictly increasing in $\alpha$ and $\beta$). Next, for $z \in [0, a]$, the strictly convex function $h(z) = \delta z^4 + \gamma (R - z)_+^4$ achieves its unconstrained global minimum on $[0, R]$ at $z^* = \frac{\gamma^{1/3}}{\delta^{1/3}+\gamma^{1/3}} R$ with value $\frac{\delta\gamma}{(\delta^{1/3}+\gamma^{1/3})^3} R^4$; if $z^* > a$, then $h$ is strictly decreasing on $[0, a]$ and attains its minimum on $[0, a]$ at $z = a$, giving $\delta a^4 + \gamma (R - a)_+^4$.

2. **Monotone fixed-point iteration.** By (12) and Lemmas 1–2, for every $q \in (0, 1/6)$ the true $r(q)$ satisfies $r(q) \ge r_0(q) := 4a^*(q)^2$ and $r(q) \ge F(q, r(q))$. Because $S(q, r_0)$ is non-decreasing in $r_0$, shrinking the feasible set implies $F(q, r_0)$ is non-decreasing in $r_0$. By induction, the sequence $r_{m+1}(q) := \max(r_m(q), F(q, r_m(q)))$ satisfies $r(q) \ge r_m(q)$ for every $m \ge 0$.

3. **Certified `flint.arb` interval enclosure.** In `verify_lower.py`, $(0, 1/6]$ is partitioned into $n_q = 4000$ uniform subintervals $[q_{\mathrm{lo}}, q_{\mathrm{hi}}]$ of width $dq = \frac{1}{6\cdot 4000}$ (dropping $i=0$ where the integrand is $\ge 0$). On each subinterval $[q_{\mathrm{lo}}, q_{\mathrm{hi}}]$, $n_{\mathrm{fp}} = 4$ fixed-point iterations compute a certified lower bound $r_{\mathrm{lo}} \le r(q)$ by covering $a \in [a^*(q_{\mathrm{lo}}), a_{\mathrm{cut}}]$ with $n_a = 96$ subintervals $[a_{\mathrm{lo}}, a_{\mathrm{hi}}]$ (using the monotone worst-case endpoints $d_{2,\mathrm{hi}}$, $d_{3,\mathrm{hi}}$, $B_{\mathrm{hi}} = 1-4q_{\mathrm{lo}}+6a_{\mathrm{hi}}$, $d_{4,\mathrm{hi}} = \min(1, \frac{B_{\mathrm{hi}}+\sqrt{B_{\mathrm{hi}}^2-12a_{\mathrm{lo}}^2}}{2})$, $q_{\mathrm{hi}}-a_{\mathrm{lo}}$, and $S_{\mathrm{lo}} = \inf_{q\in[q_{\mathrm{lo}},q_{\mathrm{hi}}]} S(q, r_{\mathrm{lo}})$ evaluated directly in 256-bit `flint.arb`), while the tail $a \in [a_{\mathrm{cut}}, q)$ trivially satisfies $\Phi \ge 4a^2 \ge 4a_{\mathrm{cut}}^2$. (Any $a$-cell with $B_{\mathrm{hi}}^2 - 12a_{\mathrm{lo}}^2 < 0$ strictly in `arb` is provably infeasible and skipped.) All denominators are certified strictly positive (`min(Q_hi - r_lo) = 8.332639e-05 > 0`). Since $Q(q) = q(1-q) \le Q(q_{\mathrm{hi}})$ on $[0, 1/6]$, summing $dq_{\mathrm{lo}} \cdot \mathrm{lower}(-3\log(1 - r_{\mathrm{lo}}/Q(q_{\mathrm{hi}})))$ yields the certified 256-bit bounds (uniform in every even $L \ge 8$):
   $$B_0 \ge 0.4400758426, \qquad J \ge 0.0055544039, \qquad L^{-3}\log\operatorname{PM}(F_L) \ge 0.4456302465.$$
   Letting $L\to\infty$ through even integers and applying Friedland–Peled [2, Theorem 4.1 and (4.7)] yields $\ell_3 \ge 0.4456302465$. $\square$

*(Sanity note: the exact same integrator reproduces Lavi's $4$-cycle-only integral with exact $a^*(q)$ as $J_{\mathrm{Lavi}} \ge 0.0047649374$, giving $\ell_3 \ge 0.4448407801$, consistent with Lavi's closed-form polynomial bound $0.444775842629\ldots$ [4].)*

---

## References

*(References [1]–[12] and [21] are cited in the proofs; [13]–[20] provide background and context for PC-8146, prior upper bounds, and non-rigorous numerical estimates; [22]–[23] record the October 2026 published upper-bound record and the concurrent December 2026 result.)*

1. J. M. Hammersley, *Existence theorems and Monte Carlo methods for the monomer-dimer problem*, in *Research Papers in Statistics: Festschrift for J. Neyman*, Wiley (1966), 125–146.
2. S. Friedland and U. N. Peled, *Theory of computation of multidimensional entropy with an application to the monomer–dimer problem*, Adv. Appl. Math. 34(3), 486–522 (2005). `doi:10.1016/j.aam.2004.08.005`, `arXiv:math/0402009`.
3. Q. He, *A new upper bound on the dimer constant of $\mathbb{Z}^3$*, `arXiv:2607.28810v2` (11 Aug 2026; v1: 30 Jul 2026).
4. Y. Lavi, *An analytic lower bound for the cubic-lattice dimer constant*, preprint (6 Oct 2026), `https://yair-lavi.com/publications/analytic-cubic-dimer-lower-bound/paper.pdf`.
5. P. Csikvári, *Matchings in vertex-transitive bipartite graphs*, Israel J. Math. 215(1), 99–134 (2016). `doi:10.1007/s11856-016-1375-9`.
6. A. Schrijver, *Counting 1-factors in regular bipartite graphs*, J. Combin. Theory Ser. B 72(1), 122–135 (1998). `doi:10.1006/jctb.1997.1798`.
7. R. A. Horn and C. R. Johnson, *Matrix Analysis*, 2nd ed., Cambridge University Press (2012).
8. P. Csikvári, *Lower matching conjecture, and a new proof of Schrijver's and Gurvits's theorems*, J. Eur. Math. Soc. 19(6), 1811–1844 (2017). `doi:10.4171/JEMS/706`, `arXiv:1406.0766v4`.
9. P. H. Lundow, *Compression of transfer matrices*, Discrete Math. 231(1–3), 321–329 (2001). `doi:10.1016/S0012-365X(00)00329-0`.
10. O. J. Heilmann and E. H. Lieb, *Theory of monomer-dimer systems*, Commun. Math. Phys. 25, 190–232 (1972). `doi:10.1007/BF01877590`.
11. I. Pak, *Complexity problems in enumerative combinatorics*, Proc. ICM 2018, `arXiv:1803.06636`.
12. C. J. Klivans and N. Saldanha, *Domino tilings beyond 2D*, Surveys in Combinatorics 2026 (preprint `arXiv:2507.22625`, Jul 2025).
13. M. Loebl, *On the dimer problem and the Ising problem in finite 3-dimensional lattices*, Electron. J. Combin. 9, #R30 (2002). `doi:10.37236/1646`.
14. M. Loebl and L. Zdeborová, *The 3D dimer and Ising problems revisited*, Eur. J. Combin. 29(4), 966–978 (2008). `doi:10.1016/j.ejc.2007.11.013`.
15. H. Narumi, H. Kita, and H. Hosoya, *Expressions for the perfect matching numbers of cubic $l\times m\times n$ lattices and their asymptotic values*, J. Math. Chem. 20(1), 67–77 (1996). `doi:10.1007/BF01165156`.
16. N. C. Saldanha, *Domino tilings of cylinders: connected components under flips and normal distribution of the twist*, Electron. J. Combin. 28(1), #P1.28 (2021). `doi:10.37236/9779`, `arXiv:2007.09500`.
17. Y. Huh and S. Oh, *Dense dimer packings in the 3D cubic lattice*, Physica Scripta 101(13), 135206 (2026). `doi:10.1088/1402-4896/ae5605`.
18. M. Ciucu, *An improved upper bound for the 3-dimensional dimer problem*, Duke Math. J. 94(1), 1–11 (1998). `doi:10.1215/S0012-7094-98-09401-7`.
19. L. Vanderstraeten, B. Vanhecke, and F. Verstraete, *Residual entropies for three-dimensional frustrated spin systems with tensor networks*, Phys. Rev. E 98(4), 042145 (2018). `doi:10.1103/PhysRevE.98.042145`.
20. T. Otsuka and Y. Akutsu, *Residual entropy of the cubic dimer model: The higher order tensor renormalization group approach*, J. Phys. Soc. Jpn. 91(5), 055003 (2022). `doi:10.7566/JPSJ.91.055003`.
21. H. Minc, *Theory of permanents 1978–1981*, Linear and Multilinear Algebra 12(4), 227–263 (1983). `doi:10.1080/03081088308817488`.
22. Y. Huang, Z. Xu, X. Luo, Z. Liu, L. Li, Y. Wang, P. Song, E. G. Ramos, E. Xie, O. Isayev, P. Liang, N. Dziri, H. Sun, J. Gao, Y. Liu, M. Sra, X. Zhang, A. Pentland, and Z. Chen, *Épi: Towards a Persistent, Self-Improving Agent for Autonomous Research*, `arXiv:2610.24944v1` (18 Oct 2026), Appendix A.4 ("Dimer Entropy in Three Dimensions").
23. A. Canli (Quantavane), *A new upper bound on the dimer constant of the cubic lattice: $\ell_3 \le 0.4520096$*, concurrent result dated 12 Dec 2026, `https://quantavane.com/results/new/dimer-constant-z3-0-4520096/` (code, logs, and certificate linked to `https://github.com/arhancanli/quantavane-physics-constants`; not peer reviewed; not a formal Lean proof).
