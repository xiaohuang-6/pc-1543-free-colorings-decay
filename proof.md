# Proofs for PC-1543 Partial Results

> **Problem (`PC-1543` / `PC-001543`).** Fix an integer maximum degree $\Delta \ge 2$ and let $q = \Delta + 1$. Does there exist a sequence $(\varepsilon_r)_{r \ge 1}$ depending only on $\Delta$ with $\lim_{r \to \infty} \varepsilon_r = 0$ such that for every finite graph $G$ of maximum degree at most $\Delta$, every pair of vertices $x, y$ at graph distance $r$, and a uniformly random proper $q$-coloring $f$ of $G$,
> $$\left|\mathbb{P}(f(x) = f(y)) - \frac{1}{q}\right| \le \varepsilon_r?$$

**Scope statement.** This document proves a **partial result** on `PC-1543`. The unrestricted question for general bounded-degree graphs with $\Delta \ge 4$ remains strictly **open**. We explicitly build on and credit the earlier accepted submission **`PCR-4713`** (OpenRSI issue `#4713`, Qingyun Qian and Huai-Ming Yu, December 2026) and Peled–Spinka (`arXiv:2001.11566v2`, restating Jeff Kahn's Oberwolfach 2017 p. 76 Question (5)).

---

## Theorem 1 — Exact Signed Kempe-Connectivity Identity, Bipartite Sign Law, and Optimal $(q-1)$ Prefactor

*(Note: The Kempe-switching representation is standard in statistical physics of zero-temperature Potts/coloring models, e.g., Ferreira–Sokal 1999 Appendix A and Peled–Spinka `arXiv:2001.11566v2` p. 48. We record it here as an exact baseline that also sharpens the two-point prefactor of `PCR-4713` from $2q$ to $q - 1$.)*

**Statement.** Let $G = (V, E)$ be any finite graph admitting proper $q$-colorings ($q \ge 2$), let $x, y \in V$, and let $a, b \in \{1, \dots, q\}$ be distinct colors. Write $K_{a,b}(x; f)$ for the connected component of $x$ in the induced subgraph $f^{-1}(\{a, b\})$, and let $\rho(x, y) := \mathbb{P}(f(x) = f(y)) - \frac{1}{q}$. Then:

1. **Exact signed Kempe identity:**
   $$\rho(x, y) = \frac{q - 1}{q}\Big[\mathbb{P}\big(y \in K_{a,b}(x; f),\, f(y) = a \mid f(x) = a\big) - \mathbb{P}\big(y \in K_{a,b}(x; f),\, f(y) = b \mid f(x) = a\big)\Big].$$
   Because $f^{-1}(\{a,b\})$ is properly 2-colored by $f$, the event $f(y)=a$ (resp. $f(y)=b$) inside $\{y \in K_{a,b}(x;f), f(x)=a\}$ coincides with even (resp. odd) graph distance between $x$ and $y$ inside $K_{a,b}(x; f)$.

2. **Exact bipartite sign law:** If $G$ is bipartite, then $\rho(x, y) \ge 0$ when $x$ and $y$ lie in the same bipartition class, and $\rho(x, y) \le 0$ when they lie in opposite classes.

3. **Sharp induced-path bound (prefactor $q - 1$ vs. $2q$ in `PCR-4713`):** If $\operatorname{dist}_G(x, y) = r \ge 1$ and $\mathcal{P}_r^{\mathrm{ind}}(x)$ denotes the set of induced paths of length $r$ ($r+1$ vertices) starting at $x$, then
   $$|\rho(x, y)| \le (q - 1)\sum_{P \in \mathcal{P}_r^{\mathrm{ind}}(x)} \mathbb{P}\big(f(P) = \sigma_{a,b}\big),$$
   where $\sigma_{a,b} = (a, b, a, b, \dots)$ is the **unique** alternating string starting with $a$. Compared with `PCR-4713`'s prefactor $2q$, this improves the prefactor by $\frac{2q}{q-1}$ ($8/3$ at $q = 4$, $5/2$ at $q = 5$).

4. **Exact two-point divergence equivalence:** Under free-boundary color symmetry,
   $$d_{\mathrm{TV}}\!\big(\mathcal{L}(f(x), f(y)),\, \mathrm{Unif}([q])^{\otimes 2}\big) = d_{\mathrm{TV}}\!\big(\mathcal{L}(f(y) \mid f(x) = a),\, \mathrm{Unif}([q])\big) = |\rho(x, y)|,$$
   $$\chi^2\!\big(\mathcal{L}(f(x), f(y)) \,\|\, \mathrm{Unif}([q])^{\otimes 2}\big) = \frac{q^2}{q - 1}\,\rho(x, y)^2,$$
   and for indicator vectors $X_v = (\mathbf{1}\{f(v)=c\})_{c=1}^q$, $\mathrm{Cov}(X_x, X_y) = \frac{\rho(x, y)}{q - 1}(I_q - \frac{1}{q} J_q)$.

**Proof.** Let $\tau_{a,b}^x$ swap colors $a$ and $b$ on $K_{a,b}(x; f)$ and leave all other vertices fixed. Because no vertex in $K_{a,b}(x; f)$ is adjacent to a vertex outside $K_{a,b}(x; f)$ colored $a$ or $b$, $\tau_{a,b}^x$ is a measure-preserving involution mapping $\{f(x)=a\}$ bijectively onto $\{f(x)=b\}$. Restricting to $\{f(x)=a, f(y)=b\}$: on $\{y \notin K_{a,b}(x;f)\}$ the image is $\{f(x)=b, f(y)=b\}$, and on $\{y \in K_{a,b}(x;f)\}$ the image is $\{f(x)=b, f(y)=a\}$. Subtracting the common measure of $\{y \notin K_{a,b}(x;f), f(x)=b, f(y)=b\} \cong \{y \notin K_{a,b}(x;f), f(x)=a, f(y)=b\}$ from $\mathbb{P}(f(x)=b, f(y)=b) - \mathbb{P}(f(x)=a, f(y)=b)$ yields
$$\mathbb{P}(f(x)=b, f(y)=b) - \mathbb{P}(f(x)=a, f(y)=b) = \mathbb{P}(y \in K_{a,b}(x;f), f(x)=b, f(y)=b) - \mathbb{P}(y \in K_{a,b}(x;f), f(x)=a, f(y)=b).$$
By color symmetry, $\mathbb{P}(f(x)=c)=1/q$, $\mathbb{P}(f(y)=b \mid f(x)=b)=\mathbb{P}(f(x)=f(y))$, and $\mathbb{P}(f(y)=b \mid f(x)=a) = \frac{1 - \mathbb{P}(f(x)=f(y))}{q - 1}$. Multiplying by $q$ and noting $\mathbb{P}(f(x)=f(y)) - \frac{1-\mathbb{P}(f(x)=f(y))}{q-1} = \frac{q}{q-1}\rho(x,y)$ gives (1) (after applying $\tau_{a,b}^x$ to identify $\mathbb{P}(y \in K_{a,b}(x;f), f(y)=b \mid f(x)=b) = \mathbb{P}(y \in K_{a,b}(x;f), f(y)=a \mid f(x)=a)$).

Part (2) follows immediately because every path in a bipartite graph between same-side vertices has even length and between opposite-side vertices has odd length.

For (3), $|\rho(x, y)| \le \frac{q-1}{q}\,\mathbb{P}(y \in K_{a,b}(x;f) \mid f(x)=a) = (q-1)\,\mathbb{P}(y \in K_{a,b}(x;f), f(x)=a)$. On $\{y \in K_{a,b}(x;f), f(x)=a\}$, a shortest path $Q$ from $x$ to $y$ inside $K_{a,b}(x;f)$ has length $\ge r$ and is induced in $G$: two vertices of the same color cannot be adjacent because $f$ is proper, and two vertices of opposite colors cannot form a chord because both lie in $f^{-1}(\{a,b\})$ and such an edge would shorten $Q$. Its first $r$ edges form an induced path $P \in \mathcal{P}_r^{\mathrm{ind}}(x)$ on which $f(P) = \sigma_{a,b}$ uniquely (since $f(x)=a$). A union bound gives (3).

Part (4) follows by direct summation over the $q$ diagonal pairs (each with mass $\frac{1}{q^2} + \frac{\rho}{q}$) and $q(q-1)$ off-diagonal pairs (each with mass $\frac{1}{q^2} - \frac{\rho}{q(q-1)}$). $\square$

*Verification:* `scripts/prove_theorem_1.py` (SymPy + 80-dps Arb + exact enumeration across 8 graphs including `dreidel_9`, `K_4`, `K_{3,3}`, `cube_Q3`, `diamond_chain_8`, `C_5`, `C_6`, `P_5`), independently verified in `cpp/verify_pc1543.cpp` with zero integer residual.

---

## Theorem 2 — Sharper Uniform Induced-Path Decay Bounds Beyond `PCR-4713`

Let $\Delta \ge 3$, $q = \Delta + 1$, and let $P = (v_1, \dots, v_m)$ ($m \ge 2$) be an induced path in a finite graph $G$ of maximum degree at most $\Delta$. Write $H = G \setminus P$, $S_i = N_G(v_i) \setminus P$ (so $|S_i| \le q - 3$ for interior sites $2 \le i \le m - 1$, and $|S_1|, |S_m| \le q - 2$), and for a uniform proper $q$-coloring $f$ of $H$, let $L_i = \{1, \dots, q\} \setminus f(S_i)$ and let $Z = Z(f)$ count proper list colorings of $P$ from $(L_1, \dots, L_m)$. As established in `PCR-4713`, double counting gives $\mathbb{P}_G(f(P) = \sigma) \le 1/\mathbb{E}_H[Z] \le \exp(-\mathbb{E}_H[\log Z])$ for every prescribed color string $\sigma \in [q]^m$.

We introduce four structural improvements over `PCR-4713` (Qian & Yu, 2026):
1. **Sharp prefix-ratio bounds (Lemma 2.1):** For interior $|L_i| = l \ge 3$, $p_i(c) \ge \frac{1}{2l - 1}$ (improving $\frac{1}{2l}$), giving $Z_i / Z_{i-1} \ge \frac{11}{5}$ when $|L_{i-1}| = |L_i| = 3$ and $L_{i-1} \ne L_i$, $\ge \frac{15}{7}$ when $|L_{i-1}| = 4, |L_i| = 3$, and $\ge \frac{9}{4}$ when $|L_{i-1}| \ge 5, |L_i| = 3$ (all improving `PCR-4713`'s $17/8 = 2.125$).
2. **Contracting run-length intervals (Lemma 2.2):** Across $k$ consecutive identical triples ending at interior site $i$, $p_i(c) \in [L_k, U_k]$ with $L_1 = 1/5, U_1 = 1/2$ and $(L_{k+1}, U_{k+1}) = ((1 - U_k)/2, (1 - L_k)/2)$, giving $[1/4, 2/5]$ ($k=2$), $[3/10, 3/8]$ ($k=3$), and $[5/16, 7/20]$ (all $k \ge 4$).
3. **Multi-neighbor resampling degree & concavity sum (Lemma 2.3):** When transitioning between adjacent maximal equal-set runs $R_{k-1}$ (length $a$, set $A$) and $R_k$ (length $b$, set $B \ne A$), a vertex $w \in B \setminus A$ has at least $b + 1$ available colors (not merely $2$), and a vertex $x \in A \setminus B$ has at least $a + 1$. When $b \ge a$ and $|C(w)| = b + 1$, necessarily $\deg_P(w) = b$, so $w$ has no neighbor on $P$ outside $R_k$; thus $p_{\mathrm{end}(k-1)}$ is completely fixed when resampling $w$, enabling an exact concavity minimum of $\sum_{c \in L_{\mathrm{end}(k-1)}} \ln(1 + p_{\mathrm{end}(k-1)}(c)/2)$ over the polytope $[3/10, 3/8]^3 \cap \{\sum p_c = 1\}$.
4. **Telescoped surplus shifting & exact potential amortization:** Define $g_i := \ln\frac{Z_i}{2 Z_{i-1}} \ge 0$, $\alpha := \frac{1}{4}\ln\frac{3}{2}$, and the shifted surplus
   $$h_i := g_i - \alpha\,\mathbf{1}\{|L_i| \ge 4\} + \alpha\,\mathbf{1}\{|L_{i-1}| \ge 4\} \quad (2 \le i \le m - 1).$$
   Then $h_i \ge 0$ always, $\sum_{i=2}^{m-1} g_i \ge \sum_{i=2}^{m-1} h_i - \alpha$, and whenever $|L_i| \ge 4$ we have $h_i \ge 3\alpha$, while whenever $|L_i| = 3$ and $|L_{i-1}| \ge 4$ we have $h_i \ge \ln(15/14) + \alpha \approx 0.170359$.

### Lemma 2.1 (Sharp prefix inequalities)
Write $Z_i$ for the number of proper list colorings of $(v_1, \dots, v_i)$ and $p_i(c)$ for the uniform final-color probability on $v_i$. For $i = 1$, $|L_1| \ge 2$ implies $p_1(c) \le 1/2$. For every interior $i \ge 2$, $|L_i| = l \ge 3$, $Z_i / Z_{i-1} = l - p_{i-1}(L_i) \ge l - 1 \ge 2$, and for $c \in L_i$,
$$p_i(c) = \frac{1 - p_{i-1}(c)}{l - p_{i-1}(L_i)}.$$
By induction $p_{i-1}(c) \le 1/2$ (since $1 - p_{i-1}(c) \le 1$ and $l - p_{i-1}(L_i) \ge 2$). Because $p_{i-1}(L_i) \ge p_{i-1}(c) =: x \in [0, 1/2]$, the fraction is minimized at $p_{i-1}(L_i) = x$, where $\frac{1 - x}{l - x} = 1 - \frac{l-1}{l-x}$ is strictly decreasing in $x$; hence $p_i(c) \ge \frac{1 - 1/2}{l - 1/2} = \frac{1}{2l - 1}$.

For $|L_i| = 3$ and $L_{i-1} \ne L_i$ with $|L_{i-1}| = l \ge 3$, let $A = L_{i-1} \setminus L_i$ (size $a = |A| \ge \max(1, l - 3)$). Then $Z_i / Z_{i-1} = 2 + p_{i-1}(A)$:
- If $l = 3$: $a \ge 1 \implies p_{i-1}(A) \ge 1/5 \implies Z_i / Z_{i-1} \ge 11/5$.
- If $l = 4$: $a \ge 1 \implies p_{i-1}(A) \ge 1/7 \implies Z_i / Z_{i-1} \ge 15/7$.
- If $l \ge 5$: $p_{i-1}(A) = \frac{a - s_A}{l - s_L} \ge \frac{a - s_A}{l - s_A}$ where $s_A = p_{i-2}(A) \le s_L = p_{i-2}(L_{i-1}) \le 1$. Since $\frac{a - s}{l - s}$ decreases in $s$, setting $s = 1$ and $a = l - 3$ gives $p_{i-1}(A) \ge \frac{l - 4}{l - 1} \ge \frac{1}{4} \implies Z_i / Z_{i-1} \ge 9/4$. $\square$

### Lemma 2.2 (Run-length probability interval contraction)
Suppose $L_s, L_{s+1}, \dots, L_{s+k-1}$ are identical triples (with $s \ge 2$). By Lemma 2.1, $p_s(c) \in [1/5, 1/2] =: [L_1, U_1]$ for all $c \in L_s$. For each $j \ge 1$, since $L_{s+j} = L_{s+j-1}$, $p_{s+j-1}(L_{s+j}) = 1$, so $Z_{s+j}/Z_{s+j-1} = 2$ and $p_{s+j}(c) = \frac{1 - p_{s+j-1}(c)}{2}$. Thus $p_{s+k-1}(c) \in [L_k, U_k]$ with:
- $k = 1$: $[1/5,\, 1/2]$,
- $k = 2$: $[1/4,\, 2/5]$,
- $k = 3$: $[3/10,\, 3/8]$,
- $k = 4$: $[5/16,\, 7/20]$,
- $k = 5$: $[13/40,\, 11/32] \subset [5/16,\, 7/20]$, so by induction $[L_k, U_k] \subset [5/16,\, 7/20]$ for all $k \ge 4$. $\square$

### Theorem 2A (General bounded-degree graphs, $\Delta \ge 3$)
For every finite graph $G$ of maximum degree $\Delta \ge 3$, $q = \Delta + 1$, every induced path $P = (v_1, \dots, v_m)$ ($m \ge 2$), and every color string $\sigma \in [q]^m$,
$$\mathbb{P}(f(P) = \sigma) \le C_{\mathrm{gen}}\,2^{1-m}\left(\frac{40641}{25600}\right)^{-(m-5)/12}, \qquad C_{\mathrm{gen}} = \left(\frac{3}{2}\right)^{1/4} e^{1/40} \approx 1.13470.$$
Setting $r_{\mathrm{gen}} := \frac{1}{12}\ln\frac{40641}{25600} \approx 0.0385154215$ and $\beta_{\mathrm{gen}} := 2\left(\frac{40641}{25600}\right)^{1/12} \approx 2.0785335105$:
- Compared with `PCR-4713`'s general bound ($\beta = 2(17/16)^{1/6} \approx 2.0203106449$, rate $\approx 0.01010410$), the exponential rate is **$3.812\times$ larger**, and $\beta_{\mathrm{gen}}$ even surpasses `PCR-4713`'s *triangle-free* threshold ($2.0615528128$).
- By Theorem 1, whenever $\sup_{x \in V} |\mathcal{P}_r^{\mathrm{ind}}(x)| \le C\mu^r$ uniformly with $\mu < \beta_{\mathrm{gen}}$, the Kempe radius tail and free two-point correlation satisfy $|\rho(x, y)| \le (q-1) C_{\mathrm{gen}} (\beta_{\mathrm{gen}}/2)^4 C (\mu/\beta_{\mathrm{gen}})^r$.

**Proof.** For $m \in \{2, 3, 4\}$, $\mathbb{E}[\log Z] \ge (m-1)\ln 2$ already yields the bound since $C_{\mathrm{gen}} > 1$ and $(40641/25600)^{-(m-5)/12} > 1$. Assume $m \ge 5$, and partition the interior $\{2, \dots, m - 1\}$ into maximal consecutive runs $R_1, \dots, R_K$ with equal off-path neighbor sets $A_1, \dots, A_K$ ($A_k \ne A_{k-1}$) and lengths $b_1, \dots, b_K$. Let $\tau(b) := \min(b, 4)$, and assign rational potentials $\Phi(1) = \frac{1}{40}$, $\Phi(2) = \frac{1}{1000}$, $\Phi(3) = 0$, $\Phi(4) = 0$.

- **Long runs ($b_k \ge 4$):** Either $|A_k| < q - 3$ (so $|L_j| \ge 4$ always) or $|A_k| = q - 3 \ge 1$. In the latter case, pick $w \in A_k$ and condition on $f|_{H \setminus \{w\}}$: $w$ has at least $b_k + 1$ available colors, at most $4$ of which avoid the $q - 4$ colors of a rainbow $f(A_k \setminus \{w\})$. Thus $f(A_k)$ fails to be rainbow with probability $\ge \frac{b_k - 3}{b_k + 1}$. On that event, telescoping gives $\sum_{j \in R_k} h_j \ge b_k \ln(3/2) - \alpha \ge b_k \cdot \frac{15}{16}\ln(3/2)$. Multiplying by $\frac{b_k - 3}{b_k + 1} \ge \frac{1}{5}$ yields $\mathbb{E}[\sum_{j \in R_k} h_j] \ge b_k \cdot \frac{3}{16}\ln\frac{3}{2} \approx 0.076025\,b_k$. Since $4(\frac{3}{16}\ln\frac{3}{2} - r_{\mathrm{gen}}) + \Phi(\tau(b_{k-1})) - \Phi(4) > 0$, every long run satisfies $\mathbb{E}[\sum_{j \in R_k} h_j] + \Phi(\tau(b_{k-1})) - \Phi(\tau(b_k)) \ge b_k r_{\mathrm{gen}}$.

- **Short runs ($b_k \in \{1, 2, 3\}$, $k \ge 2$):** Let $a = \tau(b_{k-1})$, $b = b_k$, $A = A_{k-1}$, $B = A_k$, and let $[L_a, U_a]$ be the Lemma 2.2 interval ($[1/5,1/2]$, $[1/4,2/5]$, $[3/10,3/8]$, $[5/16,7/20]$ for $a = 1, 2, 3, 4$), with $g_{\mathrm{lo}}(a) := \ln(1 + L_a/2)$. Note $\ln(15/14) + \alpha \approx 0.170359 > g_{\mathrm{lo}}(4) = \ln(37/32) \approx 0.145182$, and on any event where $R_k$ is non-rainbow, $\sum_{j \in R_k} h_j \ge (4b - 1)\alpha \ge 3b\alpha \ge 0.304099\,b$. If $|A| < q - 3$ then $h_{\mathrm{first}(k)} \ge \ln(15/14) + \alpha$; if $|B| < q - 3$ then $\sum_{j \in R_k} h_j \ge 3b\alpha$. Assume $|A| = |B| = q - 3 \ge 1$.
  - **Subcase $b \ge a$:** Pick $w \in B \setminus A$ and condition on $f|_{H \setminus \{w\}}$, which fixes $f(A)$ and gives $w$ a uniform color set $C(w)$ of size $d := |C(w)| \ge b + 1$. If $f(A)$ is not rainbow, $h_{\mathrm{first}(k)} \ge \ln(15/14) + \alpha$. If $f(B \setminus \{w\})$ is not rainbow, $\sum_{j \in R_k} h_j \ge 3b\alpha$. If both are rainbow and $|f(A) \setminus f(B \setminus \{w\})| \ge 2$, then $f(B) \ne f(A)$ for every color of $w$, giving $\ge g_{\mathrm{lo}}(a)$. Otherwise $f(A) \setminus f(B \setminus \{w\}) = \{c_0\}$ is a singleton; partition $C(w)$ into $m$ colors in $f(B \setminus \{w\})$ (making $R_k$ non-rainbow, gain $\ge 3b\alpha$), $\mathrm{bad} \in \{0, 1\}$ colors equal to $c_0$ (gain $\ge 0$), and $r \in \{0, 1, 2, 3\}$ colors in $L_{\mathrm{end}(k-1)}$ (each giving $L_{\mathrm{first}(k)} \ne L_{\mathrm{end}(k-1)}$ with missing color $c = f(w)$, so $h_{\mathrm{first}(k)} \ge \ln(1 + p_{\mathrm{end}(k-1)}(c)/2)$).
    - When $m = 0, \mathrm{bad} = 1, r = 3, d = b + 1$ (possible only for $b = 3, d = 4$), we have $\deg_P(w) = 3 = b$, so $w$ is not adjacent to any vertex of $P$ outside $R_k$. Therefore $p_{\mathrm{end}(k-1)} \in [L_a, U_a]^3$ (summing to $1$) is completely fixed by $f|_{H \setminus \{w\}}$. By strict concavity of $t \mapsto \ln(1 + t/2)$, its minimum sum over the three colors of $L_{\mathrm{end}(k-1)}$ is attained at an extreme point of $[L_a, U_a]^3 \cap \{\sum p_c = 1\}$: for $a = 3$, this is a permutation of $(3/10, 13/40, 3/8)$, yielding
      $$\frac{1}{4}\ln\!\left(\frac{23}{20}\cdot\frac{93}{80}\cdot\frac{19}{16}\right) = \frac{1}{4}\ln\!\left(\frac{40641}{25600}\right) = 3 r_{\mathrm{gen}}.$$
    - In all other $(d, m, \mathrm{bad}, r)$ configurations (including every case with $d \ge b + 2$, where $w$ may appear earlier on $P$), we use only the pointwise bound $g_{\mathrm{lo}}(a)$ on each of the $r$ colors, giving $\frac{3bm\alpha + r g_{\mathrm{lo}}(a)}{d}$; for $d \ge 5$, $m \ge d - 4$ and $3b\alpha > g_{\mathrm{lo}}(a)$ make this strictly increasing in $d$.
  - **Subcase $a > b$:** Pick $x \in A \setminus B$ and condition on $f|_{H \setminus \{x\}}$, which fixes $f(B)$ and gives $d = |C(x)| \ge a + 1$. If $f(B)$ is not rainbow, $\sum_{j \in R_k} h_j \ge 3b\alpha$. If $f(B)$ is rainbow, at most one color of $x$ yields rainbow $f(A) = f(B)$; every other color yields either non-rainbow $f(A)$ (gain $h_{\mathrm{first}(k)} \ge \ln(15/14) + \alpha > g_{\mathrm{lo}}(a)$) or distinct rainbow $f(A) \ne f(B)$ (gain $h_{\mathrm{first}(k)} \ge g_{\mathrm{lo}}(a)$), giving expected gain $\ge \frac{d - 1}{d} g_{\mathrm{lo}}(a) \ge \frac{a}{a + 1} g_{\mathrm{lo}}(a)$.

- **Potential check & telescoping:** All $16$ pairs $(a, b) \in \{1,2,3,4\}^2$ satisfy $c(a, b) + \Phi(a) - \Phi(b) \ge b\,r_{\mathrm{gen}}$ (certified to 80 dps in `scripts/prove_theorem_2.py`, with exact equality only at $(3 \to 3)$). Summing over $k = 2, \dots, K$ (and including $k = 1$ if $b_1 \ge 4$, or dropping at most $b_1 \le 3$ interior sites if $b_1 \le 3$), since $\Phi(b_1) \le 1/40$ and $\Phi(b_K) \ge 0$:
  $$\mathbb{E}[\log Z] \ge (m - 1)\ln 2 + (m - 5) r_{\mathrm{gen}} - \alpha - \frac{1}{40}.$$
  Exponentiating and applying Jensen yields Theorem 2A. $\square$

### Theorem 2B (Triangle-free bounded-degree graphs, $\Delta \ge 3$)
If in addition $G$ is triangle-free, then for every induced path $P = (v_1, \dots, v_m)$ ($m \ge 2$) and every color string $\sigma \in [q]^m$,
$$\mathbb{P}(f(P) = \sigma) \le C_{\mathrm{tf}}\,2^{1-m}\left[\left(\frac{11}{10}\right)^6\left(\frac{9}{8}\right)^2\right]^{-(m-3)/15}, \qquad C_{\mathrm{tf}} = \left(\frac{3}{2}\right)^{1/4} e^{\Phi_3} \approx 1.12292.$$
Setting $r_{\mathrm{tf}} := \frac{2}{5}\ln\frac{11}{10} + \frac{2}{15}\ln\frac{9}{8} \approx 0.0538284767$ and $\beta_{\mathrm{tf}} := 2\left(\frac{11}{10}\right)^{2/5}\left(\frac{9}{8}\right)^{2/15} \approx 2.1106071549$, the exponential rate is **$1.776\times$ larger** than `PCR-4713`'s triangle-free rate ($\frac{1}{2}\ln\frac{17}{16} \approx 0.03031231$, $\beta = 2.0615528128$).

**Proof.** For $m = 2$ the bound is trivial since $C_{\mathrm{tf}} > 1$ and $\beta_{\mathrm{tf}} / 2 > 1$. Assume $m \ge 3$. Since $G$ is triangle-free, $S_{i-1} \cap S_i = \emptyset$ for all $i$. Define a deterministic state $\sigma_i \in \{1, 2, 3\}$ for each coloring $f$ of $H$: set $\sigma_1 = 1$, and for $i \ge 2$ set $\sigma_i = \min(\sigma_{i-1} + 1, 3)$ if $|L_i| = |L_{i-1}| = 3$ and $L_i = L_{i-1}$, and set $\sigma_i = 1$ otherwise. By Lemma 2.2, whenever $\sigma_{i-1} = k \in \{1, 2, 3\}$ and $|L_{i-1}| = 3$, $p_{i-1}(c) \ge L_k$, so a transition to a distinct triple earns $g_i \ge \gamma_k := \ln(1 + L_k/2)$ with $\gamma_1 = \ln(11/10)$, $\gamma_2 = \ln(9/8)$, $\gamma_3 = \ln(23/20)$.

Set exact potentials $\Phi_1 = 0$, $\Phi_2 = \frac{4}{15}\gamma_2 - \frac{1}{5}\gamma_1 \approx 0.012347$, $\Phi_3 = \frac{2}{5}\gamma_1 - \frac{1}{5}\gamma_2 \approx 0.014567$ (so $0 = \Phi_1 < \Phi_2 < \Phi_3$). For each $i \in \{3, \dots, m - 1\}$, we prove $\mathbb{E}[h_i + \Phi_{\sigma_i} - \Phi_{\sigma_{i-1}}] \ge r_{\mathrm{tf}}$:
- If $|S_i| < q - 3$, then $|L_i| \ge 4$, $\sigma_i = 1$, $h_i \ge 3\alpha$, and $3\alpha - \Phi_3 > r_{\mathrm{tf}}$.
- Otherwise $|S_i| = q - 3 \ge 1$; pick $w \in S_i$ (so $w \notin S_{i-1}$) and condition on $f|_{H \setminus \{w\}}$, which fixes $f(S_{i-1})$.
  - If $|S_{i-1}| < q - 3$ or $f(S_{i-1})$ is not rainbow, then $|L_{i-1}| \ge 4$, $\sigma_{i-1} = 1$, $\sigma_i = 1$, and $h_i \ge \ln(15/14) + \alpha > r_{\mathrm{tf}}$.
  - If $|S_{i-1}| = q - 3$ and $f(S_{i-1})$ is rainbow, let $d = |C(w)| \ge 2$:
    - **If $d = 2$:** Necessarily $\deg_P(w) = 1$, so $w$ is not adjacent to any vertex of $P$ other than $v_i$; thus $\sigma_{i-1} = k \in \{1, 2, 3\}$ is completely fixed by $f|_{H \setminus \{w\}}$. At most one color yields the identical-triple event ($\sigma_i = \min(k+1, 3)$, $h_i \ge 0$); the remaining color(s) yield either $|L_i| \ge 4$ ($h_i \ge 3\alpha > \gamma_k$) or a distinct triple ($h_i \ge \gamma_k$), with $\sigma_i = 1$. Hence the conditional expectation is at least $\frac{1}{2}(\gamma_k - \Phi_k) + \frac{1}{2}(\Phi_{\min(k+1,3)} - \Phi_k)$, which equals $r_{\mathrm{tf}}$ exactly for $k = 1, 2$ and strictly exceeds $r_{\mathrm{tf}}$ for $k = 3$.
    - **If $d \ge 3$:** Pointwise in every coloring $f$, on the identical-triple event (at most one color of $w$) we have $h_i \ge 0$ and $\sigma_i = \min(\sigma_{i-1}(f)+1, 3) \ge \sigma_{i-1}(f)$, hence $\Phi_{\sigma_i} - \Phi_{\sigma_{i-1}} \ge 0$; on every other color ($\ge d - 1$ colors) we have $\sigma_i = 1$, $h_i \ge \gamma_1$, and $\Phi_1 - \Phi_{\sigma_{i-1}} \ge -\Phi_3$. Averaging gives $\ge \frac{d-1}{d}(\gamma_1 - \Phi_3) \ge \frac{2}{3}(\gamma_1 - \Phi_3) = r_{\mathrm{tf}}$ exactly.

Summing over $i = 3, \dots, m - 1$ and using $\sum_{i=2}^{m-1} g_i \ge \sum_{i=3}^{m-1} h_i - \alpha$, $\Phi_{\sigma_2} \ge 0$, and $\Phi_{\sigma_{m-1}} \le \Phi_3$ yields $\mathbb{E}[\log Z] \ge (m - 1)\ln 2 + (m - 3) r_{\mathrm{tf}} - \alpha - \Phi_3$. $\square$

---

## Theorem 3 — Explicit Infinite $\Delta = 6$ Families Strictly Separating Theorems 2A/2B from `PCR-4713`

Define two 8-vertex dipole blocks on terminals $\{t_0, t_1\}$ and internal vertices $X = \{x_1, x_2, x_3\}$, $Y = \{y_1, y_2, y_3\}$ with edges $t_0 - x_i$ and $y_j - t_1$:
- **$K_{3,3}$-dipole block $B_9$:** Complete bipartite $K_{3,3}$ between $X$ and $Y$. Triangle-free; $\deg(x_i) = \deg(y_j) = 4$, $\deg(t_0) = \deg(t_1) = 3$. There are **exact $9$** induced paths from $t_0$ to $t_1$, all of length $3$ (chords forbid longer paths inside $K_{3,3}$).
- **Triangle dipole block $T_7$:** Remove $\{x_1 y_1, x_2 y_2\}$ from $K_{3,3}$ and add $\{x_1 x_2, y_1 y_2\}$. Contains triangles ($t_0 x_1 x_2$, $x_1 x_2 y_3$, $y_1 y_2 x_3$, $y_1 y_2 t_1$); degrees unchanged ($\deg(x_i)=\deg(y_j)=4, \deg(t_0)=\deg(t_1)=3$). There are **exact $7$** induced paths from $t_0$ to $t_1$, all of length $3$.

Form cyclic rings by identifying $t_1$ of block $b$ with $t_0$ of block $b + 1 \pmod N$ ($N \ge 3$): every ring has $7N$ vertices and maximum degree $\Delta = 6$ ($q = 7$). Because each $t_b$ is a cut vertex of the ring with edges to all $x_{b,i}$ and $y_{b-1,j}$, no induced path can wrap around a full ring of length $N \ge 3$ without creating a chord at $t_b$.

1. **Family 3A (pure $B_9$ rings, triangle-free, bipartite for even $N$):** Exact induced-path growth constant $\mu_{\mathrm{ind}} = 9^{1/3} = 3^{2/3} \approx 2.0800838231$, with uniform bound $A_r(x) \le 2 \cdot 9^{1/3} \cdot (9^{1/3})^r$ for all $x \in V$ and all $N \ge 3$ (internal roots $x_{b,i}, y_{b,j}$ additionally have $3 \cdot 2 = 6$ induced paths of length $2$ of the form $x_{b,i} - y_{b,j} - x_{b,i'}$, giving $A_2(x_{b,i}) = 12 \le 18 = 2 \cdot 9$, all of which dead-end at length $2$ because every remaining neighbor of $x_{b,i'}$ is adjacent to $x_{b,i}$). Thus:
   - `PCR-4713` triangle-free bound **diverges exponentially** ($2.080084 > 2.061553$);
   - **Theorem 2B proves uniform exponential free two-point decay** $|\rho(x, y)| \le C \cdot (9^{1/3}/\beta_{\mathrm{tf}})^r$ (decay base $\approx 0.985538$, rate $\approx 0.014567$ per edge, independent of $N$).

2. **Family 3B (hybrid $(m B_9 + T_7)$ periodic rings, contains triangles, integers $2 \le m \le 111$):** Exact induced-path growth constant $\mu_{\mathrm{ind}}(m) = (9^m \cdot 7)^{1/(3m+3)}$ (inside $T_7$, crossing paths from $t_0$ to $t_1$ are exact $\{3: 7\}$; the only additional induced paths starting at $t_0$ are two length-$3$ dead-ends $t_0 x_1 y_2 y_1, t_0 x_2 y_1 y_2$ and two length-$4$ dead-ends $t_0 x_1 y_3 t_1 y_1, t_0 x_2 y_3 t_1 y_2$, all with zero continuations beyond $T_7$, giving $[1,6,16,18,50,144,144,432,1134,1296,3564]$ for $r=0\dots 10$ on the $N=6$ ring $[B_9,B_9,T_7,B_9,B_9,T_7]$). Because $\mu_{\mathrm{ind}}(m) \uparrow 9^{1/3} \approx 2.0800838231 > \beta_{\mathrm{gen}}$ as $m \to \infty$, the gap inequality $\mu_{\mathrm{ind}}(m) < \beta_{\mathrm{gen}}$ is equivalent to
   $$\left(\frac{7}{9}\right)^4 < \left(\frac{\beta_{\mathrm{gen}}^{12}}{9^4}\right)^{m+1} = \left(\frac{54188}{54675}\right)^{m+1} \iff m < \frac{4\ln(7/9)}{\ln(54188/54675)} - 1 \approx 111.355894.$$
   Hence for every integer $2 \le m \le 111$ (parametrized over arbitrarily many periods $k \ge 1$),
   $$\beta_{\mathrm{PCR\text{-}4713}}^{\mathrm{gen}} \approx 2.0203106449 < \mu_{\mathrm{ind}}(m) < \beta_{\mathrm{gen}} \approx 2.0785335105,$$
   with $m = 111$ giving $\mu_{\mathrm{ind}}(111) \approx 2.078529 < \beta_{\mathrm{gen}}$ (margin $+4.924\times 10^{-6}$) while $m = 112$ gives $\mu_{\mathrm{ind}}(112) \approx 2.078542 > \beta_{\mathrm{gen}}$ (and $m = 1$ gives $63^{1/6} \approx 1.994757 < \beta_{\mathrm{PCR\text{-}4713}}^{\mathrm{gen}}$). For $9 \le m \le 111$, $\mu_{\mathrm{ind}}(m)$ even exceeds `PCR-4713`'s *triangle-free* ceiling $2.0615528128$ (e.g., $m=2$: $567^{1/9} \approx 2.022803$; $m=3$: $5103^{1/12} \approx 2.036974$; $m=9$: $2.062731$; $m=10$: $2.064303$; $m=30$: $2.074470$; $m=111$: $2.078529$). Thus `PCR-4713` diverges exponentially while Theorem 2A proves uniform exponential decay independent of the number of periods.

---

## Theorem 4 — Exact $\Delta = 2$ Benchmark and Deletion-Method Barrier Theorems

### Theorem 4A (Exact optimal $\varepsilon_r$ for $\Delta = 2$, $q = 3$)
Every connected component of a graph with $\Delta \le 2$ is a path $P_n$ or cycle $C_n$ ($n \ge 3$). Writing $f(k) = (2^k + 2(-1)^k)/3$ and $g(k) = (2^k - (-1)^k)/3$ for the counts of proper 3-colorings of a $k$-edge path with fixed equal vs. distinct endpoints:
- On any path $P_n$, $\rho_{P_n}(x, y) = \frac{2}{3}(-1/2)^r$.
- On any cycle $C_{r+s}$ ($s \ge r \ge 1$), $\rho_{C_{r+s}}(x, y) = \frac{2}{3}\frac{(-1)^r 2^s + (-1)^s 2^r + (-1)^{r+s}}{2^{r+s} + 2(-1)^{r+s}}$.
- The exact sharp maximum over all graphs of maximum degree $\le 2$ is attained on $C_{2r}$ (for $r \ge 2$; tied with $K_2$ and $C_3$ at $r = 1$):
  $$\varepsilon_r(\Delta = 2) = \frac{2}{3}\cdot\frac{2^{r+1} + (-1)^r}{2^{2r} + 2},$$
  which is **exactly $2\times$** the path magnitude asymptotically ($r=1$: $1/3$; $r=2$: $1/3$; $r=3$: $5/33$; $r=4$: $11/129$).

### Theorem 4B (Exact Barrier for Path-Deletion Bounds at $\Delta \ge 4$)
1. **Infinite $\Delta$-regular tree barrier:** On a finite subtree of the $\Delta$-regular tree containing an induced path $P_m$ with independent subtrees hanging off each $S_i$, $\mathbb{P}(f(P_m)=\sigma) = (\Delta+1)^{-1}\Delta^{1-m}$ and $\mathbb{P}_{H}(\sigma \text{ extends}) = \left(\frac{\Delta}{\Delta+1}\right)^{(\Delta-2)(m-2)+2(\Delta-1)}$, so the exact exponential base of $\mathbb{E}_H[Z]$ is
   $$\beta_{\mathrm{tree}}(\Delta) := \Delta\left(\frac{\Delta}{\Delta + 1}\right)^{\Delta - 2}.$$
   Since $\frac{\beta_{\mathrm{tree}}(\Delta)}{\Delta - 1} = \frac{\Delta}{\Delta-1}\left(\frac{\Delta}{\Delta+1}\right)^{\Delta-2}$ is strictly decreasing in $\Delta$ (as $\frac{d}{d\Delta}[(\Delta-2)\ln\frac{\Delta}{\Delta+1}] = \ln\frac{\Delta}{\Delta+1} + \frac{\Delta-2}{\Delta(\Delta+1)} < -\frac{2}{\Delta(\Delta+1)} < 0$), we have:
   - $\beta_{\mathrm{tree}}(2) = 2 > 1$ and $\beta_{\mathrm{tree}}(3) = 9/4 = 2.25 > 2$ (beats tree branching);
   - **For every $\Delta \ge 4$:** $\frac{\beta_{\mathrm{tree}}(\Delta)}{\Delta - 1} \le \frac{4}{3}\cdot\frac{16}{25} = \frac{64}{75} < 1$ ($\beta_{\mathrm{tree}}(4) = 64/25 = 2.56 < 3$), converging to $1/e \approx 0.367879$ as $\Delta \to \infty$.
   Thus *no* refinement of the numerator-dropped inequality $\mathbb{P}(f(P)=\sigma) \le 1/\mathbb{E}_H[Z]$ can union-bound over $(\Delta-1)^r$ paths even on $\Delta$-regular trees once $\Delta \ge 4$; resolving `PC-1543` for general $\Delta \ge 4$ requires retaining numerator/list-validity correlations or replacing the path union bound altogether (e.g., spatial mixing / contour / spectral-independence techniques).

2. **Two-list Markov adversarial ceiling:** For an induced path whose interior off-path neighbors independently expose two-color lists $C(w_i) = \{1, 2\}$ (so $L_i \in \{\{1,3,4\}, \{2,3,4\}\}$ i.i.d. uniform), the exact $2\times 2$ expected transfer matrix on (special, shared) colors is $T = \begin{pmatrix} 1/2 & 2 \\ 1 & 1 \end{pmatrix}$ with largest eigenvalue $\lambda_{\mathrm{M}} = \frac{3 + \sqrt{33}}{4} \approx 2.1861406616$. Theorems 2A ($2.078534$) and 2B ($2.110607$) operate within $0.1076$ and $0.0755$ of this ceiling (versus $0.1658$ and $0.1246$ for `PCR-4713`). (Deterministic alternation gives $1 + \sqrt{2} \approx 2.414214$.)

---

## Honest Open Scope

Whether there exists a universal sequence $\varepsilon_r(\Delta) \to 0$ on **all** finite graphs of maximum degree $\Delta$ for **$\Delta \ge 4$** (without an induced-path growth cap $\mu < \beta_{\mathrm{gen}}$ or $\beta_{\mathrm{tf}}$) remains **open**. Our Theorem 4B proves quantitatively why the path-deletion/union-bound paradigm itself hits a hard wall at $\Delta = 4$ ($64/25 < 3$). In addition, finite-$r$ induced-path counts on the 4-regular bipartite cylinder $C_4 \times \mathbb{Z}$ (reported in `data/cpp_check.json`) are strictly finite-$r$ diagnostics, not an asymptotic proof of $\mu_{\mathrm{ind}}(C_4 \times \mathbb{Z}) < \beta_{\mathrm{tf}}$.
