# Markdown mathematics compatibility test

Temporary test document for GitHub and the local VS Code Markdown preview. This does not change any scientific model or document. Equations are representative examples, not new benchmark results.

Compare **A** (fenced `math` blocks) with **B** (double-dollar display blocks). Each pair contains identical LaTeX. A correct rendering shows typeset mathematics, not raw TeX; check alignment, line spacing, scalable delimiters and symbols. A horizontal scroll bar on a narrow window is a layout issue, not necessarily a math parsing failure.

## Display mathematics: paired tests

### 01 — Fractions, subscripts, exponents and Greek letters

**A — fenced math**

```math
P_{\mathrm{cr}}=\dfrac{\pi^2EI}{L^2},\qquad \sigma_{\mathrm{cr}}=\dfrac{P_{\mathrm{cr}}}{A},\qquad \lambda=\dfrac{L}{i}.
```

**B — double dollar**

$$
P_{\mathrm{cr}}=\dfrac{\pi^2EI}{L^2},\qquad \sigma_{\mathrm{cr}}=\dfrac{P_{\mathrm{cr}}}{A},\qquad \lambda=\dfrac{L}{i}.
$$

### 02 — Derivatives and adjustable delimiters

**A — fenced math**

```math
\varepsilon_m=u'+\dfrac{1}{2}\left(w'\right)^2,\qquad EIw''''+Pw''=0.
```

**B — double dollar**

$$
\varepsilon_m=u'+\dfrac{1}{2}\left(w'\right)^2,\qquad EIw''''+Pw''=0.
$$

### 03 — Multi-line derivation with array

**A — fenced math**

```math
\begin{array}{rl}
-du&=dx-dx\cos\theta\\[4pt]
&\simeq dx\dfrac{\theta^2}{2}\\[8pt]
u'&=\dfrac{du}{dx}\simeq-\dfrac{\theta^2}{2}.
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
-du&=dx-dx\cos\theta\\[4pt]
&\simeq dx\dfrac{\theta^2}{2}\\[8pt]
u'&=\dfrac{du}{dx}\simeq-\dfrac{\theta^2}{2}.
\end{array}
$$

### 04 — Matrices, vectors and determinants

**A — fenced math**

```math
\begin{array}{rl}
\mathbf{K}_T&=\begin{bmatrix}k_{11}&k_{12}\\k_{12}&k_{22}\end{bmatrix}\\[6pt]
\mathbf{K}_T\boldsymbol{\phi}&=\mathbf{0}\\[6pt]
\det\mathbf{K}_T&=\begin{vmatrix}k_{11}&k_{12}\\k_{12}&k_{22}\end{vmatrix}=0.
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
\mathbf{K}_T&=\begin{bmatrix}k_{11}&k_{12}\\k_{12}&k_{22}\end{bmatrix}\\[6pt]
\mathbf{K}_T\boldsymbol{\phi}&=\mathbf{0}\\[6pt]
\det\mathbf{K}_T&=\begin{vmatrix}k_{11}&k_{12}\\k_{12}&k_{22}\end{vmatrix}=0.
\end{array}
$$

### 05 — Piecewise constitutive law

**A — fenced math**

```math
\varepsilon(\sigma)=
\begin{cases}
\dfrac{\sigma}{E},&0\leq\sigma\leq\sigma_p,\\[6pt]
\dfrac{\sigma}{E}+\varepsilon_{p,0}
\left(\dfrac{\sigma-\sigma_p}{\sigma_{0.2}-\sigma_p}\right)^n,
&\sigma>\sigma_p.
\end{cases}
```

**B — double dollar**

$$
\varepsilon(\sigma)=
\begin{cases}
\dfrac{\sigma}{E},&0\leq\sigma\leq\sigma_p,\\[6pt]
\dfrac{\sigma}{E}+\varepsilon_{p,0}
\left(\dfrac{\sigma-\sigma_p}{\sigma_{0.2}-\sigma_p}\right)^n,
&\sigma>\sigma_p.
\end{cases}
$$

### 06 — Integrals, sums and norms

**A — fenced math**

```math
\begin{array}{rl}
\Pi[u,w]&=\displaystyle\int_0^L\left[
\dfrac{EA}{2}\left(u'+\dfrac{1}{2}(w')^2\right)^2+
\dfrac{EI}{2}(w'')^2\right]dx+Pu(L)\\[8pt]
\mathbf{u}_0&=\displaystyle\sum_{k=1}^m a_k\boldsymbol{\phi}_k\\[6pt]
\lVert\mathbf{u}_0\rVert_\infty&=\displaystyle\max_i\lVert\mathbf{u}_{0,i}\rVert_2.
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
\Pi[u,w]&=\displaystyle\int_0^L\left[
\dfrac{EA}{2}\left(u'+\dfrac{1}{2}(w')^2\right)^2+
\dfrac{EI}{2}(w'')^2\right]dx+Pu(L)\\[8pt]
\mathbf{u}_0&=\displaystyle\sum_{k=1}^m a_k\boldsymbol{\phi}_k\\[6pt]
\lVert\mathbf{u}_0\rVert_\infty&=\displaystyle\max_i\lVert\mathbf{u}_{0,i}\rVert_2.
\end{array}
$$

### 07 — Shell stability notation and units

**A — fenced math**

```math
\begin{array}{rl}
\Omega&=\dfrac{H}{r}\sqrt{\dfrac{t}{r}}\\[6pt]
q_{\mathrm{cr,ref}}&=0.92E\left(\dfrac{t}{r}\right)^{5/2}\dfrac{r}{H}\\[6pt]
E&=200000\,\mathrm{MN/m^2}.
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
\Omega&=\dfrac{H}{r}\sqrt{\dfrac{t}{r}}\\[6pt]
q_{\mathrm{cr,ref}}&=0.92E\left(\dfrac{t}{r}\right)^{5/2}\dfrac{r}{H}\\[6pt]
E&=200000\,\mathrm{MN/m^2}.
\end{array}
$$

### 08 — Text, accents, underbraces and boxed result

**A — fenced math**

```math
\begin{array}{rl}
\bar{\varepsilon}&=\underbrace{u'+\dfrac{1}{2}(w')^2}_{\text{membrane}}+\underbrace{z\kappa}_{\text{bending}}\\[8pt]
\kappa&\simeq-w''\\[6pt]
&\boxed{\bar{\varepsilon}=\varepsilon_m+z\kappa}
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
\bar{\varepsilon}&=\underbrace{u'+\dfrac{1}{2}(w')^2}_{\text{membrane}}+\underbrace{z\kappa}_{\text{bending}}\\[8pt]
\kappa&\simeq-w''\\[6pt]
&\boxed{\bar{\varepsilon}=\varepsilon_m+z\kappa}
\end{array}
$$

## 09 — Inline mathematics

The reference load $P_{\mathrm{ref}}=1\,\mathrm{MN}$ and the critical load
$P_{\mathrm{cr}}$ define $\lambda=P_{\mathrm{cr}}/P_{\mathrm{ref}}$.
For moderate rotations, $\beta\simeq-w'$ and $\kappa\simeq-w''$.
The signed relative error is $\Delta=(P_{\mathrm{FE}}-P_{\mathrm{ref}})/P_{\mathrm{ref}}$.

A norm $\lVert\mathbf{u}\rVert_2$, an absolute value $\lvert\alpha\rvert$,
and an inequality $\sigma\leq\sigma_p$ should all render within the paragraph.

## 10 — Mathematics inside Markdown tables

| Quantity | Mathematical expression | Unit |
| --- | --- | --- |
| Euler load | $P_E=\dfrac{\pi^2EI}{L^2}$ | MN |
| Tangent modulus | $E_t=\dfrac{d\sigma}{d\varepsilon}$ | MN/m² |
| Signed amplitude | $\alpha=\delta_0/L$ | dimensionless |
| Absolute amplitude | $\lvert\alpha\rvert$ | dimensionless |
| Displacement norm | $\lVert\mathbf{u}\rVert_2$ | m |
| Negative inertia | $n_-^{\mathrm{physical}}=n_--n_{\mathrm{Lagrange}}$ | count |

The table uses the LaTeX commands `\lvert`, `\rvert`, `\lVert` and `\rVert` rather than raw vertical bars, which can split Markdown table cells.

## Review checklist

Record OK, raw TeX, incomplete or layout problem for each test.

| Test | GitHub A | VS Code A | GitHub B | VS Code B |
| --- | --- | --- | --- | --- |
| 01 Fractions | | | | |
| 02 Derivatives | | | | |
| 03 Array | | | | |
| 04 Matrices | | | | |
| 05 Cases | | | | |
| 06 Integrals | | | | |
| 07 Shell notation | | | | |
| 08 Boxed result | | | | |
| 09 Inline | | | N/A | N/A |
| 10 Tables | | | N/A | N/A |

Do not change existing Markdown documentation until both viewers have been compared.
