# Markdown mathematics convention

This convention applies to all Markdown files in the project, both new and revised. Its purpose is to preserve mathematical notation and compatibility between GitHub and the VS Code Markdown preview.

## Authoring rules

- Display equations: use exclusively fenced blocks with three backticks and the `math` identifier. Do not use `$$...$$` for display equations or alternative LaTeX delimiters.
- Inline equations in prose and tables: use `$...$`.
- Leave a blank line before and after every display math block.
- Multi-line derivations: use `array` with columns `{rl}`, right-aligning the left-hand side and left-aligning the equality sign and right-hand side. Do not use `align`.
- Row breaks with `\\` and explicit vertical spacing such as `\\[6pt]` are permitted.
- Use `cases`, `bmatrix` and `vmatrix` as appropriate. For other environments, such as `pmatrix`, check rendering before adopting them.
- Use apostrophes for derivatives and scalable delimiters `\left` and `\right` when needed. Avoid unnecessary spaces between variables.
- In Markdown tables, use `\lvert`, `\rvert`, `\lVert` and `\rVert` for absolute values and norms; avoid literal vertical bars that may split table cells.
- Preserve mathematical content and mechanical conventions when changing delimiters.

## Examples

The source syntax of a display equation is:

````markdown
```math
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\\[6pt]
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
```
````

### Multi-line derivation

```math
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\\[6pt]
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
```

### Matrices and determinants

```math
\begin{array}{rl}
\mathbf{K}_T&=\begin{bmatrix}k_{11}&k_{12}\\k_{12}&k_{22}\end{bmatrix}\\[6pt]
\det\mathbf{K}_T&=\begin{vmatrix}k_{11}&k_{12}\\k_{12}&k_{22}\end{vmatrix}=0
\end{array}
```

### Piecewise functions

```math
f(x)=\begin{cases}
x,&x\geq0\\
0,&x<0
\end{cases}
```

### Inline expressions and tables

The midsurface strain is $\varepsilon_m=u'+\dfrac{1}{2}(w')^2$.

| Quantity | Expression |
| --- | --- |
| Euler critical load | $P_E=\dfrac{\pi^2EI}{L^2}$ |
| Absolute amplitude | $\lvert\alpha\rvert$ |
| Vector norm | $\lVert\mathbf{u}\rVert_2$ |

## Compatibility evidence

Visual rendering tests performed on **10 December 2026** in Code_Aster:

| Test | GitHub: math fences | GitHub: double dollars |
| --- | ---: | ---: |
| [First test](https://github.com/mameije/Code_Aster/blob/dd1116bf1d306b3a0929ef3ac97d66f52a34bbcc/MATH_TEST.md) | 8/8 | 2/8 |
| [Second test](https://github.com/mameije/Code_Aster/blob/8c7d9b4620884fdf4c46e40e702de3841fce52f9/MATH_TEST_2.md) | 8/8 | 5/8 |
| Total | **16/16** | **7/16** |

The first test also rendered entirely in the local VS Code installation, including inline equations and tables. A separate local result for the second test was not recorded. These findings apply to the tested expressions and viewer configurations; they do not establish universal LaTeX compatibility.

## Review before incorporating changes

Check that display blocks are closed, inline expressions are delimited, and equations render correctly in GitHub and VS Code. A syntactic check alone does not establish correct visual rendering. Test any new mathematical construction in both viewers before adopting it. Do not reformat working documents without a specific reason.

This convention does not apply to LaTeX, LyX or TikZ source files.
