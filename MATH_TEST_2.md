# Markdown mathematics — diagnostic test 2

The first test rendered fully in the local VS Code preview, but GitHub rendered only tests 01, 02, 09 and 10 correctly according to the maintainer's report. Whether the failures were identical for both delimiter styles remains to be checked. This test isolates the row-break syntax, optional vertical spacing, physical line breaks and individual environments. Each A/B pair has identical TeX. The examples are diagnostic, not new computational results.

## 11 — Reference: single expression

**A — fenced math**

```math
P_E=\dfrac{\pi^2EI}{L^2}
```

**B — double dollar**

$$
P_E=\dfrac{\pi^2EI}{L^2}
$$

## 12 — Array, plain row breaks

**A — fenced math**

```math
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\\
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\\
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
$$

## 13 — Same array, explicit row spacing

**A — fenced math**

```math
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\\[6pt]
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\\[6pt]
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
$$

## 14 — Same array on one physical source line

**A — fenced math**

```math
\begin{array}{rl}P_E&=\dfrac{\pi^2EI}{L^2}\\P_t&=\dfrac{\pi^2E_tI}{L^2}\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}P_E&=\dfrac{\pi^2EI}{L^2}\\P_t&=\dfrac{\pi^2E_tI}{L^2}\end{array}
$$

## 15 — Same array using cr

**A — fenced math**

```math
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\cr
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
```

**B — double dollar**

$$
\begin{array}{rl}
P_E&=\dfrac{\pi^2EI}{L^2}\cr
P_t&=\dfrac{\pi^2E_tI}{L^2}
\end{array}
$$

## 16 — Matrix without an outer array

**A — fenced math**

```math
\mathbf K=\begin{bmatrix}a&b\\b&c\end{bmatrix}
```

**B — double dollar**

$$
\mathbf K=\begin{bmatrix}a&b\\b&c\end{bmatrix}
$$

## 17 — Cases without explicit row spacing

**A — fenced math**

```math
f(x)=\begin{cases}
x,&x\geq 0\\
0,&x<0
\end{cases}
```

**B — double dollar**

$$
f(x)=\begin{cases}
x,&x\geq 0\\
0,&x<0
\end{cases}
$$

## 18 — Separate display blocks (control)

**A — fenced math**

```math
P_E=\dfrac{\pi^2EI}{L^2}
```

```math
P_t=\dfrac{\pi^2E_tI}{L^2}
```

**B — double dollar**

$$
P_E=\dfrac{\pi^2EI}{L^2}
$$

$$
P_t=\dfrac{\pi^2E_tI}{L^2}
$$

## Interpretation

Compare 12 and 13 for the effect of explicit spacing; 12 and 14 for physical source line breaks; 12 and 15 for the row-break command. Tests 16 and 17 isolate the individual environments. Test 18 is the fallback if multi-row environments fail. Compare each A/B pair independently. Report any raw TeX or visible error message. No existing scientific documentation is modified.
