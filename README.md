# Collision Probability Limit for Random Pyranim / Dyck-Path Isomorphisms (`arXiv:2611.16153`)

Complete analytic resolution of **Open Question 4** from *Enumerating Pyranim Isomorphisms* ([arXiv:2611.16153](https://arxiv.org/abs/2611.16153), November 2026).

## Main Result

In `arXiv:2611.16153`, the set $\mathcal{T}_n$ of Pyranim game states on an $n$-row pyramid has cardinality $|\mathcal{T}_n| = C_{n+1}$ (the $(n+1)$-st Catalan number), and two states $X, Y \in \mathcal{T}_n$ are game-isomorphic ($X \simeq Y$) if and only if their associated unlabeled unit interval graphs on $N = n + 1$ vertices are isomorphic (equivalently, their primitive Dyck-path components match up to permutation and component reversal). Open Question 4 asks for:
$$\lim_{n \to \infty} \sqrt[n]{\mathbb{P}(X \simeq Y \mid X, Y \in \mathcal{T}_n)} \stackrel{?}{=} 1$$
together with the subexponential decay of $\mathbb{P}(X \simeq Y \mid X, Y \in \mathcal{T}_n)$.

We prove **Theorem 1:**
1. **Exact $n$-th root limit:**
   $$\lim_{n \to \infty} \sqrt[n]{\mathbb{P}(X \simeq Y \mid X, Y \in \mathcal{T}_n)} = 1.$$
2. **Subexponential decay bounds:** For all sufficiently large $n$,
   $$\exp\!\left(-(5\ln 4 + o(1)) \frac{n \ln\ln n}{\ln n}\right) \;\le\; \mathbb{P}(X \simeq Y \mid X, Y \in \mathcal{T}_n) \;\le\; \exp\!\left(-(\ln 2 - o(1)) \frac{n}{\ln n}\right).$$

Notably, small-$n$ values of $\sqrt[n]{\mathbb{P}(X \simeq Y)}$ decrease down to $\approx 0.41$ at $n = 17$ before the $\log_4 n$ component-diversity regime takes over asymptotically and drives the $n$-th root back to $1$.

## Proof vs. Computation

- **Analytic proof** of Theorem 1 is completely self-contained in [`proof.tex`](proof.tex), using:
  - an explicit witness graph $G_N$ built from $r = \lfloor N/k \rfloor$ pairwise non-isomorphic asymmetric connected unit interval graphs of size $k = \lceil \log_4 N + \frac{3}{2}\log_4\log_4 N + 3 \rceil$ (giving $|\mathrm{cl}(G_N)| \ge r! \, 2^r = 4^N \exp(-O(N \ln\ln N / \ln N))$), and
  - a two-regime upper bound combining $|\mathrm{cl}(G)| \le 2^r r!$ with the multinomial bound $|\mathrm{cl}(G)| \le 4^N / 2^r$ (from $\sum_H 2 c(H) 4^{-|H|} = 2 \sum_{k \ge 1} C_{k-1} 4^{-k} = 1$).
- **Computational verification** in [`verify.py`](verify.py) and [`test_verify.py`](test_verify.py) independently:
  1. computes exact collision probabilities $\mathbb{P}(X \simeq Y \mid X, Y \in \mathcal{T}_n)$ via direct Dyck-path enumeration for $n = 1, \dots, 6$ and via the exact modified-Bessel generating function for $n = 1, \dots, 14$, confirming exact agreement,
  2. verifies the exact identity $\sum_H 2 c(H) 4^{-|H|} = 1$ (partial sums) and the multinomial bound $|\mathrm{cl}(G)| \le \min(2^r r!, 4^N / 2^r)$ on every isomorphism class for $N \le 7$, and
  3. verifies the explicit witness construction $(r! \, 2^r / C_N)^{2/n} \to 1$ at large $N$ ($N = 10^4, 10^6, 10^9, 10^{12}$).

## Running Verification

```bash
python3 -W error verify.py
python3 -W error -m unittest -v test_verify.py
```
