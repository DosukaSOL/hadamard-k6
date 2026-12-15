<h1 align="center">hadamard-k6</h1>

<p align="center">
  <b>A toolkit for attacking open Hadamard matrix orders<br>with the index-6 bordered Goethals–Seidel construction.</b>
</p>

<p align="center">
  <img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-blue.svg">
  <img alt="Python 3" src="https://img.shields.io/badge/python-3.10%2B-3776AB.svg">
  <img alt="C with OpenMP" src="https://img.shields.io/badge/C-OpenMP-555555.svg">
  <img alt="Status: research in progress" src="https://img.shields.io/badge/status-research%20in%20progress-orange.svg">
</p>

---

> [!IMPORTANT]
> **Status, 15 December 2026: no new Hadamard order has been found here.**
> This repository is a verified toolchain, a new border catalogue, an exact search engine and a census
> of where the remaining difficulty lies. The next step is a GPU search on order 2876 (see [Roadmap](#roadmap)).

## Contents

- [Background](#background)
- [Results so far](#results-so-far)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [How the search works](#how-the-search-works)
- [Roadmap](#roadmap)
- [Limitations](#limitations)
- [Credits](#credits)
- [License](#license)

## Background

A **Hadamard matrix** of order `n` is an `n × n` matrix with entries `+1` and `−1` whose rows are pairwise
orthogonal, so that `H Hᵀ = nI`. They are used in error-correcting codes, signal processing, experiment
design and quantum information. The **Hadamard conjecture** (1893) says one exists for every multiple of 4.
It is still open.

For twenty years the smallest unknown order was 668. That changed in August 2026, and dozens of orders
have fallen since. As far as we know, the smallest orders still open are **2676, 2876 and 2956**.

The most recent solve, order 2396 (R. Hanson, 2 December 2026), used a construction that glues four
symmetric `±1` sequences on a group `G` to a small 20-row *border*. That construction needs a subgroup of
index 6, which is where the name of this repository comes from.

## Results so far

| # | Result | Evidence |
|---|---|---|
| 1 | **Independent verification of order 2396.** An assembler written from the statement of the theorem rebuilds the published matrix bit for bit (SHA-256 `1641d7cb…`). | `analysis/check_hanson.py` |
| 2 | **Classification of index-6 coset-sum patterns.** Modulo constants there are 163 single-block patterns with 12 spectra. They combine in exactly 7 ways, and each way contains a block with constant coset sums. | `analysis/qpatterns.py` |
| 3 | **A border for all 432 patterns of the solved type.** The published border covers one pattern. Block-wise signed column permutations of it give a valid border for every pattern of the same spectral type. | `data/borders_type3.json` |
| 4 | **End-to-end pipeline.** Search, border selection, assembly and verification, demonstrated by building a Hadamard matrix of order 140. | `results/H140.txt` |
| 5 | **Census of small structures.** For 62 open values `n ≡ 5 (mod 6)`, `n ≤ 2999`: 6,088 candidate (structure, pattern) pairs pass the row-sum arithmetic. The 41 cheapest were searched exhaustively and are empty. | `results/census_t12.jsonl`, `results/runs.jsonl` |
| 6 | **A lead on order 2876.** `Z₂ × Z₃ × Z₇ × Z₁₇` with multipliers `⟨2⟩` and `⟨4⟩` has the same shape as the structure that solved 2396, and scores no worse on our estimator. | `results/calibration.txt` |

<details>
<summary><b>Details on the order-2876 lead</b></summary>

<br>

| | Order 2396 (solved) | Order 2876 (open) |
|---|---|---|
| Group `G` | `Z₂ × Z₃ × Z₉ × Z₁₁` | `Z₂ × Z₃ × Z₇ × Z₁₇` |
| Symmetry group order | 10 | 12 |
| Orbits per coset | 15 | 15 |
| Unknown signs | 360 | 360 |
| Independent lag classes | 45 | 45 |
| Admissible coset-sum patterns | 112 | 104 |
| Best estimator score (log₂) | −51.7 | −46.9 |

The estimator is known to be far too pessimistic (it gives 2⁻⁵² for a structure that does contain a
solution), so only the comparison between the two columns means anything.

</details>

## Quick start

Requirements: `gcc` with OpenMP, Python 3.10+ and `numpy`.

```bash
# build the search engine
gcc -O3 -march=native -fopenmp -o search/engine search/engine.c

# 1. verify the published order-2396 matrix (a few seconds)
python3 analysis/check_hanson.py

# 2. find and verify a Hadamard matrix of order 140, end to end
SOL=$(./search/engine search/example_n35.spec 40000 1 1 | grep SOLUTION | cut -d' ' -f2-)
python3 verify/make_cert.py 5 "$SOL" /tmp/cert.json /tmp/H140.txt

# 3. check any +/- text matrix
python3 verify/check_matrix.py /tmp/H140.txt
```

<details>
<summary><b>Reproduce the border catalogue and the census</b></summary>

```bash
python3 analysis/qpatterns.py
python3 analysis/border_equiv.py
python3 analysis/build_borders.py

python3 search/census.py data/open_n_le_2999.txt 12 > results/census_t12.jsonl
python3 search/run_census.py results/census_t12.jsonl results/runs.jsonl 7.5
python3 search/estimate.py results/census_t12.jsonl results/estimates.jsonl 13.05 300
python3 analysis/calibrate.py 600
```

</details>

## Repository layout

```
verify/     theorem7.py       assemble a bordered matrix from a certificate, check H Hᵀ = nI exactly
            make_cert.py      sequences from the engine -> certificate -> verified matrix
            check_matrix.py   stand-alone check of a +/- text matrix
search/     engine.c          exact four-list join (C, OpenMP)
            census.py         enumerate structures that pass the row-sum arithmetic
            estimate.py       heuristic solution-count estimate, for ranking
            run_census.py     run the engine over census rows, cheapest first
analysis/   qpatterns.py      classify coset-sum patterns for index 6
            border_equiv.py   derive borders for all patterns of the solved type
            calibrate.py      compare the 2396 and 2876 structures
data/       borders_type3.json            the 432 borders
            hanson_2396_certificate.json  published certificate (CC BY 4.0)
            open_n_le_2999.txt            open values of n used by the census
results/    census, estimates, exhaustive runs, calibration, order-140 example
```

## How the search works

1. **Structure.** Take `G = Z₂ × Z₃ × K₀` and a group `U` of multipliers acting on `K₀`. Sequences are
   constant on the orbits of `U`, which cuts the unknowns from `|G|` signs to one per orbit.
2. **Coset sums.** The border fixes the sums of each sequence over the six cosets of `K₀`. Row-sum
   arithmetic (`Σ r² = 4n`) leaves only a handful of admissible patterns.
3. **Lists.** For each of the four blocks, enumerate every orbit-sign vector with the required coset sums.
4. **Join.** Each sequence is reduced to a 64-bit additive hash of its autocorrelation vector. The four
   lists are joined exactly in time `|L₁||L₂| + |L₃||L₄|` and linear memory.
5. **Verify.** Every hash match is re-checked in exact integer arithmetic, then assembled with its border
   and checked again as a full matrix.

An exhaustive run that reports zero solutions is a complete search of that list product: equal
autocorrelation vectors always hash equally, so the join cannot miss a solution.

## Roadmap

- [x] Exact verifier and assembler, validated against the published order-2396 matrix
- [x] Border catalogue for all 432 patterns of the solved type
- [x] Exact join engine and census of small structures
- [ ] Compression and meet-in-the-middle search for the order-2876 structure (GPU)
- [ ] Quotient-solution generator and lift-probability estimate for 2876
- [ ] Borders for the six remaining spectral types

## Limitations

- **No new order yet.** Everything above is tooling, verification and negative results.
- **The estimator is a ranking tool.** It treats lag classes as independent and underestimates by at
  least 50 bits on the one structure known to contain a solution.
- **One spectral type only.** A structure that is empty here could still hold a solution of another type,
  if a border for that type exists.
- **The census list is from November 2026**, so it still includes `n = 599` (order 2396), solved since.
- **Novelty is unconfirmed.** We have not seen the 432-border result published, but have not ruled out
  that others have it.

## Credits

- R. Hanson, *A Hadamard Matrix of Order 2396* (2026), [doi:10.5281/zenodo.24761030](https://doi.org/10.5281/zenodo.24761030).
  The border matrices `K`, `E` and the certificate in `data/` are his, under CC BY 4.0.
- R. Egan, I. S. Kotsireas, S. London, P. Ó Catháin, *Recent progress in the construction of Hadamard
  matrices*, [arXiv:2610.27175](https://arxiv.org/abs/2610.27175).
- K. Kumar, [vatskishan03/Hadamard](https://github.com/vatskishan03/Hadamard), for the list of open orders
  and the method notes.
- L. Alpöge, P. Voinov, S. Reynolds-Haertle, announcement of 12 August 2026 (orders 668 to 1964).

## License

Code is released under the [MIT License](LICENSE). Data taken from Hanson's work is CC BY 4.0, as noted
in `LICENSE`. Written with Claude.
