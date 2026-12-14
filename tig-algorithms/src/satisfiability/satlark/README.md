# satlark

## Submission Details

* **Challenge Name:** satisfiability
* **Algorithm Name:** satlark
* **Copyright:** 2026 Daniil Demin
* **Identity of Submitter:** Daniil Demin
* **Identity of Creator of Algorithmic Method:** Alfredo Braunstein, Marc Mézard, Riccardo Zecchina, Joel Chavas, Cyril Furtlehner, Adrian Balint, Uwe Schöning, Raffaele Marino, Giorgio Parisi, Federico Ricci-Tersenghi
* **Unique Algorithm Identifier (UAI):** null

## Settings

| Track | Fuel setting | Hyperparameters |
|---|---|---|
| n_vars=5000,ratio=4267 | 5T | `null` |
| n_vars=7500,ratio=4267 | 5T | `null` |
| n_vars=10000,ratio=4267 | 5T | `null` |
| n_vars=100000,ratio=4150 | 5T | `null` |
| n_vars=100000,ratio=4200 | 5T | `null` |

Use the full track allowance. This setting is a suggested limit. The implementation has fixed internal step limits and does not read a runtime fuel counter. Local instruction counts cannot certify consumption in the TIG runtime. Hyperparameters are ignored.

## Method

The solver saves a full majority assignment on the target tracks before the expensive work. It keeps that solution if it passes all clauses. Otherwise the last save contains the search result. The solver is incomplete and can return a quality-zero assignment.

At density 4.267 an unreinforced survey estimates the logarithm of the number of clusters. The estimate per thousand variables determines how much search to buy. A low estimate can end a run after decoding. This is a heuristic and can miss satisfiable instances. Promising runs get several short, differently reinforced surveys, a break-weighted walk and residual checkpoints. An observed minimum number of defects that is too high at a checkpoint ends the walk.

At 100,000 variables the solver goes directly to a density-specific reinforcement ramp. It tries a short repair on improved decodes near feasibility, keeps the best decode and can retry with a slower ramp. Each four-clause tile reads cavities before scattering the updated products. Occurrences of the same signed literal are placed in separate tiles. Products are rebuilt periodically to limit roundoff.

The local search maintains signed occurrence offsets, one tagged XOR per clause and a pool of potentially stale defect tickets. A flip only needs to distinguish zero, one or two true peers. The parity tag routes singleton updates into break counters and other updates into scratch space. The current variable's break count is replaced by its make count. The compact path uses 16-bit clause words and byte counters where both bounds permit it. Selection uses precomputed integer weights and the high halves of products.

## References and acknowledgments

Daniil Demin's submission combines complexity-based budgeting, a portfolio of reinforcement ramps, product updates and a packed search implementation. It was developed with AI assistance. The Rust files were written for this submission. No upstream Rust files or embedded donor modules are included.

* A. Braunstein, M. Mézard and R. Zecchina developed the [survey propagation approach to satisfiability](https://arxiv.org/abs/cs/0212002).
* J. Chavas, C. Furtlehner, M. Mézard and R. Zecchina described [survey reinforcement](https://arxiv.org/abs/cond-mat/0512002).
* R. Marino, G. Parisi and F. Ricci-Tersenghi discuss [cluster complexity and backtracking survey propagation](https://www.nature.com/articles/ncomms12996). The complexity estimate informs the budget here.
* A. Balint and U. Schöning introduced [probSAT and break-based selection](https://link.springer.com/chapter/10.1007/978-3-642-31612-8_3).
* The generator uses G. Marsaglia's xorshift family with [S. Vigna's xorshift64* parameters](https://vigna.di.unimi.it/ftp/papers/xorshift.pdf).
* I inspected [tekinon, c001_a135](https://github.com/tig-foundation/tig-monorepo/tree/satisfiability/tekinon/tig-algorithms/src/satisfiability/tekinon), copyright 2026 tilk, for track routing, tiled reinforced surveys, break weights and early termination.
* I inspected [talos](https://github.com/tig-foundation/tig-monorepo/tree/satisfiability/talos/tig-algorithms/src/satisfiability/talos), copyright 2026 zhenglcc, for tagged parity, compact counters, deferred defect removal and portfolios. Its upstream credits include tilk, NVX, ChervovNikita, Fred and testing. Fred's sat_hybrid_sp128, c001_a123, is earlier TIG work on survey initialization.

## License

The files in this folder are under the following licenses:
* TIG Benchmarker Outbound License
* TIG Commercial License
* TIG Inbound Game License
* TIG Innovator Outbound Game License
* TIG Open Data License
* TIG THV Game License

See the [TIG license texts](https://github.com/tig-foundation/tig-monorepo/tree/main/docs/licenses).
