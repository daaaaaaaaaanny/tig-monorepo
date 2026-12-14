# TIG Code Submission

## Submission Details

* **Challenge Name:** vehicle_routing
* **Algorithm Name:** routeforge
* **Copyright:** 2026 Daniil Demin
* **Identity of Submitter:** Daniil Demin
* **Identity of Creator of Algorithmic Method:** Thibaut Vidal
* **Unique Algorithm Identifier (UAI):** c002_a110

## References and Acknowledgments

Routeforge extends Thibaut Vidal's hybrid genetic search for capacitated vehicle routing, identified by [HGS Advance c002_a110](https://github.com/tig-foundation/tig-monorepo/blob/main/tig-algorithms/advances/vehicle_routing/hgs_advance.md). The copyright line above covers new contributions and modifications. Existing portions retain their original copyrights.

### Academic Papers

* Vidal, Crainic, Gendreau and Prins (2013), [A hybrid genetic algorithm with adaptive diversity management for a large class of vehicle routing problems with time windows](https://doi.org/10.1016/j.cor.2012.07.018).
* Vidal (2022), [Hybrid genetic search for the CVRP and the SWAP* neighborhood](https://doi.org/10.1016/j.cor.2021.105643).
* Thompson and Psaraftis (1993), [Cyclic transfer algorithms for multivehicle routing and scheduling problems](https://doi.org/10.1287/opre.41.5.935).

### Code References

* tilk, copyright 2026, [murelan](https://github.com/tig-foundation/tig-monorepo/tree/main/tig-algorithms/src/vehicle_routing/murelan), including the HGS kernel derived from hgs_epure (c002_a120) by FP Labs and its hgs_prometheus lineage. Copyright in pre-existing FP Labs work remains with FP Labs. The population, sequence, construction, crossover, split, compression and spatial decomposition code here derives from that line through Daniil Demin's earlier Tideway implementation.
* testing, copyright 2026, hgs_talos. The per-track schedules, progressive improvements and separation of search from publication informed this design.
* TIG Foundation, [vehicle routing and Solomon I1](https://github.com/tig-foundation/tig-monorepo/tree/main/tig-challenges/src/vehicle_routing). The construction implements the same objective and tie order.

## Usage

The default `null` setting runs a deterministic distance search for the 600, 800, 1000, 2000 and 3000 node tracks. Use the track's available fuel budget. The best solution saved before exhaustion is the relevant result.

* `{"target_quality":0.190452}` sets an example target of 190452 millionths. A number greater than one is interpreted as millionths. The solver stops at the first published score reaching the target. After a master pass it may also stop if the estimated remaining improvement is too small. This forecast can miss reachable targets.
* `{"early_stop":0}` disables target-based stopping. A missing or nonnumeric target has the same effect. No historical qualifying line is hardcoded.
* `phases` caps the number of district rounds from 0 to 128. Zero returns only the initial solution. See the plan in `mod.rs` for bounded experimental controls.

## Search

The first save is a feasible Solomon solution. The solver maintains prefix departures, backward latest starts, loads and time warp at each cut. Directed exchanges share their first two cut costs with 2-opt*. Route versions invalidate removal and insertion prices. Bit masks and separate owner, position, modification and test arrays reduce repeated work across offspring. Hash matches only suppress optional search. Each published solution passes the challenge's distance and feasibility check, and only strict distance improvements reach the callback.

The master borrows the challenge matrix. A grid provides local predecessor and exchange candidates. Rotating sectors and spatial clusters regroup whole routes. Within a district, the population searches with adaptive penalties, selective route exchange, order crossover, tour splitting and compression of common chains. A warm master pass reconciles the district boundaries. Sparse relocation chains can transfer customers through a third route or form a cycle, including moves that could not be accepted as separate feasible relocations.

This implementation assumes the c002 generator's depot, rounded symmetric distances, capacity and time windows. Compressed subproblems retain directed distances between chain endpoints. No clock, network, threads or filesystem are used by the solver.

## License

The files in this folder are under the following licenses:
* TIG Benchmarker Outbound License
* TIG Commercial License
* TIG Inbound Game License
* TIG Innovator Outbound Game License
* TIG Open Data License
* TIG THV Game License

Copies of the licenses can be obtained at:
https://github.com/tig-foundation/tig-monorepo/tree/main/docs/licenses
