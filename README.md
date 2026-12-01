# Lean proofs for the deadlock certificates

The project pins Lean 4.36.0 and Mathlib v4.36.0 at commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The Lake manifest pins the transitive dependencies. The compiler and axiom-check output are in `verification.txt`.

## Reproduce the checks

Install [Elan](https://github.com/leanprover/elan), extract the archive, and run the following commands from this directory.

```sh
lake exe cache get
lake build
```

To print the axiom dependencies directly, run the following file checks after the Mathlib cache is available.

```sh
lake env lean RouteExchangeCertificate.lean
lake env lean OnlinePacking.lean
lake env lean PortalTerminalCut.lean
lake env lean AxialExchangeCertificate.lean
```

The checks reported only `propext`, `Classical.choice`, and `Quot.sound` for all nine declarations with `#print axioms` commands.

## What is formalized

| File | Main checked statement |
| --- | --- |
| `RouteExchangeCertificate.lean` | `RouteExchangeCertificate.forcedRetreat` proves the route-order exchange obstruction for two continuous progress traces. |
| `OnlinePacking.lean` | `OnlinePacking.fourAircraftBlocked` combines the lateral packing bound with a continuous first-boundary argument for the four-aircraft obstruction. |
| `PortalTerminalCut.lean` | `PortalTerminalCut.noCrossing` proves the separator obstruction for a continuous trajectory. |
| `AxialExchangeCertificate.lean` | `AxialExchangeCertificate.forcedRetreat` proves the straight-axis two-aircraft special case. |

The Lean statements take the geometric and continuity hypotheses as explicit premises. The online implementation is responsible for establishing those premises for the map and aircraft under consideration. These files formalize the geometric certificate implications listed above. The trajectory optimizer, braking implementation, and experimental results are evaluated separately in the paper.

## Browser check

`editor-links.json` provides three links for the [Lean Web Editor](https://live.lean-lang.org/), together with the SHA-256 hash of the source text after LF line-ending normalization. Each link embeds the matching source file in its URL fragment according to the [Lean4Web sharing format](https://github.com/leanprover-community/lean4web/blob/main/doc/Usage.md). The editor evaluates it with the service’s current stable Mathlib project. Use the pinned project above to reproduce the exact toolchain and dependency set.
