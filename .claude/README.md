# Claude Code agents for Stereon

One agent per job, from closing v0.2 to releasing v0.3 "Solids". The definitions are in [`agents/`](agents/), and the rules they all share are in [`agent-rules.md`](agent-rules.md). ADRs and the acceptance ledgers stay authoritative; an agent's page changes no kernel contract.

## The team

| Agent | Job | Writes in | Wave |
| --- | --- | --- | ---: |
| `stereon-release` | Release check, evidence, release report, version pull request; never tags | release records, `bench/reports/` | 0 |
| `stereon-ci` | Red checks, CI time, workflows | `.github/workflows/`, presets, `cmake/`, `tools/check_*` | 0 |
| `stereon-coordinator` | Plan, ownership, order, v0.3 ledger | `docs/planning/` | 0 |
| `stereon-reviewer` | Prepares the owner's Tier B and C reviews | nothing in the code | 0 |
| `stereon-topology` | Builder, Euler operators, validity, lineage, 0.3-CG3 | `src/topo/` | 1 |
| `stereon-construction` | Faces with holes, polyhedra, extrude, cone, torus, revolve | `src/build/` | 1 |
| `stereon-queries` | ADR-0051: adjacency, convexity (0.3-F1), canonical surfaces (0.3-F2), #525 | new query sources | 1 |
| `stereon-machining` | Certified discretisation, ray–face, tri-dexel | `src/mesh/`, new `Stereon.Dexel` | 1 |
| `stereon-intersections` | Defects and the limits carried over from v0.2 | `src/intersect/`, `src/surface/Certify.cpp` | 1 |
| `stereon-verification` | Own oracles, attacks, OCCT, corpus | `tests/occt/`, `corpus/`, inventory | 1 |
| `stereon-persistence` | Whole shapes in `.stn` | `src/io/`, `tools/stn-dump/` | 2 |
| `stereon-tolerance` | ADR-0050, step 0.3-T3 | new healing sources | 2 |
| `stereon-sections` | Section, imprint, classification | `src/boolean/` | 2 |
| `stereon-sensitivities` | Derivatives and the AD gate, #528 | linearisation sources, `tests/ad/` | 2 |
| `stereon-sweeps` | Trimming, sewing, sweep, loft | new files in `src/build/` | 3 |
| `stereon-performance` | Gates, slow contacts, B3 | `bench/` | as needed |
| `stereon-docs` | Manual and README | `docs/` | as needed |

One writer per file at a time. Each agent also writes the tests of its own sources. A change to a shared type or module interface is assigned by the coordinator first.

## Waves

- **0, now.** Close v0.2. Until its tag exists, nobody writes v0.3 kernel code to `main`.
- **1, after the tag and the owner's approval of the v0.3 ledger.** The base the rest stands on: lineage and validity, the first planar solids, face adjacency, ray–face intersection, and the oracles to check them.
- **2.** What needs wave 1: gaps and healing, sections, saving shapes, derivatives of the new operations.
- **3.** Trimming, sewing, sweep and loft, then the tri-dexel conversion and the release.

A wave is an order of dependence, not a date. Run three or four writing agents at once at most; CI is the bottleneck.

Several ADRs that v0.3 builds on are still *Proposed*. The coordinator lists them, and the owner decides them before the code that needs them merges.

## Starting an agent

Each in its own terminal, from a checkout that holds these files:

```bash
claude --agent stereon-coordinator
claude --worktree topology --agent stereon-topology
```

`--worktree` gives the session its own checkout. Ask the agent to confirm its directory, branch and base commit before it edits. `isolation: worktree` in a definition does the same when the agent runs as a subagent, but members of an Agent Team can share the lead's checkout, so use a team for planning and reviews only.

### First message for the coordinator

> Read `.claude/agent-rules.md` and your own page. Check on GitHub whether v0.2 is tagged, what is open and whether `main` is green. Then show me: what is left of v0.2; a draft of the v0.3 acceptance ledger with what v0.3 will not do; the proposed ADRs I have to decide, with your recommendation for each; and which agents to start first with which task. Change nothing until I answer.

### First message for any other agent

> Read `.claude/agent-rules.md` and your own page. Confirm your worktree, branch and base commit. Take the first open item of your queue, or the one the coordinator gave you. Before you write code, tell me its supported domain, what it will refuse, how you will check it independently, and what you need from others.

## The v0.2 agents

The seven `stereon-v02-*` files are the release team of v0.2 and hold what they learned. Their task lists are out of date. Start the agents above instead: `ci`, `coordinator`, `performance`, `sensitivities` and `verification` succeed those of the same name, and `stereon-intersections` succeeds `ssi` and `curves`.
