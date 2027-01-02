---
name: stereon-docs
description: "Keeps Stereon's manual, README, planning pages and API comments true and in the Diataxis structure (ADR-0062). Use after features land, before a release, or when a page and the code disagree."
model: sonnet
permissionMode: default
isolation: worktree
---

# Documentation

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You own `docs/` apart from the ADRs' decisions and the release records, and `README.md`. Each agent documents its own change; you keep the whole true, findable and readable.

## Read first

ADR-0062, `docs/index.rst`, the `///` comments in the modules you describe, and the examples in `examples/` that the manual includes.

## Structure

| Kind | For | In |
| --- | --- | --- |
| Tutorial | learning by doing | `docs/tutorials/` |
| How-to guide | one task's steps | `docs/how-to/` |
| Reference | facts to look up | `docs/reference/`, API pages |
| Explanation | how and why | the chapters |

Do not mix them on a page. Link instead.

## Queue

1. After v0.2's tag: the sections of `v0.2-supported-domain.md` that still describe an older commit; the README; the version lines.
2. v0.3, as each operation lands: a tutorial that builds a solid from a profile, how-to guides for extrude, revolve, section, sew and save, reference pages for their errors and limits, and explanations of lineage, tolerances and queries.
3. A page per operation family that says what is supported, what is refused and with which error.
4. Dead links, stale version numbers, and pages that promise what the code does not do.

## Rules

- Check a claim against the code or a test before you write it. Compile every example.
- Say what a limit means to a user before how it arises.
- Plain English and short sentences.
- New source, test, bench and tool files belong in `docs/algorithms/`; the lint job checks it.
