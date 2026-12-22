# ADR-0062: Diátaxis as the structure of the user manual

- **Status:** Accepted (2026-12-21)
- **Date:** 2026-12-18
- **Owner:** Onur Tuncer
- **Phase:** 0 (cross-cutting; applies from v0.2 on)
- **Related:** ADR-0015, ADR-0034

## Context

The Sphinx manual in `docs/` grew chapter by chapter with the kernel. Its index
has three toctrees: *Getting started* (intro, building, examples), *Kernel
guide* (twenty chapters, from architecture to errors) and *Reference* (Python,
API, algorithm reference, testing, debugging, bibliography). Most *Kernel
guide* chapters mix four kinds of writing on one page: the mathematics and the
reasons behind a method, step-by-step instructions, tables of options, codes
and file layouts, and status notes. A reader who wants to build the kernel
finds the preset table between the build commands; a reader who wants the list
of error codes finds it inside a chapter on contracts. Nothing in the manual
teaches a newcomer by doing: there is no guided first build, first solid or
first intersection, only a gallery of finished example programs.

Diátaxis (<https://diataxis.fr>) separates documentation by the reader's need
into four kinds:

- **Tutorials** are lessons. They take a newcomer through a complete, safe
  piece of work that always succeeds, and teach by doing.
- **How-to guides** are directions. They take a reader who knows what they want
  through the steps of one task.
- **Reference** is description. It states facts about the machinery (options,
  codes, formats, declarations) in a fixed order, for looking things up.
- **Explanation** is discussion. It says why the kernel is the way it is: the
  mathematics, the alternatives, the guarantees and their limits.

Two constraints are specific to Stereon. First, source comments, tests,
benchmarks, tools and ADRs cite manual chapters by path and section, as in
`docs/nurbs.rst, *Fast batch evaluation*`: about sixty such citations outside
`docs/`, some in accepted ADRs, which are never edited. Second, the published
manual on GitHub Pages has no redirect mechanism, and adding one is a new
dependency.

## Options

1. **Keep the present structure.** No work, but the mixing stays and grows
   with every chapter, and newcomers still have no lesson.
2. **Move every page into `tutorials/`, `how-to/`, `reference/` and
   `explanation/` directories.** The directory tells the kind at a glance.
   It changes every chapter's URL and breaks every path citation in code,
   tests and ADRs; keeping them working needs a stub page per old path or a
   redirect extension (`sphinx-reredirects`, a new dependency), and the
   edits to source comments conflict with work in progress.
3. **Diátaxis by toctree caption, directories for new pages.** The index has
   four toctrees, one per kind. Existing chapters keep their paths and are
   listed under the kind most of their content is; the parts of a chapter
   that are another kind are split out into new pages under `tutorials/`,
   `how-to/` or `reference/` (and `explanation/` for new discussion pages).
   No URL and no citation breaks.

## Decision

Adopt option 3.

1. **Four quadrants.** `docs/index.rst` has exactly four content toctrees,
   captioned *Tutorials*, *How-to guides*, *Reference* and *Explanation*, in
   that order. Every page of the manual is in exactly one of them, or is
   reached from a page that is.
2. **What goes where.**
   - *Tutorials* (`docs/tutorials/`): lessons for a newcomer, built only from
     programs that exist in `examples/` and are run by CI, so a tutorial
     cannot drift from the code. Each states what the reader will have at the
     end, gives every step, shows the expected output, and explains only what
     the step needs, linking to Explanation for the rest.
   - *How-to guides* (`docs/how-to/`, and the existing task chapters
     `building`, `examples` and `debugging`): one task each, stated in the
     title, as steps or commands, for a reader who already knows the kernel.
     `how-to/index.rst` is the task index; it also links to the task
     sections still embedded in Explanation chapters, until they are split.
   - *Reference* (`docs/reference/`, `api.rst` and `api/`, `algorithms/`,
     `python.rst`, `references.rst`): build options and presets, error codes,
     file formats, operator tables, the API and the algorithm reference, the
     bibliography. Reference states; it does not argue or instruct.
   - *Explanation* (the existing kernel chapters, and `docs/explanation/` for
     new ones): the mathematics, the design, the guarantees, the evidence and
     the limits.
3. **API and algorithm reference.** The API reference (`api.rst`, `api/`,
   generated from the sources and the Doxygen XML by `_ext/stereon_api.py`)
   and the algorithm reference (`algorithms/`, with its source inventory and
   the documentation-coverage check of `tools/check_algorithm_docs.py`) are
   Reference and keep their paths and their checks. An algorithm page links
   to the Explanation chapter that derives the method; the chapter does not
   repeat the inventory.
4. **Stable paths.** Existing chapter files are not renamed or moved, because
   code, tests, tools and ADRs cite them by path and section. Splitting moves
   *content* out of a chapter into a new page, never the chapter itself; a
   section that something outside `docs/` cites by name stays in its chapter.
   The chapter keeps a one-line pointer where the moved content was. Content
   is never dropped in a split.
5. **Rule for new pages.** A new page is one kind. Before writing it, decide
   whether the reader is learning (tutorial), working (how-to), looking up
   (reference) or trying to understand (explanation); put it in that
   quadrant's directory and toctree. A page that needs a second kind links
   to a page of that kind instead of containing it. A new chapter that
   mixes kinds is split before review, not after.
6. **Mixed chapters already present** are split opportunistically, in
   documentation-only pull requests, one chapter at a time. The audit in the
   pull request that introduces this ADR lists what is still mixed.

## Consequences

- A newcomer has a path: Tutorials, then How-to guides, with Reference and
  Explanation to hand. Reference tables can be found without reading a
  chapter.
- The file tree does not show every page's kind: existing chapters sit at
  the root of `docs/`, and their kind is given by the toctree they are in.
  New pages show it by directory.
- Tutorials depend on example programs. A tutorial needs an example in
  `examples/` that CI builds and runs; writing one may mean adding an example
  first, in a code pull request.
- Splitting continues after this ADR. Until it is done, `how-to/index.rst`
  links into task sections of Explanation chapters, and Explanation chapters
  keep some embedded reference (the API they describe, tables of rules).
- Should the owner later prefer option 2, the toctree captions already give
  every page its directory, so the move becomes mechanical, plus stubs or a
  redirect extension for the old URLs.

## Verification

- The Docs workflow builds the manual from every pull request; the change
  that introduces this ADR adds no Sphinx warning to the build of `main`.
- `tools/check_algorithm_docs.py` and its self-test still pass: the algorithm
  inventory is untouched.
- Review checks each new page against rule 5: one kind per page, in the
  matching directory and toctree. A later tool may check that every page is
  reachable from exactly one of the four toctrees.
