# Plan: foundations

The items are [checklist.md](checklist.md); the current state is [state.md](state.md).

Work id `foundations`. Before any package is created: what the Struct\* viewer is (its features, as invariants, and
the edge cases they must survive), how it feels (the UX principles), how it is built (the headless plugin, its
context and managers, commands, the session, the spec composition and the default UI over it), what `@molstar/ui`
gains, and how the Storybook is organised; each visible part with a mock, each API with a code mock. The author's words
that set it are in [sources/author](../../sources/author/README.md).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | features, edge cases, UX principles, designs, UI and code mocks |
| (next) | the slicing plan | the implementation split into slices, from the agreed designs |
| (after) | slices | the plugin, the viewer, the app, the extensions' Struct\* UIs |

## How this work runs

- Drafts in `drafts/`, each with its mocks; agreed by the author into `design/<topic>.md` at gate 0.
- The feature inventory is read from the existing viewers, the classic plugin, the extensions and the bases, by parallel
  read-only agents; their notes stay in the orchestrator's scratchpad and never land here. The drafts are written as
  invariants (the author, 2026-11-24).
- Mocks are stories under `Struct*/Viewer/Design/Mocks/` in a Storybook package created for them, crude on purpose,
  fake data, no package imports them.

## Done when

Every draft below is agreed into `design/`, with its mocks played at the gate; the features catalog has a row per
feature with an id; the edge-case catalog has an item per case with an id; the list of `@molstar/ui` additions has the
author's answer per item; the next work's plan (the slices) is drafted.

## Gate 0

Asked at the gate, each with a recommendation in its draft:

1. The session tree's shape and how much of a v5 session translates (session draft).
2. Which `@molstar/ui` additions to make, each a public API change (packages draft).
3. Which features are deferred past the first version (features draft).
4. Whether Seq\*'s `queries` module moves into the shared package for Struct\* (selections).

## Stages

### Stage 0: inventory (read-only)

Five agents read: the structure-side features, the shell and application features, the classic plugin's managers and
its session format, the extensions, and the bases (`@molstar/ui`, MolViewSpec, Seq\*). Their notes are the input of the
drafts.

### Stage 1: drafts

| Draft | Covers |
|---|---|
| `features.md` | one row per feature (id `F-<area>-<n>`): what the user or host can do, invariant; keep, new or deferred |
| `edge-cases.md` | the catalog (`EC-<n>`): situation, behavior; custom parameter UI, long and many rows, empty, failure, large data |
| `ux-principles.md` | the viewer's UX on top of `@molstar/ui`'s foundations: layout, density, selection grammar, feedback, keyboard, motion |
| `packages.md` | the packages, their layers and imports; what is reused from the classic plugin; what `@molstar/ui` gains |
| `plugin-context.md` | the context, its managers as reactive models, ports, lifetime, settle; headless |
| `commands.md` | the command surface: ids, params, undo, how the UI and a host call them; code mocks |
| `composition.md` | the spec composition: the default, a minimal plugin, a custom UI; extensions as entries; code mocks |
| `session.md` | the session as a `repr` tree, snapshots, assets, and the v5 translation on open |
| `formats.md` | loading: structures, volumes, MolViewSpec, SeqViewSpec, drag and drop, URL parameters |
| `views.md` | the default UI: the shell's panes and tabs, each panel, the splash and the empty stage |
| `extensions.md` | how an extension adds to the plugin and the UI; each supported extension's UI placement |
| `storybook.md` | the Struct\* group's organisation: Viewer › Design (pages) › Mocks, Components, Viewer, Extensions |

### Stage 2: mocks

One mock per visible part (`views.md`, `extensions.md`), built by fast lanes beside the drafts, and the code mocks
(`composition.md`, `commands.md`) as type-checked sketches.

### Gate 0

The drafts and mocks played and agreed; then the slicing plan is drafted as the next work.

## Out of scope

Agent tools (the author: "no agentic assistant support"); writing v5 session files; the Dynamic DB example.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `storybook/packages.ts`, the root `AGENTS.md`, this work folder.
