# Lane SPIKE: the engine wrapped headless and measured; nothing kept

**Model**: strong (the engine's core: what the plugin can wrap, save and wait on decides slice-1's shape). **Base**:
`struct-viewer` at the orchestrator's head (`git reset --hard struct-viewer` first). Branch `struct/spike`, **never
merged**: kept unmerged after the lane until slice-1's ENGINE lane writes the bare-engine baseline as a test (plan, Gate
0, 3). Beside you: UI-NOW and NAMES (disjoint files); no other lane's tests run while you take the numbers (the
orchestrator holds the seats).

**Why**: slice-0, stage 1 ([plan](../plan.md); [slicing.md](../../foundations/slicing.md), "slice-0"). The budgets of
plugin-context.md's Performance must be fixed numbers before slice-1, each fallback's trigger a separate threshold
(Guardrail 3); session.md's data level assumes every transformer's params save and open; security.md's policy assumes
the reads that bypass the asset manager are listed ("slice 0 starts the list").

**Read first**: [plugin-context.md](../../../design/plugin-context.md) (Guardrails 1–5, Lifetime, Settle, Commands and
undo, Performance, Configuration, Consequences: "Slice 0, a spike", Tensions);
[session.md](../../../design/session.md) (The data level: cells as nodes; The engine's tree is the truth; Consequences);
[security.md](../../../design/security.md) (The asset policy: "Reads that bypass the manager");
[composition.md](../../../design/composition.md) (the minimal composition); the code mocks' `api/engine.ts` and
`api/plugin.ts` (`packages/struct/storybook/src/_stories/design/code/api/`); `packages/plugin/headless` (Node capture)
and its tests for how the engine runs in Node.

**Items**, a commit at each (on your branch; the commits are the evidence, never merged):

1. **The engine wrapped headless** with the minimal spec (Guardrail 3: the registry entries a minimal composition needs,
   no dynamic behaviors beyond them), in a `spike/` folder at your worktree's root: constructed, `init()` resolved,
   1CBS loaded from `data/examples/1cbs_updated.cif` and a cartoon built, no canvas, disposed. Proof: `spike/wrap.ts`
   runs in Node and exits 0; its output.
2. **Save then open of every built-in transformer's params**: for each transformer the engine registers by default, a
   cell built with its default params (and one non-default set where the params have choices), its params written as
   JSON in the parameter definitions' spelling, read back and the cell rebuilt; the ref ↔ id map exercised (a generated
   ref starting with `-`, a MolViewSpec ref with characters repr ids reject, two refs that escape to one id). Proof: a
   table, transformer → round-trips / differs (what) / not plain JSON (which param, what kind of value), and for each
   non-JSON param a proposed serializer or "not saved".
3. **The bare engine's numbers**, on a quiet machine (`uptime` under 3), the best of three: startup in Node (constructed
   and `init()` resolved) with the minimal spec and with the engine's default spec; heap after startup (`node
   --expose-gc`, after a GC; `test-harness/src/heap.ts`'s helper where it fits); the bundle gzipped of an entry with the
   engine and the minimal spec only, built the way `packages/seq/_measure/sizes.mjs` builds Seq\*'s. Proof: the scripts
   (`spike/measure-startup.ts`, `spike/bundle-entry.ts`) and the numbers with machine, Node version and commit.
4. **The settle sources checked one by one** (plugin-context.md, Settle: commands in flight, the engine's `isUpdating` and
   task manager, lazy parts, the bridges' pending writes, custom-property computations, the focus representation's and
   volume streaming's pending updates, scheduled immediates, derived models, frames): for each, whether the engine
   exposes a signal, and a probe showing it going busy and idle. Proof: a table, source → signal (name) / none (the
   counter it needs, where in `packages/plugin` or `packages/graphics`).
5. **The reads that bypass the asset manager**: every `ajaxGet`, `fetchData`, `fetch(` or direct read in the engine's
   packages and the extensions the default composition lists, each with its file, what it reads and from what origin.
   Proof: the list (security.md's and the replacement list's row are written from it at the gate).
6. **The cost of constructed but unused managers** (plugin-context.md, Tensions): startup and heap with the managers the
   plugin ignores (Guardrail 2's "not used" rows) left as they are and, by a probe on your branch, not constructed; their
   live subscriptions counted. Proof: the two numbers and the count; whether a way to skip them is worth it, with your
   recommendation.
7. **Checkpoints**: one state-tree snapshot's time and bytes at 1CBS and at a generated tree of 10,000 cells, so
   `config.history.limit` (10) and `config.history.maxCheckpointBytes` (200 MB) can be confirmed. Proof: the numbers.

**How**:
- **host neutral**: the spike wraps; it never changes what the engine does for its other consumers. A probe that edits
  `packages/plugin/**` or `packages/graphics/**` (a counter, a skipped manager) is a probe on your branch, said so in its
  commit, never proposed as kept: the engine changes are slice-1's lanes.
- **minimal code**: throwaway, but readable enough that slice-1's ENGINE lane can lift the measurement into a test.
- **numbers, not budgets**: report what you measured and propose budgets from it with their fallback triggers as
  separate thresholds; the author fixes them at the gate.
- **no design decided**: a param that cannot be saved, a settle source with no signal, a read that cannot move onto the
  manager, is reported with options and a recommendation, never worked around.

**Where**: a worktree on `struct/spike`; everything in `spike/` and probes in `packages/plugin/**`, `packages/graphics/**`.
Nothing of it is merged. Headers on any file you add (the root `AGENTS.md`: the Mol\* header and your `@author`). Never
touch a hot file, the work folder or the scaffold; write only in your worktree and your own temporary space (the
orchestrator's scratchpad under names starting `spike-`). Never touch the network: fixtures from `data/examples/` only.

**Checks**, each its own command, green only on exit 0: `node --experimental-strip-types spike/wrap.ts` (or the
repository's way of running TypeScript in Node), each measurement script; `npx tsc -b` at your head (a probe must not
leave the tree red where the numbers are taken); `pnpm test:unit packages/plugin/headless` if a probe touched the
engine. Already red at the base: name it, don't fix it.

**Stop when** the seven items have their proofs, or the same check failed twice after a fix, or a step is refused
(report the action and why; don't work around it).

**Report** (under 900 words; it is the work's measurement record): commits; each item with its proof (the tables and
numbers inline); the machine, Node version, `uptime` at each measurement; proposed budgets for plugin-context.md's
Performance rows that depend on the bare engine (startup, heap, bundle) with each fallback's trigger; your answer on
skipping managers; the history bounds confirmed or changed; drift (where a design's assumption did not hold), gaps and
followups; how slice-1's ENGINE lane can lift the baseline into a heavy-lane test.
