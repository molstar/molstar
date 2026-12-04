# Lane HOVER: hover channels, marks, `plugin.events`, label lines

**Model**: strong (a hot path with an allocation bound). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch
`struct/hover`. Starts after SEL's merge. Beside you: DATA, CANVAS.

**Why**: stage B, wave 4 ([plan](../plan.md)); [interaction.md](../../../design/interaction.md),
[events.md](../../../design/events.md); split from the slicing plan's SEL (Gate 0, 9). Rows F-HOVER-\*, the plugin part
of the label lines; F-API-4.

**Read first**: interaction.md (The pipeline, Granularity, Label lines: one registry, Highlight channels, Performance);
events.md (`plugin.events`, Pointer events: serializable targets, Cost: nothing when nobody listens);
[selection.md](../../../design/selection.md) (Hover, highlight, selection, focus, marks);
[plugin-context.md](../../../design/plugin-context.md) (Performance: hover); ui's `inlineHtml` (slice-0); the code mocks
`code/api/{events,interaction}.ts`.

**Items**, a commit at each:

1. **`plugin.events` complete**, `plugin.on` with filters, through the bridge's streams (your lines in your report).
   Proof: `events/_test/events.test.ts`.
2. **`models.hover`** updated in place, its target and label computed when read. Proof: tests.
3. **Label lines**: one registry, the `html` format for ui's `inlineHtml`, providers under 0.1 ms. Proof: tests.
4. **Highlight channels and marks**, coalesced. Proof: tests.
5. **The allocation case**: `hover.quick.ts` on the shared harness (1cbs, 200 moves): 0 B with no listener, one object
   with one; its `test:perf` script in your report. Proof: `pnpm -C packages/struct/plugin test:perf`.
6. **Pointer bindings** (events.md, Changing behavior: bindings and commands; interaction.md, Click): `config.bindings`
   (`<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id or `null`), its default the interaction matrix;
   `config.interaction.clickMode` (`interact` | `select`); `config.events.doubleClick`; `clickSlopPx`. A click runs its
   binding's command with the click's target, then `plugin.events.click` fires with the command it ran. The engine's
   own click behaviors (focus and select on click) are left out of the engine spec, so a click acts once, through the
   bindings. Proof: tests "a click in Interact focuses, in Select selects", "a gesture bound to `null` does nothing",
   "a gesture bound to a host's command runs it", "the engine's own click behaviors are off", "a drag past the slop is
   no click".
7. **Spec sections**: interaction's and events' plugin rows. Proof: the sections.

**How**: host neutral (the pointer is the host's; the plugin reads events); the engine's own hover allocations are
graphics work, not yours (plugin-context.md, Performance); probes for typed events.

**Where**: a worktree on `struct/hover`. Touches `src/events/`, `src/features/hover/`, `src/models/hover*`, the engine spec's behavior list (your lines). Hot files
never touched. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin`; the `test:perf` case; `npx tsc -b`; `pnpm lint`;
`pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; the allocation numbers; hot-file lines; drift
and followups.
