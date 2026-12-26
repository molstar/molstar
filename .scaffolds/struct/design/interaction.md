# Interaction: one pipeline from a pointer to every surface

## Intent

A person points at an atom and it lights on every surface (3D, the scene panel, the sequence band, the selection
summary), the hover label says what it is in Mol\* words with whatever the loaded extensions know about it
(validation, a charge, a genome position), and a click does what the bindings say. A host gets the same through
events. This draft says how that pipeline works headless and with a canvas, who owns each step, how extensions add
label lines, how granularity and highlight channels are configured, and what it costs.

The plugin's part: picking (through the engine), the hover model, highlight channels, label providers, bindings, the
pointer events. The viewer's: the hover label view, the row and band highlights it draws from the plugin's state.

## Precedents

- **The Mol\* plugin engine's interactivity** (pick → `Loci` normalized to a granularity → highlight and select marks
  on every representation; a label manager with prioritized providers): taken, picking, marking and the provider
  shape (a label from a location, a priority, a group). Not taken: a `Loci` as the shared currency between surfaces,
  label providers that return markup, a single granularity for every gesture.
- **Seq\*'s hover contract** (one hover per viewer, a hover card with lines, the structure link's `onHover`): taken, the
  card's lines are this draft's label lines, through one registry.
- **Desktop 3D tools** (picking level per gesture, a hover status line): taken, granularity per gesture.

## Decision

### The pipeline

```
pointer on a view ──► engine pick (one per frame) ──► normalize to the gesture's granularity
     │                                                          │
scene row / band / summary / command ──► Target ────────────────┤
                                                                ▼
                         plugin.models.hover (current Target, or none)   ── state
                         plugin.events.hover (the occurrence)            ── event (events.md)
                                                                │
                   ┌────────────────────┬───────────────────────┼──────────────────────┐
                   ▼                    ▼                       ▼                      ▼
         highlight channel 'hover'   label lines           scene rows lit         sequence band lit
         (marks on every view)     (the providers)       (by the scene model)   (through the link)
```

- **One hover for the plugin**: whatever surface it came from, the hover is one `Target` (a ref and an address,
  selection.md), so every surface reads one state. A surface never lights another directly.
- **Picking** is the engine's (one pick per frame per view, `config.interaction.pickPerFrame`), turned into a `Target` at the
  bridge; with no canvas (headless) hover comes only from surfaces and commands (`hover.set`, `highlight.set`), and the
  pipeline below it is the same, so it is tested in Node.
- **Click** goes through the bindings behavior (`core.behavior.pointer-bindings`, events.md; its table's default is
  ux-principles.md's interaction matrix): the gesture reaches it first, the binding's command runs with the click's
  target, then `plugin.events.click` fires with the command it ran. A host's own gesture behavior runs after it, in
  registration order; a host that wants a click to do only its own thing patches the table or replaces the behavior.
  The bindings read the click mode (`models.selection.mode`): in Interact a plain click focuses and a modifier
  selects; in Select a plain click toggles (adds, or removes what is all selected: v5's; the author, 2026-11-27) and a double
  click focuses (ux-principles.md, 2). Shift+click extends and
  Cmd/Ctrl+click toggles in both modes and on every surface.
- **A tool** (`tool.set`, G1-1, SELECTION, 2026-11-26) claims the canvas's clicks while it is on: the bindings yield the
  canvas to it (`core.behavior.tool`), each click on something is its pick (`tool.pick`, at its level, any modifier,
  never a double click), so its clicks never change the selection (EC-345); Escape on the canvas, `tool.clear` or
  another tool end it, and the bindings act again. While one is on, one chip over the canvas says so, the same for
  every tool (measure, clip, move): its modes (the measure tool's kinds: distance, angle, dihedral, label), its name,
  what to click, what it has so far, Esc and Done (CLIPPING, 2026-11-26). The measure tool's picks are any part, a
  point at the centre of its bounding sphere (v5's): a pick never errors for not being one atom.
- **A plot in a stage pane** (a PAE matrix, a contact map) is a surface like the band: its crosshair is `hover.set`
  with the pair's target, so it lights every surface; a box dragged on it is `highlight.mark` owned by the plot (two
  tones: the aligned and the scored range); a click on a cell selects the pair (`selection.set`, an act with Restore
  after), a drag only marks. A plot never changes the selection by hover or drag (EC-226).

### Granularity, per gesture

The level a pick is normalized to before it becomes a target:

| Gesture | Default level | Configuration |
|---|---|---|
| hover | residue | `config.interaction.granularity.hover` |
| click (select) | residue | `config.interaction.granularity.select` |
| click with the measure tool (any tool on: its level; G1-1, SELECTION, 2026-11-26) | element | `config.interaction.granularity.measure` |
| double-click (focus) | residue | `config.interaction.granularity.focus` |
| drag (lasso, when built) | residue | `config.interaction.granularity.lasso` |

Levels: element, residue, secondary-structure element, chain, entity, model, structure, operator. A person changes the
picking level from the canvas toolbar, which sets `hover` and `select` together (`viewerSpec.interaction.levelSets`:
`hover-and-select`; `select` alone for a host whose hover stays fine-grained); a host or a tool sets any gesture
whose pick reads a level at run time (selection.md: `select` first).
Coarse representations (a surface, a coarse model) pick at their own level when it is coarser.

### Label lines: one registry

```ts
interface LabelProvider {
  id: string;                          // 'core.residue', 'ext:pdbe.validation', 'ext:sb-ncbr.charge'
  priority?: number;                   // higher first (configurable per id: interaction.labels.priority)
  group?: string;                      // lines of one group merge ("2 issues")
  line(target: ResolvedTarget, ctx: LabelContext): LabelLine | undefined;
}
interface LabelLine {
  text: string;
  format?: 'text' | 'html' | 'markdown';   // what `text` is; 'text' when absent
  parts?: { label: string; value: string }[];
  tone?: 'normal' | 'muted' | 'warning';
}
```

- **The line says its format** (the author, 2026-11-25: "label provides should support inline html as well (with save
  parser), and "mutliline" rendered as markdown ... maybe be explicit about it in LabelLine what format it is?"). The
  provider knows what it wrote, so the format is the line's, never guessed from the text:
  - `text` (the default): shown as it is.
  - `html`: inline markup (bold, italic, sub- and superscript, small, a line break). The default UI shows it as its text
    (`lineText`: tags dropped, character references decoded); never `innerHTML`. A host that draws the markup itself
    allows those tags only, their attributes dropped. The engine's labels are `html` (`engine.labels`). A provider
    escapes the data it puts into its markup (a name, a chain id: security.md, text from data is text).
  - `markdown`: several lines (a short table, a list) through `@molstar/ui`'s `Markdown`, which parses no HTML; images
    off, links shown and inert (a hover label is never clicked).
  A host may narrow the formats (`config.interaction.labels.formats`): a line in a format left out is shown as its
  text. A line may carry parts (label and value) a view lays out as a table; the default UI shows the first
  `config.interaction.labels.maxLines` lines and "+ N more".
- **Registered by features and extensions** (`StructFeature.labels`, composition.md); the core's: element, residue
  (auth numbering with label numbering when they differ), chain and entity, structure; extensions add theirs
  (validation issues, partial charge, genome position, NtC class, confidence).
- **A particle** (F-PART-12) is a hover of its own: `HoverState.particle` (`{ list, particle, frame? }`) in place of a
  `target`, since a particle is no atoms of a structure (scene-model.md, Particle lists). The 3D mark lights that one
  particle and its list's scene row; the sequence band and the selection summary do not change. Its lines come from
  the providers' `particleLine`; the core's `core.particle` writes the particle's name in its format's words, bold
  ("Particle 12 · TS_01 · class 3"; a nested one by its path), then its target ("Target 4V4Q"), its list muted, and
  for a list with frames "Frame 3 of 40". A click focuses the camera on the particle (`particles.focus`); a modifier
  click does nothing, as a click on empty space.
- **Shared with Seq\***: the structure link hands Seq\*'s hover card the same lines for a residue (the plugin calls
  the registry for the residue the band hovers), so the card and the 3D label never disagree; the card renders the
  lines' formats with the same parsers. A Seq\*-only line (a
  track's value) stays Seq\*'s.
- **Lazy and bounded**: lines are computed for the hovered target only, after `config.interaction.labels.delayMs`, each
  provider bounded by `config.interaction.labels.budgetMs` (an extension's that overruns is counted, its line shown; three in
  a row disable it for the session with a log warning).
- The engine's label manager is wrapped as one provider (`engine.labels`) until each of its providers is ported; a
  replacement-list row in plugin-context.md.

### Highlight channels

Lit rows on every 2D surface (the scene panel, the sequence band, lists), by channel, each with its own color and
priority; in 3D, **one highlight mark with one color in v6** (A3): the engine has one highlight mark, so the channel
with the highest priority picks the target drawn there. Per-channel colors in 3D are an engine change, later:

| Channel | Set by | Cleared |
|---|---|---|
| `hover` | the hover model | the next hover, or leaving |
| `link` | a description link's hover or keyboard focus (markdown.md) | leaving the link, the description replaced, the card closed |
| `preview` | a command preview, a preset preview, a snapshot step's preview (never a plot) | the preview ending |
| `search` | the command menu's target field, Seq\*'s search | the field cleared |
| `measurement` | a measurement row's hover | leaving the row |
| `marks.<owner>` | `highlight.mark` by a view or a host (F-FOCUS-5): a plot's box, a view's ranges | its owner's unmark; closing the owner's pane (switching its tabs keeps them) |

The commands (their shapes for commands.md):

```ts
'hover.set'        { target: Target | null }                          // null: no hover
'highlight.set'    { channel: string; target: Target }                // a named channel (link, search, measurement, …)
'highlight.clear'  { channel: string }
'highlight.mark'   { owner: string; target: Target; tone?: 'primary' | 'secondary' }   // one owner, two tones
'highlight.unmark' { owner: string }
```

Selection is not a channel: it is its own mark (selection.md). Colors (2D surfaces) and priorities are configuration
(`config.interaction.channels.<name>.color`, `.priority`); a mark's two tones are the look's
(`marking.markPrimaryColor`, `markSecondaryColor`, beside the highlight and select colors: saved and undone with it).
A channel is written only when its target changes.

### Touch and pen

- **Touch**: a tap is a click; hover does not exist, so a **press and hold** (`config.interaction.touch.holdMs`) shows
  the hover label, lights the target and opens the atom menu on release (ux-principles.md), which is also how touch
  selects without modifiers (Select, Add to selection); in Select mode a tap selects and a second tap on a selected
  residue toggles it off; double-tap focuses; two fingers rotate, pinch zooms (the engine's
  controls). Targets are the compact sizes (ux-principles.md).
- **Pen**: hover where the device reports it (a pen near the screen), else as touch.

### Performance

- **The plugin's part of the hover path allocates nothing**: from the engine's hover event on (compare with the current
  target → write the channel → update the hover state in place), the hover state computes its `Target` and label only
  when read, and with no event listener no event object is made (events.md). Guard: a 1,000-hover sweep over a fixture
  at 0 B in steady state (`*.quick.ts` allocation case), with and without a listener. The engine's own per-tick
  allocations (a new event, page position and loci in `@molstar/graphics`) are outside the guard: graphics work in the
  rxjs lane (plugin-context.md, Performance).
- **Marking within a frame**: lighting a chain of a 1,000,000-atom structure (a mesoscale fixture) and clearing it each
  within one frame budget (`itWithin`, heavy lane).
- **Labels**: the core's providers under 0.1 ms for a residue; a provider past its budget is skipped (above).

### A press or a drag

A press becomes a click only if the pointer moved less than `viewerSpec.interaction.clickSlopPx` (4 px; 10 px on touch)
before release: past it, it was a rotate or a pan and does nothing to the selection (A5), nor opens a menu: a right
drag pans and never opens the canvas menu (the author, 2026-11-26: "right click + drag moves the structure, but also
shows the context menu"); the browser's own menu is suppressed on the canvas. A right-click (or a long
press on touch) on an atom or residue opens the **atom menu** in both modes (ux-principles.md); on a volume, a shape
or a particle list its Scene row's actions; on the sequence band the residue's or the sequence's; on empty canvas, the
canvas menu, by what is focused, what is selected and the mode. Rows in one order (the thing, the selection, the mode,
the view), what cannot apply left out; a menu's Select never changes the mode; the menu key opens the same ones. The
mode is told in the status line on entering it, has a key (V), and is offered in the selection bar while a selection
stands in Interact. A press that changed nothing says so in the status line. Neither a right-click nor Escape resets the
camera by itself (a focus's end gives back what it moved). Escape, after a tool and the overlays, clears the focus, then on the next press the selection (the
author, 2026-11-27; the toolbar's Clear focus does the first alone); never while typing in a field. A left click on empty canvas is v5's (the author, 2026-11-26: "double click on empty space resets
camera?"): in Interact it ends the focus, the camera and the band back where they were (the author, 2026-12-25), and with nothing focused resets the camera; in Select it clears the selection (with its Restore; Cmd/Ctrl+click resets
the camera), and a double click on nothing resets the camera in both modes (`canvas.click-empty@interact`: `focus.leave`,
`canvas.dblclick-empty`: `camera.reset`); never an error.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import type { LabelProvider, ResolvedTarget, StructPlugin } from '../api/index.js';

declare function issuesAt(target: ResolvedTarget): number;
declare const myList: { onHover(fn: (residue: string | undefined) => void): void };

// An extension's label line.
export const ValidationLabel: LabelProvider = {
  id: 'ext:pdbe.validation',
  priority: 10,
  group: 'Validation',
  line: (t) => {
    const n = issuesAt(t);
    return n ? { text: `${n} validation issue${n > 1 ? 's' : ''}`, tone: 'warning' } : undefined;
  },
};

export async function exampleInteraction(plugin: StructPlugin) {
  // Hover from a host's own list, lighting every surface; the same pipeline as a pointer.
  myList.onHover((residue) =>
    plugin.commands.run('hover.set', {
      target: residue ? { structures: ['structure-1'], select: { address: residue } } : null,
    }),
  );

  // Picking at element level for a measuring tool, and back.
  await plugin.commands.run('selection.set-granularity', { gesture: 'select', level: 'element' });
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/interaction.ts`.

## Defaults

What the pipeline draws is the default UI's, in [views.md](views.md): the hover label in Stage chrome (what is under the
pointer in Mol\* words, cut at 16 rem with a fade, never taking the pointer), the scene rows and the sequence band lit by
the hover and highlight channels, and on touch the label after a press and hold. The picking level is the toolbar's badge
(a hexagon for Residue), its menu listing Atom to Structure, then "All instances". Nothing under the pointer draws no label.
**Mock**: `Viewer/Scene` (the mock retired) (row hover), `Viewer/Sequence` (band hover) and `Viewer/Viewer` (the mock retired) (the toolbar's picking level).
**Precedent**: a desktop 3D tool's hover status line, its picking level per gesture.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.interaction.granularity.hover` | residue; the toolbar's picking level (the selection's) when composed, as v5's one level (the author, 2026-11-26: "even though i select chain granularity, it still only highlights residue") | what a person reads first; the highlight shows what a click takes | any level |
| `config.interaction.granularity.select` | residue | the unit people select | any level |
| `config.interaction.granularity.measure` | element | measurements are between atoms | — |
| `config.interaction.granularity.focus` | residue | focus surroundings are residues | any level |
| `config.interaction.granularity.lasso` | residue | as select | any level |
| `config.interaction.pickPerFrame` | 1 per view | the pointer moves faster than frames | every pointer move |
| `config.interaction.labels.maxLines` | 6 | a label stays a glance | more; none |
| `config.interaction.labels.formats` | `text`, `html`, `markdown` | the engine's labels are markup, an extension's may be a table | `text` alone (a host showing every line as its text) |
| `config.interaction.labels.delayMs` | 0 for the core's lines, 120 for extensions' | the core's are cheap; others wait for a rest | a host's |
| `config.interaction.labels.budgetMs` | 2 per provider | a label never slows the pointer | a host's |
| `config.interaction.labels.priority` | each provider's own | the core's first | per id |
| `config.interaction.channels.<name>.color` | the theme's highlight colors | one look per channel | a host's |
| `config.interaction.channels.<name>.priority` | hover over preview over search over marks | the pointer wins | a host's |
| the look's `marking.markPrimaryColor`, `markSecondaryColor` | `#c026d3`, `#8d6e63` | one owner shows two ranges (aligned, scored), apart from pLDDT | a person's (settings), a host's (`config.canvas.lookDefaults`) |
| `config.interaction.touch.holdMs` | 400 | longer than a tap, shorter than impatience | a host's |
| `config.interaction.touch.hover` | `hold` (a press and hold shows the label) | touch has no hover; a hold is the one free gesture | `off` (a tap only) |
| `viewerSpec.interaction.clickSlopPx` | 4 px (10 px on touch) | a rotate is not a click (A5) | any |
| `viewerSpec.interaction.levelSets` | `hover-and-select` | people know one picking level | `select` |
| `config.interaction.plot.click` | `select` (the pair, with Restore) | a click on a cell is an act; a drag only marks | `mark` (a click marks too) |

## Rejected alternatives

- **`Loci` between surfaces**: not serializable, ties Seq\* and hosts to `@molstar/model`; kept inside the bridge.
- **Two label registries** (3D and Seq\*'s): they would disagree; one, with Seq\*'s own track lines apart.
- **Markup in label lines**: an injection path from data; plain text with parts.

## Consequences

- events.md: `HoverEvent.label` is the joined lines; `ClickEvent.command` the command the bindings behavior started.
- composition.md: `StructFeature.labels`; `core.behavior.pointer-bindings` among the default behaviors; the
  `config.interaction.*` items.
- commands.md: `hover.set`, `highlight.set`, `highlight.clear`, `highlight.mark`, `highlight.unmark` with the shapes
  above (`tone` on `mark`), `selection.set-granularity`.
- extensions.md, Model Archive: the PAE pane's crosshair, box and cell click as above.
- plugin-context.md: the hover row of the ownership table (the plugin's model; the engine's interactivity for picking
  and marking only); `engine.labels` on the replacement list.
- formats.md, the Seq\* adapter: hover card lines from this registry.
- extensions.md: PDBe, RCSB, SB-NCBR, G3D, DNATCO, Model Archive add label providers (a "Label line" place, through
  the registry entries).

## Tensions

- **Granularity per gesture vs one picking level**: people know one level; the toolbar sets hover and select
  together, the others stay at their defaults.
- **A slow provider vs a complete label**: bounded and skipped; a person may miss a line on a fast sweep.

## Self-check

The claim: every surface reads one hover target. Negated: two surfaces need different hovers at once (a person
hovering the band while a host previews in 3D). The `preview` channel covers the host's; carried if a case needs two
pointers (two views in 7.0).

## In the specs

| Decision | Where |
|---|---|
| One hover target for every surface; the pipeline | plugin/tools › Interaction |
| Granularity per gesture | plugin/tools › Interaction › Granularity |
| The label registry, plain text, shared with Seq\* | plugin/tools › Interaction › Labels |
| Highlight channels; marks with an owner and two tones | plugin/tools › Interaction › Channels |
| A plot's hover, marks and cell click | plugin/tools › Interaction |
| Hover allocates nothing; marking within a frame | plugin/reporting › Performance |

## Features

In [features.md](features.md): F-HOVER-1 to F-HOVER-5; a particle's hover and label: F-PART-12.

## Edge cases

In [edge-cases.md](edge-cases.md), Interaction: EC-320 to EC-327.
