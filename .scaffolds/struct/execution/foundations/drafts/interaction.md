# Interaction: one pipeline from a pointer to every surface

**Provisional: for review with the other drafts.**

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
- **Click** goes through the bindings (events.md: `config.bindings`, whose default is ux-principles.md's interaction
  matrix): the binding's command runs with the click's target, then `plugin.events.click` fires with the command it ran.

### Granularity, per gesture

The level a pick is normalized to before it becomes a target:

| Gesture | Default level | Configuration |
|---|---|---|
| hover | residue | `config.interaction.granularity.hover` |
| click (select) | residue | `config.interaction.granularity.select` |
| click with the measure tool | element | `config.interaction.granularity.measure` |
| double-click (focus) | residue | `config.interaction.granularity.focus` |
| drag (lasso, when built) | residue | `config.interaction.granularity.lasso` |

Levels: element, residue, secondary-structure element, chain, entity, model, structure, operator. A person changes the
picking level from the canvas toolbar (it sets `hover` and `select` together); a host or a tool sets any. Coarse
representations (a surface, a coarse model) pick at their own level when it is coarser.

### Label lines: one registry

```ts
interface LabelProvider {
  id: string;                          // 'core.residue', 'ext:pdbe.validation', 'ext:sb-ncbr.charge'
  priority?: number;                   // higher first (configurable per id: interaction.labels.priority)
  group?: string;                      // lines of one group merge ("2 issues")
  line(target: ResolvedTarget, ctx: LabelContext): LabelLine | undefined;   // plain text and optional parts
}
interface LabelLine { text: string; parts?: { label: string; value: string }[]; tone?: 'normal' | 'muted' | 'warning' }
```

- **Plain text, never markup** (security.md: text from data is text). A line may carry parts (label and value) a view
  lays out as a table; the default UI shows the first `config.interaction.labels.maxLines` lines and "+ N more".
- **Registered by features and extensions** (`StructFeature.labels`, composition.md); the core's: element, residue
  (auth numbering with label numbering when they differ), chain and entity, structure; extensions add theirs
  (validation issues, partial charge, genome position, NtC class, confidence).
- **Shared with Seq\***: the structure link hands Seq\*'s hover card the same lines for a residue (the plugin calls
  the registry for the residue the band hovers), so the card and the 3D label never disagree. A Seq\*-only line (a
  track's value) stays Seq\*'s.
- **Lazy and bounded**: lines are computed for the hovered target only, after `config.interaction.labels.delayMs`, each
  provider bounded by `config.interaction.labels.budgetMs` (one that overruns is skipped for that hover and counted; three in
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
| `preview` | a command preview, a preset preview, a snapshot step's preview | the preview ending |
| `search` | the command menu's target field, Seq\*'s search | the field cleared |
| `measurement` | a measurement row's hover | leaving the row |
| `marks.<owner>` | `highlight.mark` by a view or a host (F-FOCUS-5) | its owner's clear |

Selection is not a channel: it is its own mark (selection.md). Colors (2D surfaces) and priorities are configuration
(`config.interaction.channels.<name>.color`, `.priority`). A channel is written only when its target changes.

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
before release: past it, it was a rotate or a pan and does nothing to the selection (A5). A right-click (or a long
press on touch) on an atom or residue opens the **atom menu** in both modes (ux-principles.md); on empty canvas, the
canvas menu (Reset camera, Back, Select all, Clear selection, Screenshot). Neither a right-click nor Escape resets the
camera by itself.

### Code mocks

```ts
// An extension's label line.
export const ValidationLabel: LabelProvider = {
  id: 'ext:pdbe.validation', priority: 10, group: 'Validation',
  line: (t) => { const n = issuesAt(t); return n ? { text: `${n} validation issue${n > 1 ? 's' : ''}`, tone: 'warning' } : undefined; },
};

// Hover from a host's own list, lighting every surface; the same pipeline as a pointer.
myList.onHover((residue) => plugin.commands.run('hover.set', { target: residue ? { ref: '@structure-1', query: residue } : null }));

// Picking at element level for a measuring tool, and back.
await plugin.commands.run('selection.set-granularity', { gesture: 'select', level: 'element' });
```

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.interaction.granularity.hover` | residue | what a person reads first | any level |
| `config.interaction.granularity.select` | residue | the unit people select | any level |
| `config.interaction.granularity.measure` | element | measurements are between atoms | — |
| `config.interaction.granularity.focus` | residue | focus surroundings are residues | any level |
| `config.interaction.granularity.lasso` | residue | as select | any level |
| `config.interaction.pickPerFrame` | 1 per view | the pointer moves faster than frames | every pointer move |
| `config.interaction.labels.maxLines` | 6 | a label stays a glance | more; none |
| `config.interaction.labels.delayMs` | 0 for the core's lines, 120 for extensions' | the core's are cheap; others wait for a rest | a host's |
| `config.interaction.labels.budgetMs` | 2 per provider | a label never slows the pointer | a host's |
| `config.interaction.labels.priority` | each provider's own | the core's first | per id |
| `config.interaction.channels.<name>.color` | the theme's highlight colors | one look per channel | a host's |
| `config.interaction.channels.<name>.priority` | hover over preview over search over marks | the pointer wins | a host's |
| `config.interaction.touch.holdMs` | 400 | longer than a tap, shorter than impatience | a host's |
| `viewerSpec.interaction.clickSlopPx` | 4 px (10 px on touch) | a rotate is not a click (A5) | any |

## Rejected alternatives

- **`Loci` between surfaces**: not serializable, ties Seq\* and hosts to `@molstar/model`; kept inside the bridge.
- **Two label registries** (3D and Seq\*'s): they would disagree; one, with Seq\*'s own track lines apart.
- **Markup in label lines**: an injection path from data; plain text with parts.

## Consequences

- events.md: `HoverEvent.label` is the joined lines; `ClickEvent.effect` the binding's command.
- composition.md: `StructFeature.labels`; `config.bindings`; the `config.interaction.*` items.
- commands.md: `hover.set`, `highlight.set`, `highlight.clear`, `highlight.mark`, `selection.set-granularity`.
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
| One hover target for every surface; the pipeline | plugin › Interaction |
| Granularity per gesture | plugin › Interaction › Granularity |
| The label registry, plain text, shared with Seq\* | plugin › Interaction › Labels |
| Highlight channels | plugin › Interaction › Channels |
| Hover allocates nothing; marking within a frame | plugin › Performance |

## Features

In [features.md](features.md): F-HOVER-1 to F-HOVER-5.

## Edge cases

In [edge-cases.md](edge-cases.md), Interaction: EC-320 to EC-327.

## Gate questions

1. **One hover target for every surface**, `Loci` only inside the bridge: recommended yes.
2. **Granularity per gesture** with the toolbar setting hover and select together: recommended yes.
3. **One label registry shared with Seq\*'s card**: recommended yes.
4. **Touch hover by press and hold** (400 ms): recommended yes.
