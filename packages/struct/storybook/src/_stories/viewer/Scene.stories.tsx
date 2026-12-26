/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene as the viewer builds it (viewer › Scene), over the real plugin: the toolbar, the tree, the inspector of the
// picked row. It replaced the `Mocks/Scene` design mock. The plugin reads fixtures only (the stories' read policy).

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { entitiesCif } from '@molstar/struct-plugin/testing-cifs';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type FixtureName, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { standInExtension, standInPlaces, standInState } from '../support/stand-in.js';
import { viewerHostStyle } from '../support/viewer-host.js';

const meta: Meta = { title: 'Viewer/Scene', parameters: { layout: 'fullscreen' } };
export default meta;

interface SceneOptions {
  /** Fixtures loaded before Scene opens. */
  readonly loaded?: readonly FixtureName[];
  /** The last one opened as a structure for each of its models, the first of them then set to the third. */
  readonly apart?: boolean;
  /** The kind of the node inspected at the start. */
  readonly picked?: 'representation' | 'component' | 'structure';
  /** A target focused before Scene opens, its Focus row then picked (its options in the inspector). */
  readonly focused?: string;
  /** The 1TQN-like fixture (a protein, HEM copies, waters, glycans): Entities and each entity opened, then this
   * Entities row focused as the person does (a double-click). */
  readonly entities?: string;
  readonly width?: string;
  readonly height?: string;
  /**
   * The stand-in extension composed (`support/stand-in.tsx`), its Scene other row in the structure's Other group
   * (opened): `row` shows it; `picked` picks it (its body unfolded in the inspector); `busy` presses Open (its fetch
   * runs a second, then the plot opens); `open` waits for the plot.
   */
  readonly other?: 'row' | 'picked' | 'busy' | 'open';
}

/** The first node of a kind, in tree order (a structure's components and what is under them). */
function firstOf(plugin: StructPlugin, kind: string): string | undefined {
  const scene = plugin.models.scene;
  const visit = (id: string): string | undefined => {
    for (const c of [...scene.children(id).value, ...scene.children(id, 'components').value]) {
      if (c.kind === kind) return c.id;
      const deeper = visit(c.id);
      if (deeper) return deeper;
    }
    return undefined;
  };
  for (const r of scene.roots.value) {
    if (r.kind === kind) return r.id;
    const found = visit(r.id);
    if (found) return found;
  }
  return undefined;
}

/** The 1TQN-like fixture loaded, Entities and each entity opened, then the row reading `focus` double-clicked. */
async function openEntities(plugin: StructPlugin, host: HTMLElement, focus: string) {
  await plugin.api.data.loadData({ data: entitiesCif(), format: 'mmcif', label: '1TQN-like' } as never, {
    origin: 'host',
  });
  await plugin.settle();
  const rows = () => [...host.querySelectorAll<HTMLElement>('[role="treeitem"]')];
  const open = async (r: HTMLElement | undefined) => {
    if (r?.getAttribute('aria-expanded') === 'false') r.querySelector<HTMLElement>('[data-tree-toggle]')?.click();
    await plugin.settle();
    await new Promise((done) => setTimeout(done, 50));
  };
  await open(rows().find((r) => r.textContent?.startsWith('Entities')));
  for (const label of ['PROTOPORPHYRIN', 'water', 'Man3GlcNAc2', 'xylosylated'])
    await open(rows().find((r) => r.textContent?.startsWith(label)));
  rows()
    .find((r) => r.textContent?.startsWith(focus))
    ?.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
  await plugin.settle();
}

/** The structure's Other group opened as the person opens it; the stand-in's row then picked, or its Open pressed. */
async function otherRow(plugin: StructPlugin, host: HTMLElement, step: NonNullable<SceneOptions['other']>) {
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')?.id;
  const rowOf = (key: string) =>
    host.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
  const group = rowOf(`${structure}/other`);
  if (group?.getAttribute('aria-expanded') === 'false') group.querySelector<HTMLElement>('[data-tree-toggle]')?.click();
  await new Promise((done) => setTimeout(done, 50));
  const row = rowOf(`${structure}/place:stand.row.marks`);
  if (step === 'picked') row?.click();
  if (step === 'busy' || step === 'open')
    row?.querySelector<HTMLElement>('button[aria-label="Open the stand-in plot"]')?.click();
  if (step === 'open') await plugin.settle();
}

function sceneStory(options: SceneOptions, notes: readonly string[]): StoryObj {
  return {
    render: () =>
      mock(() => {
        const real = new State<RealPlugin | undefined>(undefined);
        let viewer: StructViewer | undefined;
        let made: RealPlugin | undefined;
        let gone = false;
        onCleanup(() => {
          gone = true;
          void viewer?.dispose().then(() => made?.dispose());
          if (!viewer) void made?.dispose();
        });
        const host = (<div data-real="scene" style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const stand = standInState();
          const r = await createRealPlugin(
            options.other
              ? { spec: (base) => ({ ...base, extensions: [...(base.extensions ?? []), standInExtension(stand)] }) }
              : undefined,
          );
          if (gone) return void r.dispose();
          made = r;
          stand.plugin = r.plugin;
          const d = DefaultStructViewerSpec();
          const spec = options.other ? { ...d, extensions: [{ id: 'stand', places: standInPlaces(stand) }] } : d;
          viewer = await createStructViewer(r.plugin, host, spec, { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          for (const f of options.loaded ?? []) await r.loadFixture(f);
          await r.plugin.settle();
          if (options.apart) {
            const structures = () => r.plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
            const last = structures().at(-1)!.id;
            await viewer.run('structure.apply-hierarchy', { structure: last, preset: 'all-models' });
            await viewer.run('structure.set-model', { structure: structures().at(-5)!.id, model: 2 });
            await r.plugin.settle();
          }
          await viewer.run('view.open', { view: 'scene' });
          const picked = options.picked && firstOf(r.plugin, options.picked);
          // picked as the person picks: a click on its row (the pick is the view's state, no command)
          if (picked) {
            await r.plugin.settle();
            host.querySelector(`[data-scene-key="${picked}"]`)?.closest<HTMLElement>('[role="treeitem"]')?.click();
          }
          if (options.entities) await openEntities(r.plugin, host, options.entities);
          if (options.other) await otherRow(r.plugin, host, options.other);
          if (options.focused) {
            await viewer.run('focus.set', { target: options.focused });
            await r.plugin.settle();
            host.querySelector('[data-scene-key="focus:current"]')?.closest<HTMLElement>('[role="treeitem"]')?.click();
          }
        });
        return (
          <div style="display: grid; align-content: start;">
            {host}
            <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
            <DesignNotes notes={notes} />
          </div>
        );
      }),
  };
}

const common = [
  "check: the toolbar under the header: Preset and Styles (icon and word) run `view.open` of the command menu at their group (until MENU's menu lands, the status line says there is no such view); Search (the magnifier) shows the filter field in the toolbar's place, Escape on an empty field or ✕ brings the buttons back; the gear opens Component options, the look's defaults as the one form, each change one `look.set`.",
  'check: a row: its kind icon (a chevron when it opens), its label, its facts muted on the same line, the eye, "…"; a hidden node\'s row dims; the pointer over a row lights its atoms on the canvas (`hover.set` on the scene surface).',
  'check: the inspector under the tree keeps its height (320 px) whatever is picked; it scrolls inside.',
];

/** One structure, its cartoon inspected. */
export const OneStructure = sceneStory({ loaded: ['1cbs_full.bcif'], picked: 'representation' }, [
  'check: 1CBS with its facts ("N atoms · M chains"), Entities (closed: open it for a Loading row, then the entities and their chains), Sequence (its eye shows the band for this structure), Components open with each component and its representations.',
  'check: the cartoon is the picked row (the selected state); the inspector: "Polymer" (its component) with "Representation" muted and the eye; the type strip under "Type Cartoon", the swatches under "Color Chain Id" (painted from the structure), opacity in % and size in ×; then the full form: Type, Color Theme, Size Theme, each with its params button.',
  'check: a type from the strip changes the representation in place, the focus stays on the strip (EC-38); a slider is one undo step at release.',
  'check: the "…" of a component: Focus, Rename (a field over the row: Enter keeps it), Remove; of the structure: Preset ›, Focus, Reset transform, Remove; Remove of the picked node closes the inspector (EC-37).',
  ...common,
]);

/** 1CBS focused on REA: the surroundings drawn (`focus.behavior.surroundings`), the Focus group, its inspector. */
export const Focused = sceneStory({ loaded: ['1cbs_full.bcif'], focused: 'ligand' }, [
  "check: the canvas: REA as ball and stick, the residues within 5 Å of it as thinner ball and stick, the rest as before (v5's focus look).",
  'check: the Focus group last, open: the focused row only, named REA 200 | A, never "ligand" (its radius as facts, Keep this view and Clear focus on it); nothing offered there (focusing is Entities\' and the canvas\'); a Recent fold once something else was focused.',
  "check: the focused row is picked: the inspector's pinned header names the focus with Frame again, Keep this view and Clear focus; the form: Surroundings (Å), Show Interactions, Frame; a radius change redraws the surroundings, the camera stays.",
  "check: below it, the Surroundings row first (drawn, Turn off), then v5's params (Target, Surroundings, Non-covalent Int., Exclude Target, hydrogens, light, material, clip, interior, animation); Turn off removes the drawing and says so with Turn on.",
  'check: Show Interactions draws the interactions; Clear focus empties the focused row, the drawing and the inspector; Keep this view adds a "Focus" component under Components.',
]);

/** A 1TQN-like structure: Entities' leaves, the glycans' SNFG symbols, HEM focused from Entities. */
export const Entities = sceneStory({ entities: 'HEM 508 | A [B in the file]', height: '900px' }, [
  'check: Entities open: Cytochrome P450 3A4 with its chain A; PROTOPORPHYRIN IX CONTAINING FE with a row per copy, "HEM 508 | A [B in the file]" and "HEM 509 | B [F in the file]" (label and author ids where they differ); water with "A [C in the file]" and "B [G in the file]".',
  'check: the glycans: "Man3GlcNAc2" (no description: named by its saccharides) with NAG as blue squares, BMA and MAN as green circles; "xylosylated glycan" with XYS an orange star and ZZZ the unknown flat hexagon; each symbol\'s tooltip its name ("β-D-mannopyranose (BMA)").',
  'check: HEM 508 focused by a double-click on its row: the Focus group holds "HEM 508 | A [B in the file]" only; its "…" in Entities: Focus, Add to the focus, Select.',
  "check: a hairline between the tree and the inspector, the inspector's header a step under it on the inset.",
  ...common,
]);

/** Nothing loaded. */
export const Empty = sceneStory({}, [
  'check: "Nothing loaded. Open Home or drop a file here." with Open Home; the inspector says nothing (there is no row to pick).',
  ...common,
]);

/** Two structures of one entry: same names told apart. */
export const SameNames = sceneStory({ loaded: ['1cbs_full.bcif', '1cbs_full.bcif'], picked: 'structure' }, [
  'check: the second load is skipped as loaded already (the status line offers Load a copy): with a copy, the rows read "1CBS" and "1CBS (2)" (EC-32); the picked structure shows its facts.',
  ...common,
]);

/** Two structures: each row begins with its number (plugin › Scene › Numbers); One structure has none. */
export const Numbers = sceneStory({ loaded: ['1cbs_full.bcif', '1crn.cif'] }, [
  'check: "#1 1CBS" and "#2 1CRN"; removed, the one left has no number; back with Undo.',
  'check: a structure\'s "…" has "Copy #1".',
  ...common,
]);

/** Five structures. */
export const NumbersOfFive = sceneStory(
  { loaded: ['1cbs_full.bcif', '1crn.cif', '1tup.bcif', '1grm_updated.cif', '1cbs_updated.cif'] },
  ['check: #1 to #5 in the order loaded; remove #2: the others keep theirs.', ...common],
);

/** An ensemble opened as a structure for each of its models: by their places, each said by the model it shows. */
export const NumbersOfModels = sceneStory({ loaded: ['1cbs_full.bcif', '1grm_updated.cif'], apart: true }, [
  'check: "#2.1 1GRM model 3", "#2.2 1GRM model 2", "#2.3 1GRM model 3 (2)": #2.1 was set to show the third.',
  ...common,
]);

/** Narrow: a sheet. */
export const Narrow = sceneStory(
  { loaded: ['1cbs_full.bcif'], picked: 'representation', width: '380px', height: '720px' },
  [
    'check: below the compact width the viewer is a bottom sheet; the tree and the inspector stack, nothing overflows at 380 px.',
    ...common,
  ],
);

const other = [
  'check: Other, opened: the stand-in’s row after the structure’s own other rows: its icon, its label cut with an ellipsis before its buttons (never under them), "2 marks" muted on the same line, Open (`panel-right`) and the eye at the end.',
];

/** The stand-in's Scene other row in the structure's Other group (`support/stand-in.tsx`). */
export const OtherRow = sceneStory({ loaded: ['1cbs_full.bcif'], other: 'row' }, [
  ...other,
  'gesture: the eye hides its marks (the row dims); Enter or a double-click on the row runs Open.',
]);

/** Picked: the inspector, its body unfolded under the row, the primary action. */
export const OtherRowPicked = sceneStory({ loaded: ['1cbs_full.bcif'], other: 'picked' }, [
  ...other,
  'check: the inspector: the row in the pinned header (label, line, Open, eye), the fold open with the stand-in’s body (a Marks slider), "Open the stand-in plot" as its primary action at the foot.',
  'gesture: drag the slider: one `stand.ping` after the drag stops (the strip); fold it mid-drag: nothing runs (EC-224).',
]);

/** Open pressed: busy while its fetch runs (a second), then the plot. */
export const OtherRowBusy = sceneStory({ loaded: ['1cbs_full.bcif'], other: 'busy' }, [
  ...other,
  'check: during its first second the row shows the spinner and Open is greyed; then the plot opens in the panel’s place.',
]);

/** Open done: the stand-in's plot as a stage pane in the panel's place. */
export const OtherRowOpen = sceneStory({ loaded: ['1cbs_full.bcif'], other: 'open' }, [
  'check: the stand-in plot in the panel’s place (its title, Pop out, Back to the panel); Back returns to Scene with its row.',
]);
