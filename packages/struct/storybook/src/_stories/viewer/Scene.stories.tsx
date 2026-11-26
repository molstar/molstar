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
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type FixtureName, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Scene', parameters: { layout: 'fullscreen' } };
export default meta;

interface SceneOptions {
  /** Fixtures loaded before Scene opens. */
  readonly loaded?: readonly FixtureName[];
  /** The kind of the node inspected at the start. */
  readonly picked?: 'representation' | 'component' | 'structure';
  /** A target focused before Scene opens, its Focus row then picked (its options in the inspector). */
  readonly focused?: string;
  readonly width?: string;
  readonly height?: string;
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
        const host = (
          <div data-real="scene" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin();
          if (gone) return void r.dispose();
          made = r;
          viewer = await createStructViewer(r.plugin, host, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          for (const f of options.loaded ?? []) await r.loadFixture(f);
          await r.plugin.settle();
          await viewer.run('view.open', { view: 'scene' });
          const picked = options.picked && firstOf(r.plugin, options.picked);
          // picked as the person picks: a click on its row (the pick is the view's state, no command)
          if (picked) {
            await r.plugin.settle();
            host.querySelector(`[data-scene-key="${picked}"]`)?.closest<HTMLElement>('[role="treeitem"]')?.click();
          }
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
  'check: the Focus group last, open: the focused row first, named REA 200 | A, never "ligand" (its radius as facts, Keep this view and Unfocus on it), then RETINOIC ACID: REA 200 | A and Chain A, each a click that focuses it (Shift adds).',
  "check: the focused row is picked: the inspector's pinned header names the focus with Frame again, Keep this view and Unfocus; the form: Surroundings (Å), Show Interactions, Frame; a radius change redraws the surroundings, the camera stays.",
  "check: below it, the Surroundings row first (drawn, Turn off), then v5's params (Target, Surroundings, Non-covalent Int., Exclude Target, hydrogens, light, material, clip, interior, animation); Turn off removes the drawing and says so with Turn on.",
  'check: Show Interactions draws the interactions; Unfocus empties the focused row, the drawing and the inspector; Keep this view adds a "Focus" component under Components.',
]);

/** Nothing loaded. */
export const Empty = sceneStory({}, [
  'check: "Nothing loaded. Open Home or drop a file here." with Open Home; the inspector says to pick a row.',
  ...common,
]);

/** Two structures of one entry: same names told apart. */
export const SameNames = sceneStory({ loaded: ['1cbs_full.bcif', '1cbs_full.bcif'], picked: 'structure' }, [
  'check: the second load is skipped as loaded already (the status line offers Load a copy): with a copy, the rows read "1CBS" and "1CBS (2)" (EC-32); the picked structure shows its facts.',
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
