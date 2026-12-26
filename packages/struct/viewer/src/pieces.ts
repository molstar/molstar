/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer's pieces (viewer › Composition, Pieces): what is smaller than a part and drawn by a view or by the frame,
// each with an id an override names: an action, a single piece of the frame, a section of Selection or Export, the
// inspector's form. They are no entries of `places`: an override leaves one out or changes it, nothing is added here.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { HoverLabelModel } from '@molstar/ui/components/hover-label/hover-label-model';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { IconRef } from '@molstar/ui/components/icon/icon';
import type { ScaleBarProps } from '@molstar/ui/components/scale-bar/scale-bar';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { EmptyMarkContext } from '@molstar/ui/stage/empty-stage';
import { holds, pressed, type When } from './guards.js';
import type { storyPlayback } from './playback.js';
import type { MenuRowContext, StructViewContext, StructViewHost } from './spec.js';
import type { CornerLegend } from './views/looks/stage-looks.js';
import type { NodeInspector } from './views/scene/scene-inspector.js';
import type { SelectionBarModel } from './views/selection/selection-bar.js';

/** What an action is about: a Scene row (`row`, `node`), the atoms (`target`), or neither (the empty canvas). */
export interface ActionContext extends MenuRowContext {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's. */
  run(id: string, args?: object): Promise<StructResult>;
}

/**
 * A built-in action (viewer › Composition, Pieces), changed in every place that offers it: a row's "…" and right-click,
 * the inspector's bar and header, the canvas's menus, the selection's bar. A field left out is the built-in's.
 */
export interface ActionPart {
  readonly place: 'action';
  readonly id: string;
  readonly label?: string;
  /** Its word in the inspector's bar. */
  readonly short?: string;
  readonly icon?: IconRef;
  /** Its order in the inspector's bar; `false`: the menus only. */
  readonly common?: number | false;
  /** Shown while this holds too, beside the built-in's own condition; one that throws leaves the action out, said once. */
  when?(on: ActionContext): boolean | ReadonlyState<boolean>;
  /**
   * What a press does in the built-in's place: its submenu, its state and its reason go with it, and so does what its
   * command needed (a view left out). What it throws is said in the log.
   */
  run?(on: ActionContext): void;
}

/** An action as an override writes it: its `when` also said once, or a state. */
export interface ActionOverride extends Omit<ActionPart, 'when'> {
  readonly when?: When<ActionContext>;
}

/** What a piece of the frame's view gets: a view's context, and what the piece shows. */
export interface FrameContext<M> extends StructViewContext {
  readonly model: M;
}

/** A single piece of the frame (viewer › Composition, Pieces): replaced by a `view` in its spot, or left out. */
export interface FramePart<M = unknown> {
  readonly place: 'frame';
  readonly id: string;
  readonly view?: ViewRenderer<FrameContext<M>>;
}

/** A built-in section of Selection or Export: left out, or ordered among its view's own (10, 20, … by default). */
export interface BuiltInSectionPart {
  readonly place: 'built-in-section';
  readonly id: string;
  readonly order?: number;
}

/** What the inspector's form edits: the picked node's params, each edit the person's (one step, undoable). */
export type InspectorFormPiece = Pick<NodeInspector, 'node' | 'kind' | 'values' | 'edit'>;

/** The controls of the inspector under a node's header and facts, for every kind of node or for `kinds`. */
export interface InspectorFormPart {
  readonly place: 'inspector-form';
  readonly id: string;
  /** The kinds of node `view` is for (`representation`, `component`); none: every kind. Nothing without a `view`. */
  readonly kinds?: readonly SceneNode['kind'][];
  readonly view?: ViewRenderer<FrameContext<InspectorFormPiece>>;
}

/** The frame's pieces and what each one's view gets as `model`. */
export interface FrameModels {
  /** The mark of an empty canvas: whether the stage is small. */
  'core.frame.empty-mark': EmptyMarkContext;
  /** What is under the pointer: its lines, none over nothing. */
  'core.frame.hover-label': HoverLabelModel;
  /** The status line, bottom left: messages, tasks, undo. */
  'core.frame.status': StructViewHost['status'];
  /** The bar while something is selected, and Restore after a clear (`state`). */
  'core.frame.selection-bar': Pick<
    SelectionBarModel,
    'state' | 'summary' | 'focus' | 'clear' | 'color' | 'showAs' | 'hide' | 'menu' | 'restore' | 'dismissRestore'
  >;
  /** A story's playback, over the canvas (`floating`) or in the Story card (`inline`). */
  'core.frame.playback': ReturnType<typeof storyPlayback> & { readonly variant: 'floating' | 'inline' };
  /** The legends of the themes in use, top right. */
  'core.frame.legends': ReadonlyState<readonly CornerLegend[]>;
  /** The question a file's unknown hosts ask: `pending`, and its `answer`, which the open waits for. */
  'core.frame.hosts-prompt': StructPlugin['models']['hostsPrompt'];
  /** The scale, bottom middle: ångströms a pixel, a length in words, its most width. */
  'core.frame.scale': Pick<ScaleBarProps, 'perPixel' | 'format'> & { readonly maxWidth: number };
}

const actions = <const I extends string>(...ids: I[]) =>
  Object.fromEntries(ids.map((id) => [id, 'action'])) as { readonly [K in I]: 'action' };
const sections = <const I extends string>(...ids: I[]) =>
  Object.fromEntries(ids.map((id) => [id, 'built-in-section'])) as { readonly [K in I]: 'built-in-section' };

const Frame: { readonly [K in keyof FrameModels]: 'frame' } = {
  'core.frame.empty-mark': 'frame',
  'core.frame.hover-label': 'frame',
  'core.frame.status': 'frame',
  'core.frame.selection-bar': 'frame',
  'core.frame.playback': 'frame',
  'core.frame.legends': 'frame',
  'core.frame.hosts-prompt': 'frame',
  'core.frame.scale': 'frame',
};

/** Every piece's id and what it is: written by hand, each one kept for 6.x. */
export const PiecePlaces = {
  // a Scene row's (viewer › Scene › Tree › Actions)
  ...actions(
    'core.node.preset',
    'core.node.focus',
    'core.node.focus-selection',
    'core.node.add-focus',
    'core.node.hide',
    'core.node.select',
    'core.node.add',
    'core.node.deselect',
    'core.node.select-points',
    'core.node.edit-measurement',
    'core.node.make-component',
    'core.node.add-representation',
    'core.node.color',
    'core.node.modify.union',
    'core.node.modify.subtract',
    'core.node.modify.intersect',
    'core.node.move',
    'core.node.clip',
    'core.node.slab',
    'core.node.legend',
    'core.node.reset-transform',
    'core.node.follow-look',
    'core.node.copy-number',
    'core.node.rename',
    'core.node.remove',
    'core.focus.frame',
    'core.focus.keep',
    'core.focus.clear',
    'core.focus.reset',
    'core.focus.again',
    'core.density.stream',
    'core.density.stop',
    'core.density.retry',
    'core.sequence.fit',
    'core.sequence.add-track',
    'core.sequence.style',
    'core.sequence.colors',
    'core.sequence.chains',
    'core.sequence.kinds',
    'core.sequence.follow',
    'core.sequence.legend',
    'core.sequence.numbers',
    'core.sequence.lens',
    'core.scene.load-density',
    'core.scene.load-file',
    'core.scene.measure',
    // Scene's toolbar (viewer › State tree, Animation)
    'core.scene-toolbar.animation',
    'core.scene-toolbar.state-tree',
    'core.scene-toolbar.undo',
    'core.place.show',
    'core.place.hide',
  ),
  // the canvas's menus and the selection's bar (viewer › Selection › Menus)
  ...actions(
    'core.atom.select',
    'core.atom.add',
    'core.atom.focus',
    'core.atom.clear-focus',
    'core.atom.surroundings',
    'core.atom.color',
    'core.atom.show-as',
    'core.atom.hide',
    'core.atom.measure',
    'core.atom.component',
    'core.atom.copy',
    'core.atom.mode',
    'core.selection.focus',
    'core.selection.color',
    'core.selection.show-as',
    'core.selection.hide',
    'core.selection.remove',
    'core.selection.clear',
    'core.selection.mode',
    'core.selection.component',
    'core.selection.measure',
    'core.selection.clip',
    'core.selection.more',
    'core.canvas.clear-focus',
    'core.canvas.focus-selection',
    'core.canvas.mode',
    'core.canvas.reset-camera',
    'core.canvas.previous-view',
    'core.canvas.select-all',
    'core.canvas.clear-selection',
    'core.canvas.legends',
    'core.canvas.export',
  ),
  ...Frame,
  ...sections(
    'core.selection-section.color',
    'core.selection-section.show-as',
    'core.selection-section.measure',
    'core.selection-section.clipping',
    'core.selection-section.move',
    'core.selection-section.superpose',
    'core.export-section.image',
    'core.export-section.camera',
    'core.export-section.session',
    'core.export-section.geometry',
    'core.export-section.models',
  ),
  'core.inspector.form': 'inspector-form',
} as const;

export type StructPieceId = keyof typeof PiecePlaces;
/** What a piece is, as an override's fields go. */
export type PiecePlace = (typeof PiecePlaces)[StructPieceId];
type IdsOf<P extends PiecePlace> = {
  [K in StructPieceId]: (typeof PiecePlaces)[K] extends P ? K : never;
}[StructPieceId];

/** The pieces by id, as `StructParts` holds them. */
export type StructPieces = { readonly [K in IdsOf<'action'>]: ActionOverride } & {
  readonly [K in IdsOf<'built-in-section'>]: BuiltInSectionPart;
} & { readonly [K in keyof FrameModels]: FramePart<FrameModels[K]> } & {
  readonly 'core.inspector.form': InspectorFormPart;
};

/** What answers nobody else can give: replaced, never left out. */
export const NeverLeftOut: Readonly<Partial<Record<StructPieceId, string>>> = {
  'core.frame.hosts-prompt': 'the file that asks waits for its answer',
};

/** What goes with a piece left out: it would act on nothing. */
const Along: Readonly<Partial<Record<StructPieceId, StructPieceId>>> = {
  'core.node.legend': 'core.frame.legends',
  'core.canvas.legends': 'core.frame.legends',
};

/** The pieces as a spec's overrides leave them. */
export class Pieces {
  private readonly overrides: Readonly<Record<string, null | object | undefined>>;

  constructor(overrides: Readonly<Record<string, null | object | undefined>> = {}) {
    // every reader asks a `when`, whichever it was
    const asks = (o: null | object | undefined) => {
      const { when } = (o ?? {}) as { readonly when?: When<unknown> };
      return when === undefined || typeof when === 'function' ? o : { ...o, when: () => when };
    };
    this.overrides = Object.fromEntries(Object.entries(overrides).map(([id, o]) => [id, asks(o)]));
  }

  /** Whether it is left out. */
  out(id: StructPieceId): boolean {
    const along = Along[id];
    return this.overrides[id] === null || (along !== undefined && this.overrides[along] === null);
  }

  /** What an override changes of it; none: it is the built-in. */
  of<K extends StructPieceId>(id: K): StructPieces[K] | undefined {
    return (this.overrides[id] ?? undefined) as StructPieces[K] | undefined;
  }

  /**
   * A menu's row of the action `id` as the overrides leave it; undefined: not there. `able`: whether what the
   * built-in's own press needs is there, asked of no other press. A `when`'s state is told to `watch`.
   */
  row(
    id: StructPieceId,
    item: MenuItem | false,
    on: () => ActionContext,
    { able = true, watch }: { able?: boolean; watch?: (state: ReadonlyState<unknown>) => void } = {},
  ): MenuItem | undefined {
    if (!item || this.out(id)) return undefined;
    const o = this.of(id) as ActionPart | undefined;
    if (!able && !o?.run) return undefined;
    if (!o) return item;
    if (o.when !== undefined && !holds(on().plugin, id, o.when, on(), watch)) return undefined;
    return changedAction(id, o, item, on);
  }

  /** A view's own sections left, in their order (viewer › Composition, Pieces). */
  sections<S extends string>(of: 'selection' | 'export', names: readonly S[]): S[] {
    const id = (n: S) => `core.${of}-section.${n}` as StructPieceId;
    const order = new Map(names.map((n, i) => [n, (this.of(id(n)) as BuiltInSectionPart)?.order ?? (i + 1) * 10]));
    return names.filter((n) => !this.out(id(n))).sort((a, b) => order.get(a)! - order.get(b)!);
  }
}

/** Every piece as it comes. */
export const DefaultPieces = new Pieces();

/** An action under an override's words and press. */
export function changedAction<I extends Omit<MenuItem, 'id'>>(
  id: StructPieceId,
  o: ActionPart,
  item: I,
  on: () => ActionContext,
): I {
  const { label, short, icon, run } = o;
  // another press is another action: only its words and its place in the menu are the built-in's
  const { id: row, label: words, icon: mark, separated, group, heading, danger } = item as Partial<MenuItem>;
  const own = { label: words, icon: mark, separated, group, heading, danger };
  const base = run ? { ...(row === undefined ? {} : { id: row }), ...own } : item;
  return {
    ...base,
    ...(label !== undefined ? { label } : {}),
    ...(short !== undefined ? { short } : {}),
    ...(icon !== undefined ? { icon } : {}),
    ...(run
      ? {
          run() {
            const about = on();
            pressed(about.plugin, id, () => run.call(o, about));
          },
        }
      : {}),
  } as I;
}
