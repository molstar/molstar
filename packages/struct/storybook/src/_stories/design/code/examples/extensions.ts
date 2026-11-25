/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the extensions design's Two entries: an extension's plugin part and its viewer part, a scene row placed by id.
// `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`; the extension's own names are
// stand-ins.

import type { ReactiveModel } from '@molstar/core/reactive';
import type { PlaceContext } from '../api/index.js';
import {
  type PluginRegistryEntry,
  type Ref,
  type SessionKind,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructViewerExtension,
  sceneOtherRow,
  type V5Translator,
} from '../api/index.js';
import type { ViewRenderer } from '@molstar/ui/dom';

interface MembraneModel extends ReactiveModel {
  applies(structure: Ref): boolean;
}

declare const anvilShow: StructCommand;
declare const anvilHide: StructCommand;
declare const anvilFit: StructCommand;
declare const anvilLook: StructCommand;
declare const anvilInfo: StructCommand;
declare function createMembraneModel(ctx: StructExtensionContext): MembraneModel;
declare const AnvilProperty: PluginRegistryEntry;
declare const MembraneRepresentation: PluginRegistryEntry;
declare const MembranePreset: PluginRegistryEntry;
declare const AnvilMembraneKind: SessionKind;
declare const translateMembrane: V5Translator;
declare const MembraneRow: ViewRenderer<PlaceContext & { structure: Ref }>;

// @molstar/anvil/struct-plugin
export const Anvil: StructExtension = {
  id: 'anvil',
  title: 'Membrane orientation',
  commands: (_ctx) => [anvilShow, anvilHide, anvilFit, anvilLook, anvilInfo], // `anvil.show`, `anvil.fit`, …
  models: (ctx) => {
    // An extension's context is the narrow one: no engine (it reaches it through `engineHook`).
    // @ts-expect-error `engine` is the built-in features' context only.
    ctx.engine;
    // @ts-expect-error nor `engineData`: the bridge's writes are the built-in features' too.
    ctx.engineData;
    // @ts-expect-error nor the commands: running others on a person's behalf is the built-in features'.
    ctx.commands;
    // @ts-expect-error nor `runs.finish`: work inside every lane run is the built-in features' (the style layers').
    ctx.runs.finish;
    // @ts-expect-error nor `runs.narrow`: an open's reading as its file is the built-in features' too.
    ctx.runs.narrow;
    return { membrane: createMembraneModel(ctx) };
  },
  engine: { registry: [AnvilProperty, MembraneRepresentation, MembranePreset] },
  session: { kinds: [AnvilMembraneKind], translate: [translateMembrane] },
};

// @molstar/anvil/struct-viewer
export const AnvilViews: StructViewerExtension = {
  id: 'anvil',
  places: [
    sceneOtherRow<{ membrane: MembraneModel }>({
      id: 'anvil.row.membrane',
      label: 'Membrane',
      when: (s) => s.models.membrane.applies(s.structure),
      view: MembraneRow,
    }),
  ],
};
