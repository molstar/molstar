/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The root-only probe (plugin › The plugin › Names): a host's code written against `@molstar/struct-plugin` and
// `@molstar/struct-plugin/default` only, by the package's own name. Checked by `tsc -b` (the package's `files`),
// never run. A name a host writes that only a deep subpath reaches fails here; each `@ts-expect-error` is a name that
// must not be at the root (a default feature: the root is what a minimal host bundles).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import * as Root from '@molstar/struct-plugin';
import {
  type AssetManagerProvider,
  type BehaviorParams,
  type Bindings,
  BallAndStickRepr,
  Camera,
  Canvas,
  CartoonRepr,
  CommonPresetParams,
  Component,
  Core,
  component,
  createStructPlugin,
  Data,
  DataLoads,
  Look,
  MinimalStructPluginSpec,
  MmcifFormat,
  PolymerAndLigandPreset,
  PolymerCartoonPreset,
  type PluginRegistryEntry,
  type Ref,
  Representation,
  repr,
  Scene,
  type SceneKind,
  Security,
  Session,
  type SessionKind,
  Settings,
  Structure,
  type StructBehavior,
  type StructExtension,
  type StructPluginSpec,
  type StructPreset,
  type V5Translator,
} from '@molstar/struct-plugin';
import { DefaultStructPluginSpec, Focus, Measurement, Selection, Snapshots } from '@molstar/struct-plugin/default';

declare module '@molstar/struct-plugin' {
  interface StructBehaviorTable {
    'probe.behavior.note': { tag: string };
  }
}

/** A minimal spec of the host's own: the root's features and stock values, narrowed by `.with` (it composes: run once). */
export function hostSpec(): StructPluginSpec {
  const formats: readonly PluginRegistryEntry[] = [MmcifFormat];
  return {
    features: [
      Core,
      Security,
      Settings,
      Session,
      Data.with({ formats }),
      Scene,
      Structure,
      Look.with({ wrapped: false, presets: [PolymerCartoonPreset, PolymerAndLigandPreset] }),
      Component,
      Representation.with({ types: [CartoonRepr, BallAndStickRepr] }),
      Canvas,
      Camera,
      DataLoads,
    ],
  };
}

/** A preset of the host's: `component`, `repr` with `colorParams.carbon`. */
export const Ligand: StructPreset<typeof CommonPresetParams> = {
  id: 'probe.ligand',
  kind: 'representation',
  title: 'Ligand',
  params: () => CommonPresetParams,
  build: (_facts, p) => ({
    nodes: [
      component('ligand', 'Ligand', [
        repr('ball-and-stick', { color: 'element-symbol', colorParams: { carbon: p.theme.carbon } }),
      ]),
    ],
  }),
};

/** A behavior of the host's, its params typed by the table it extends through the root. */
export const Note: StructBehavior<BehaviorParams<'probe.behavior.note'>> = {
  id: 'probe.behavior.note',
  label: 'Note',
  params: { tag: PD.Text('') },
  triggers: [{ event: 'loaded' }],
  register: () => ({ update: () => {}, unregister: () => {} }),
};

declare const kind: SceneKind;
declare const sessionKind: SessionKind;
declare const translator: V5Translator;
declare const assets: AssetManagerProvider;

export const ProbeExtension: StructExtension = {
  id: 'probe',
  title: 'Probe',
  session: { kinds: [sessionKind], translate: [translator] },
  behaviors: [Note],
};

export async function probes() {
  const minimal = await createStructPlugin(MinimalStructPluginSpec(), { assets });
  const full = await createStructPlugin({ ...DefaultStructPluginSpec(), extensions: [ProbeExtension] });
  const own = await createStructPlugin({
    ...hostSpec(),
    features: [...hostSpec().features, Snapshots, Selection, Focus],
  });
  const node: Ref = full.models.scene.roots.value[0]?.id ?? '';
  const table: Bindings = { 'canvas.click': null };
  await full.behaviors.update('probe.behavior.note', { tag: 'x' });
  // @ts-expect-error a behavior's params are typed through the root's table
  await full.behaviors.update('probe.behavior.note', { tag: 1 });
  void kind;
  void Measurement;
  return { minimal, full, own, node, table };
}

export function rootNegatives() {
  // the default spec and the optional features are `/default`'s, never the root's
  // @ts-expect-error not at the root
  Root.DefaultStructPluginSpec;
  // @ts-expect-error not at the root
  Root.Focus;
  // @ts-expect-error not at the root
  Root.Hover;
  // @ts-expect-error not at the root
  Root.Keys;
  // @ts-expect-error not at the root
  Root.Measurement;
  // @ts-expect-error not at the root
  Root.QueryLanguages;
  // @ts-expect-error not at the root
  Root.Selection;
  // @ts-expect-error not at the root
  Root.Snapshots;
  // @ts-expect-error not at the root
  Root.Audio;
  // @ts-expect-error not at the root
  Root.Mvs;
  // @ts-expect-error not at the root
  Root.Trajectory;
  // @ts-expect-error not at the root
  Root.Sequence;
  // @ts-expect-error not at the root
  Root.Volume;
  // @ts-expect-error not at the root
  Root.Particles;
  // @ts-expect-error not at the root
  Root.Shape;
  // @ts-expect-error not at the root
  Root.Clipping;
  // @ts-expect-error not at the root
  Root.Move;
  // @ts-expect-error not at the root
  Root.Superposition;
  // @ts-expect-error not at the root
  Root.StateTree;
  // the session's codecs and `toLoci` are entries of their own
  // @ts-expect-error not at the root
  Root.sessionCodecs;
  // @ts-expect-error not at the root
  Root.toLoci;
}
