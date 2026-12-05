/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { BackboneRepresentationProvider } from '@molstar/graphics/repr/structure/representation/backbone';
import { EllipsoidRepresentationProvider } from '@molstar/graphics/repr/structure/representation/ellipsoid';
import { GaussianSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/gaussian-surface';
import { MolecularSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/molecular-surface';
import { PointRepresentationProvider } from '@molstar/graphics/repr/structure/representation/point';
import { PuttyRepresentationProvider } from '@molstar/graphics/repr/structure/representation/putty';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';

// The representation types the dialects name that a composition may lack (PyMOL's putty, mesh, dots; VMD's QuickSurf,
// Points), registered through the extension's engine hook when the engine has none of that name (plugin › Extensions ›
// Engine hook: undone when it goes). Lines are the look's, registered on demand (plugin › Themes › On demand).

const Representations = [
  PuttyRepresentationProvider,
  BackboneRepresentationProvider,
  MolecularSurfaceRepresentationProvider,
  GaussianSurfaceRepresentationProvider,
  PointRepresentationProvider,
  EllipsoidRepresentationProvider,
];

interface RepresentationRegistry {
  readonly representation: { readonly structure: { readonly registry: { has(name: string): boolean } } };
}

export function registerRepresentations(ctx: StructEngineContext): void {
  const registry = (ctx.engine as unknown as RepresentationRegistry).representation.structure.registry;
  const missing = Representations.filter((p) => !registry.has(p.name));
  if (missing.length) ctx.registrar.registryEntry({ structure: { representations: missing } } as never);
}
