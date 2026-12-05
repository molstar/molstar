/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { cameraProject } from '@molstar/graphics/canvas3d/camera/util';
import type { Canvas3DFrame } from '@molstar/graphics/canvas3d/frame-events';
import { type Structure, StructureElement, StructureProperties as P, Unit } from '@molstar/model/model/structure';
import { createViewer } from './viewer.js';

// Labels the page draws as HTML over the canvas, kept on their atoms by the canvas's frame events and hidden where the
// molecule is in front of them by a depth query: Mol* draws none of them.

/** an anchor every `stride` residues: its CA atom, labelled by residue */
function getAnchors(structure: Structure, stride: number) {
  const anchors: { text: string; position: Vec3 }[] = [];
  const loc = StructureElement.Location.create(structure);
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    loc.unit = unit;
    for (let i = 0; i < unit.elements.length; ++i) {
      loc.element = unit.elements[i];
      if (P.atom.label_atom_id(loc) !== 'CA' || P.residue.label_seq_id(loc) % stride !== 0) continue;
      const text = `${P.atom.label_comp_id(loc)} ${P.residue.auth_seq_id(loc)}`;
      anchors.push({ text, position: unit.conformation.position(loc.element, Vec3()) });
    }
  }
  return anchors;
}

async function main() {
  const container = document.getElementById('app') as HTMLDivElement;
  const { canvas3d, structure } = await createViewer(container, '1cbs');
  const anchors = getAnchors(structure, 10);
  const labels = anchors.map(({ text }) => {
    const el = document.createElement('div');
    el.className = 'label';
    el.textContent = text;
    container.appendChild(el);
    return el;
  });

  // where each anchor projects (CSS pixels of the canvas) and its depth along the view, as the last frame drew them
  const points = anchors.map(() => Vec2());
  const depths = new Float64Array(anchors.length);
  const win = Vec4();
  const inView = Vec3();
  const project = (frame: Canvas3DFrame) => {
    const view = frame.views[0];
    for (let i = 0; i < anchors.length; ++i) {
      const { position } = anchors[i];
      cameraProject(win, position, view.viewport, view.projectionView);
      Vec2.set(points[i], win[0] / frame.pixelRatio, win[1] / frame.pixelRatio);
      depths[i] = -Vec3.transformMat4(inView, position, view.view)[2];
      // behind the camera: not shown
      const visible = win[3] > 0;
      labels[i].style.transform = `translate(${points[i][0]}px, ${points[i][1]}px)`;
      labels[i].style.display = visible ? '' : 'none';
    }
  };

  // one depth query at a time, for the newest frame drawn: an anchor deeper than the surface where it projects is
  // behind the molecule (a few Å of slack for the atom's own sphere)
  let queried = -1;
  let querying = false;
  let latest = -1;
  const query = async () => {
    if (querying || latest === queried) return;
    querying = true;
    const frameId = latest;
    // this frame's: the next frame projects again while the query is out
    const at = points.map((p) => Vec2.clone(p));
    const deep = depths.slice();
    try {
      const surfaces = await canvas3d.queryDepth(at);
      for (let i = 0; i < anchors.length; ++i) {
        const surface = surfaces[i];
        labels[i].classList.toggle('hidden', surface !== undefined && deep[i] > surface + 3);
      }
      queried = frameId;
    } finally {
      querying = false;
    }
    query();
  };

  // the frame's own camera, without the samples' jitter: the labels where the frame drew the atoms
  canvas3d.frameDrawn.subscribe((frame) => {
    if (frame.kind !== 'scene') return;
    project(frame);
    latest = frame.frameId;
    query();
  });
  canvas3d.requestDraw();
}

main().catch((e) => {
  document.getElementById('status')!.textContent = String(e);
  console.error(e);
});
