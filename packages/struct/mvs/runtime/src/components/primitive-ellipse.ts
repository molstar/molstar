/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { addEllipsoid } from '@molstar/graphics/geo/geometry/mesh/builder/ellipsoid';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { Circle } from '@molstar/graphics/geo/primitive/circle';
import type { Primitive } from '@molstar/graphics/geo/primitive/primitive';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import type { PrimitiveParams, PrimitiveBuilderContext, MeshBuilderState } from './primitive-context.js';
import { resolvePosition } from './primitive-positions.js';

const circleCache = new Map<string, Primitive>();

function getCircle(options: { thetaStart?: number; thetaEnd?: number }) {
  const key = JSON.stringify(options);
  if (circleCache.has(key)) return circleCache.get(key)!;
  const thetaLength = (options.thetaEnd ?? 2 * Math.PI) - (options.thetaStart ?? 0);
  if (Math.abs(thetaLength) < 1e-3) return null;

  const circle = Circle({
    radius: 1,
    thetaStart: options.thetaStart ?? 0,
    thetaLength,
    segments: Math.ceil(((2 * Math.PI) / thetaLength) * 64),
  });
  circleCache.set(key, circle);
  return circle;
}

const EllipseState = {
  centerPos: Vec3.zero(),
  majorPos: Vec3.zero(),
  minorPos: Vec3.zero(),
  majorAxis: Vec3.zero(),
  minorAxis: Vec3.zero(),
  scale: Vec3.zero(),
  normal: Vec3.zero(),
  scaleXform: Mat4.identity(),
  rotationXform: Mat4.identity(),
  translationXform: Mat4.identity(),
  xform: Mat4.identity(),
};

export function addEllipseMesh(
  context: PrimitiveBuilderContext,
  state: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'ellipse'>,
) {
  // Unit circle in the XZ plane (Y up)
  // X = minor axis, Y = normal, Z = major axis

  const circle = getCircle({ thetaStart: params.theta_start, thetaEnd: params.theta_end });
  if (!circle) return;

  const centerDefined = resolvePosition(context, params.center, EllipseState.centerPos, undefined, undefined);
  if (!centerDefined) return;

  if (params.major_axis_endpoint) {
    const endpointDefined = resolvePosition(
      context,
      params.major_axis_endpoint,
      EllipseState.majorPos,
      undefined,
      undefined,
    );
    if (!endpointDefined) return;
    Vec3.sub(EllipseState.majorAxis, EllipseState.majorPos, EllipseState.centerPos);
  } else {
    Vec3.copy(EllipseState.majorAxis, params.major_axis as any as Vec3);
  }

  if (params.minor_axis_endpoint) {
    const endpointDefined = resolvePosition(
      context,
      params.minor_axis_endpoint,
      EllipseState.minorPos,
      undefined,
      undefined,
    );
    if (!endpointDefined) return;
    Vec3.sub(EllipseState.minorAxis, EllipseState.minorPos, EllipseState.centerPos);
  } else {
    Vec3.copy(EllipseState.minorAxis, params.minor_axis as any as Vec3);
  }

  const { mesh, groups } = state;

  // Translation
  Mat4.fromTranslation(EllipseState.translationXform, EllipseState.centerPos);

  // Scale
  if (params.as_circle) {
    const r = params.radius_major ?? Vec3.magnitude(EllipseState.majorAxis);
    Vec3.set(EllipseState.scale, r, 1, r);
  } else {
    const major = params.radius_major ?? Vec3.magnitude(EllipseState.majorAxis);
    const minor = params.radius_minor ?? Vec3.magnitude(EllipseState.minorAxis);
    Vec3.set(EllipseState.scale, minor, 1, major);
  }
  Mat4.fromScaling(EllipseState.scaleXform, EllipseState.scale);

  // Rotation
  Vec3.normalize(EllipseState.minorAxis, EllipseState.minorAxis);
  Vec3.normalize(EllipseState.majorAxis, EllipseState.majorAxis);
  Vec3.cross(EllipseState.normal, EllipseState.majorAxis, EllipseState.minorAxis);

  Mat4.targetTo(EllipseState.rotationXform, Vec3.origin, EllipseState.majorAxis, EllipseState.normal);
  Mat4.mul(EllipseState.rotationXform, EllipseState.rotationXform, Mat4.rotY180);

  // Final xform
  Mat4.mul3(EllipseState.xform, EllipseState.translationXform, EllipseState.rotationXform, EllipseState.scaleXform);

  mesh.currentGroup = groups.allocateSingle(node);
  groups.updateColor(mesh.currentGroup, params.color);
  groups.updateTooltip(mesh.currentGroup, params.tooltip);

  MeshBuilder.addPrimitive(mesh, EllipseState.xform, circle);
  MeshBuilder.addPrimitiveFlipped(mesh, EllipseState.xform, circle);
}

const EllipsoidState = {
  centerPos: Vec3.zero(),
  majorPos: Vec3.zero(),
  minorPos: Vec3.zero(),
  majorAxis: Vec3.zero(),
  minorAxis: Vec3.zero(),
  sphere: Sphere3D.zero(),
  radius: Vec3.zero(),
  extent: Vec3.zero(),
  up: Vec3.zero(),
};

export function addEllipsoidMesh(
  context: PrimitiveBuilderContext,
  state: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'ellipsoid'>,
) {
  const centerDefined = resolvePosition(
    context,
    params.center,
    EllipsoidState.centerPos,
    EllipsoidState.sphere,
    undefined,
  );
  if (!centerDefined) return;

  if (params.major_axis_endpoint) {
    const endpointDefined = resolvePosition(
      context,
      params.major_axis_endpoint,
      EllipsoidState.majorPos,
      undefined,
      undefined,
    );
    if (!endpointDefined) return;
    Vec3.sub(EllipsoidState.majorAxis, EllipsoidState.majorPos, EllipsoidState.centerPos);
  } else if (params.major_axis) {
    Vec3.copy(EllipsoidState.majorAxis, params.major_axis as any as Vec3);
  } else {
    Vec3.copy(EllipsoidState.majorAxis, Vec3.unitX);
  }

  if (params.minor_axis_endpoint) {
    const endpointDefined = resolvePosition(
      context,
      params.minor_axis_endpoint,
      EllipsoidState.minorPos,
      undefined,
      undefined,
    );
    if (!endpointDefined) return;
    Vec3.sub(EllipsoidState.minorAxis, EllipsoidState.minorPos, EllipsoidState.centerPos);
  } else if (params.minor_axis) {
    Vec3.copy(EllipsoidState.minorAxis, params.minor_axis as any as Vec3);
  } else {
    Vec3.copy(EllipsoidState.minorAxis, Vec3.unitY);
  }

  if (typeof params.radius === 'number') {
    Vec3.set(EllipsoidState.radius, params.radius, params.radius, params.radius);
  } else if (params.radius) {
    Vec3.copy(EllipsoidState.radius, params.radius as any as Vec3);
  } else {
    const r = EllipsoidState.sphere.radius;
    Vec3.set(EllipsoidState.radius, r, r, r);
  }

  if (typeof params.radius_extent === 'number') {
    Vec3.set(EllipsoidState.extent, params.radius_extent, params.radius_extent, params.radius_extent);
  } else if (params.radius_extent) {
    Vec3.copy(EllipsoidState.extent, params.radius_extent as any as Vec3);
  } else {
    Vec3.set(EllipsoidState.extent, 0, 0, 0);
  }

  Vec3.add(EllipsoidState.radius, EllipsoidState.radius, EllipsoidState.extent);

  const { mesh, groups } = state;

  mesh.currentGroup = groups.allocateSingle(node);
  groups.updateColor(mesh.currentGroup, params.color);
  groups.updateTooltip(mesh.currentGroup, params.tooltip);

  Vec3.normalize(EllipsoidState.majorAxis, EllipsoidState.majorAxis);
  Vec3.normalize(EllipsoidState.minorAxis, EllipsoidState.minorAxis);
  Vec3.cross(EllipsoidState.up, EllipsoidState.majorAxis, EllipsoidState.minorAxis);

  addEllipsoid(mesh, EllipsoidState.centerPos, EllipsoidState.up, EllipsoidState.minorAxis, EllipsoidState.radius, 3);
}
