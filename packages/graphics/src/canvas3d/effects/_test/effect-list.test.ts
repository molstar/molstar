/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { DofShaderCode } from '../../passes/dof.js';
import { FxaaShaderCode } from '../../passes/fxaa.js';
import { MarkingParams } from '../../passes/marking.js';
import { MultiSampleParams } from '../../passes/multi-sample.js';
import { PostprocessingParams } from '../../passes/postprocessing.js';
import { limitToSupported, type SupportedProps } from '../../passes/supported-props.js';
import { AntialiasingEffect } from '../antialiasing.js';
import { BloomProducer } from '../bloom.js';
import type { ComposeProducer } from '../compose.js';
import { DefaultCanvasEffects } from '../default.js';
import { DofEffect } from '../dof.js';
import type { EffectStage, ScreenEffect } from '../effect.js';
import { EffectList, EffectOff } from '../effect-list.js';
import { getPostprocessingParams, normalizeCanvas3DProps } from '../../canvas3d.js';
import { ShadowProducer } from '../shadow.js';

function effect(id: string, stage: EffectStage, order = 0): ScreenEffect {
  return {
    id,
    param: PD.Boolean(false),
    stage,
    order,
    reads: [],
    programs: [],
    isEnabled: () => true,
    create: () => ({ plan: () => {}, setSize: () => {}, getByteCount: () => 0, dispose: () => {} }),
  };
}

function producer(id: string): ComposeProducer {
  return {
    id,
    param: PD.Boolean(false),
    programs: [],
    isActive: () => true,
    create: () => ({ plan: () => {}, bind: () => false, setSize: () => {}, getByteCount: () => 0, dispose: () => {} }),
  };
}

const On = { name: 'on', params: {} };

describe('EffectList', () => {
  it('orders the effects by group (stage), order and id, the producers as listed', () => {
    const list = new EffectList([
      effect('cas', 'final'),
      producer('ssao'),
      effect('fringe', 'look'),
      effect('b', 'optics', 1),
      effect('aa', 'antialias'),
      producer('bloom'),
      effect('grade', 'color', 5),
      effect('a', 'optics', 1),
      effect('first', 'optics', 0),
    ]);
    expect(list.screen.map((e) => e.id)).toEqual(['first', 'a', 'b', 'grade', 'fringe', 'aa', 'cas']);
    expect(list.producers.map((e) => e.id)).toEqual(['ssao', 'bloom']);
    expect(list.ids).toEqual(['cas', 'ssao', 'fringe', 'b', 'aa', 'bloom', 'grade', 'a', 'first']);
  });

  it('adds (counted), removes and replaces by id, with an event on each change', () => {
    const list = new EffectList([effect('aa', 'antialias')]);
    let changes = 0;
    list.changed.subscribe(() => changes++);

    const dof = effect('dof', 'optics');
    list.add(dof);
    expect(list.screen.map((e) => e.id)).toEqual(['dof', 'aa']);
    expect(() => list.add(effect('dof', 'optics'))).toThrow();
    // added twice: listed until removed twice
    list.add(dof);
    expect(list.remove(dof)).toBe(false);
    expect(list.remove(effect('dof', 'optics'))).toBe(false);
    expect(list.has('dof')).toBe(true);

    const other = effect('dof', 'final');
    list.replace(other);
    expect(list.get('dof')).toBe(other);
    expect(list.screen.map((e) => e.id)).toEqual(['aa', 'dof']);
    // the same again: no change
    list.replace(other);

    expect(list.remove('dof')).toBe(true);
    expect(list.remove('dof')).toBe(false);
    expect(list.has('dof')).toBe(false);
    expect(changes).toBe(3);
  });

  it('turns off the values of the effects not listed, kept, and applies them once listed', () => {
    const list = new EffectList([effect('aa', 'antialias')]);
    const values: Record<string, any> = { enabled: true, background: On, aa: On, dof: On, cas: EffectOff };
    const kept: Record<string, any> = {};

    expect(list.apply(values, kept)).toBe(true);
    // the passes' own props untouched
    expect(values).toEqual({ enabled: true, background: On, aa: On, dof: EffectOff, cas: EffectOff });
    expect(kept).toEqual({ dof: On });
    expect(list.apply(values, kept)).toBe(false);

    list.add(effect('dof', 'optics'));
    expect(list.apply(values, kept)).toBe(true);
    expect(values.dof).toBe(On);
    expect(kept).toEqual({});

    // given anew while not listed, listed after: the value given, not what was kept
    list.remove('dof');
    list.apply(values, kept);
    expect(kept).toEqual({ dof: On });
    const given = { name: 'on', params: { blur: 2 } };
    values.dof = given;
    list.add(effect('dof', 'optics'));
    list.apply(values, kept);
    expect(values.dof).toBe(given);
    expect(kept).toEqual({});

    // given off while not listed: what was kept is dropped
    list.remove('dof');
    list.apply(values, kept);
    values.dof = { name: 'off', params: {} };
    list.apply(values, kept);
    expect(kept).toEqual({});
  });
});

describe('limitToSupported', () => {
  const graphics = (unsupported: ShaderCode[]) =>
    ({ isProgramSupported: (c: ShaderCode) => !unsupported.includes(c) }) as unknown as GraphicsContext;
  const props = (): SupportedProps => ({
    marking: PD.getDefaultValues(MarkingParams),
    multiSample: PD.getDefaultValues(MultiSampleParams),
    postprocessing: {
      ...PD.getDefaultValues(PostprocessingParams),
      dof: { name: 'on', params: PD.getDefaultValues(PostprocessingParams).dof.params },
      antialiasing: { name: 'fxaa', params: {} },
    } as SupportedProps['postprocessing'],
  });

  it("turns off the listed effects whose programs are missing, by the programs of the value's mode", () => {
    const p = props();
    expect(limitToSupported(graphics([DofShaderCode]), p, DefaultCanvasEffects)).toEqual(['dof']);
    expect(p.postprocessing.dof).toEqual(EffectOff);
    expect(p.postprocessing.antialiasing.name).toBe('fxaa');

    const q = props();
    expect(limitToSupported(graphics([FxaaShaderCode]), q, [AntialiasingEffect, DofEffect])).toEqual(['antialiasing']);
    expect(q.postprocessing.antialiasing).toEqual(EffectOff);
  });

  it('leaves the effects not listed as they are (turned off by the list, `EffectList.apply`)', () => {
    const p = props();
    expect(limitToSupported(graphics([DofShaderCode]), p, [AntialiasingEffect])).toEqual([]);
    expect(p.postprocessing.dof.name).toBe('on');
  });
});

describe('the canvas params of a list', () => {
  it('has the listed effects, built-in in the order of the props, the others after', () => {
    const list = new EffectList([effect('glow', 'final'), DofEffect, ShadowProducer]);
    const params = getPostprocessingParams(list);
    expect(Object.keys(params)).toEqual(['enabled', 'shadow', 'dof', 'background', 'glow', 'priority']);
    expect(params.dof).toBe(DofEffect.param);
    // the user's priority: a field per effect of the chain, its own order by default, described by its group
    const priority = params.priority as PD.Group<PD.Params>;
    expect(Object.keys(priority.params)).toEqual(['dof', 'glow']);
    expect(PD.getDefaultValues(priority.params)).toEqual({ dof: DofEffect.order, glow: 0 });
    expect(priority.params.dof.description).toContain('Group: optics');
    // none listed: the static one, hidden
    expect(getPostprocessingParams(new EffectList([ShadowProducer])).priority).toBe(PostprocessingParams.priority);
  });

  it('normalizes props, keeping the values of effects not listed as given', () => {
    const list = new EffectList([DofEffect]);
    const glow = { name: 'on', params: { strength: 2 } };
    const props = normalizeCanvas3DProps(list, { postprocessing: { dof: { name: 'off', params: {} }, glow } });
    const pp = props.postprocessing as Record<string, unknown>;
    expect(pp.glow).toBe(glow);
    expect(pp.dof).toEqual({ name: 'off', params: {} });
    expect(pp.enabled).toBe(true);
  });

  it("reads bloom as saved before its reach: master's radius dropped (0 a full bloom there), the default reach", () => {
    const list = new EffectList([BloomProducer]);
    const old = { bloom: { name: 'on', params: { strength: 1, radius: 0, threshold: 0, mode: 'emissive' } } };
    const props = normalizeCanvas3DProps(list, { postprocessing: old });
    const bloom = (props.postprocessing as Record<string, any>).bloom;
    expect(bloom.name).toBe('on');
    expect(bloom.params.reach).toBe(0.035);
    expect(bloom.params).not.toHaveProperty('radius');
    expect(bloom.params.strength).toBe(1);
  });

  it('keeps the priority of effects not listed, the listed normalized', () => {
    const list = new EffectList([DofEffect]);
    const props = normalizeCanvas3DProps(list, { postprocessing: { priority: { dof: 4, glow: -3 } } });
    expect(props.postprocessing?.priority).toEqual({ dof: 4, glow: -3 });
    // a listed effect without a priority given: its order
    const none = normalizeCanvas3DProps(list, { postprocessing: { priority: { glow: -3 } } });
    expect(none.postprocessing?.priority).toEqual({ dof: DofEffect.order, glow: -3 });
  });
});
