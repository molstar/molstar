/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { DrawPass } from '../../passes/draw.js';
import type { PassBuilder } from '../../passes/pass-builder.js';
import type { PostprocessingProps } from '../../passes/postprocessing.js';
import { type ComposeIO, type ComposeProducer, ComposeProducers, EmissiveRenders } from '../compose.js';
import { EffectList } from '../effect-list.js';

const scene = {} as Scene;
// the emissive renders of the scene's colour type (`typeOf` its colour target), 8-bit here
const builder = { drawing: true, setType: () => {}, typeOf: () => 'uint8' } as unknown as PassBuilder;
const io = { scene, path: 'draw', phase: 'compose', input: 0, ignoreOutline: false, colorTarget: {} } as ComposeIO;
const ctx = { drawPass: {} as DrawPass, width: 8, height: 8 };

/** a producer active where its prop is true, its slot the define `d<id>`, `planned` told each time it draws */
function producer(id: string, planned: string[], compositesBackground = false): ComposeProducer<boolean> {
  return {
    id,
    param: PD.Boolean(false),
    programs: [],
    isActive: (props) => (props as unknown as Record<string, boolean>)[id],
    compositesBackground,
    create: () => ({
      plan: (b) => {
        if (b.drawing) planned.push(id);
      },
      bind(values, active) {
        const define = values[`d${id}`];
        if (define.ref.value === active) return false;
        ValueCell.update(define, active);
        return true;
      },
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }),
  };
}

const props = (values: Record<string, boolean>) => values as unknown as PostprocessingProps;

describe('ComposeProducers', () => {
  it('plans the active producers and binds what they drew into the compose program', () => {
    const planned: string[] = [];
    const producers = new ComposeProducers([producer('a', planned), producer('glow', planned, true)], ctx);
    const values = { da: ValueCell.create(false), dglow: ValueCell.create(false) };

    producers.plan(builder, io, props({ a: true, glow: false }));
    expect(planned).toEqual(['a']);
    expect(producers.bind(values)).toBe(true);
    expect(values.da.ref.value).toBe(true);
    expect(values.dglow.ref.value).toBe(false);
    expect(producers.compositesBackground).toBe(false);
    // bound again unchanged: no update
    expect(producers.bind(values)).toBe(false);

    producers.plan(builder, io, props({ a: false, glow: true }));
    expect(planned).toEqual(['a', 'glow']);
    expect(producers.bind(values)).toBe(true);
    expect(values.da.ref.value).toBe(false);
    expect(producers.compositesBackground).toBe(true);
    expect(producers.isCompositingBackground(props({ a: true, glow: false }), io)).toBe(false);
    expect(producers.isActive(props({ a: false, glow: false }), io)).toBe(false);
  });

  it('draws once for an input, anew where anything the results are of changes', () => {
    const planned: string[] = [];
    const a = producer('a', planned);
    const producers = new ComposeProducers([a], ctx);
    const values = { da: ValueCell.create(false) };
    const on = props({ a: true });
    /** whether the producer drew */
    const draws = (input: number, p = on, b = builder, phase: ComposeIO['phase'] = 'compose') => {
      const before = planned.length;
      producers.plan(b, { ...io, input, phase }, p);
      return planned.length > before;
    };

    expect(draws(1)).toBe(true);
    expect(draws(1)).toBe(false);
    // what it drew stays bound
    producers.bind(values);
    expect(values.da.ref.value).toBe(true);

    // another input, other props
    expect(draws(2)).toBe(true);
    const other = props({ a: true });
    expect(draws(2, other)).toBe(true);
    expect(draws(2, other)).toBe(false);
    // plans between that draw: one of the input's own phase, the draw pass's
    draws(2, other, builder, 'input');
    expect(draws(2, other)).toBe(true);
    expect(draws(0, other)).toBe(true);
    expect(draws(0, other)).toBe(true);
    expect(draws(2, other)).toBe(true);
    // its targets of another size, not of the same
    producers.setSize(8, 8);
    expect(draws(2, other)).toBe(false);
    producers.setSize(16, 8);
    expect(draws(2, other)).toBe(true);
    // other producers listed
    producers.use([a]);
    expect(draws(2, other)).toBe(true);
  });

  it('keeps what it drew through a preparing plan, which binds what it is of', () => {
    const planned: string[] = [];
    const producers = new ComposeProducers([producer('a', planned), producer('glow', planned)], ctx);
    const values = { da: ValueCell.create(false), dglow: ValueCell.create(false) };
    const bound = () => {
      producers.bind(values);
      return [values.da.ref.value, values.dglow.ref.value];
    };
    const drawn = { ...io, input: 1 };
    const on = props({ a: true, glow: false });

    producers.plan(builder, drawn, on);
    expect(bound()).toEqual([true, false]);
    // of other props, of the scene's passes too
    const preparing = { ...builder, drawing: false } as PassBuilder;
    producers.plan(preparing, { ...drawn, phase: 'input' }, props({ a: false, glow: true }));
    producers.plan(preparing, drawn, props({ a: false, glow: true }));
    expect(bound()).toEqual([false, true]);
    producers.plan(builder, drawn, on);
    expect(bound()).toEqual([true, false]);
    expect(planned).toEqual(['a']);
    // and what is drawn next is drawn
    producers.plan(preparing, drawn, on);
    producers.plan(builder, { ...drawn, input: 2 }, on);
    expect(planned).toEqual(['a', 'a']);
  });

  it('draws again once the storage of a target it drew into was released', () => {
    const planned: string[] = [];
    const generations = new Map<unknown, number>();
    const targets = {
      newestGenerationOf: (resources: Iterable<unknown>) =>
        Math.max(0, ...Array.from(resources, (r) => generations.get(r) ?? 0)),
    };
    const target = (texture: object) => ({ attachments: { color: [texture] } }) as unknown as RenderTarget;
    const [own, another] = [{}, {}];
    const a = producer('a', planned);
    const drawing: ComposeProducer<boolean> = {
      ...a,
      create: (c) => {
        const instance = a.create(c);
        return {
          ...instance,
          plan(b, o, value) {
            b.begin(target(own));
            instance.plan(b, o, value);
          },
        };
      },
    };
    const producers = new ComposeProducers([drawing], { ...ctx, drawPass: { targets } as unknown as DrawPass });
    const on = props({ a: true });
    const draws = () => {
      planned.length = 0;
      producers.plan({ ...builder, begin: () => {} }, { ...io, input: 1 }, on);
      return planned.length > 0;
    };

    generations.set(own, 1);
    expect(draws()).toBe(true);
    expect(draws()).toBe(false);
    generations.set(another, 2);
    expect(draws()).toBe(false);
    generations.set(own, 3);
    expect(draws()).toBe(true);
    expect(draws()).toBe(false);
  });

  it("draws a view's producers, one instance per producer, the slots of those not listed bound off", () => {
    const planned: string[] = [];
    const a = producer('a', planned);
    const b = producer('b', planned);
    let made = 0;
    const counted: ComposeProducer<boolean> = { ...a, create: (c) => (made++, a.create(c)) };
    const producers = new ComposeProducers([counted, b], ctx);
    const values = { da: ValueCell.create(false), db: ValueCell.create(false) };

    producers.plan(builder, io, props({ a: true, b: true }));
    producers.bind(values);
    expect(values.da.ref.value).toBe(true);

    // another view listing `b` only: `a`'s slot off though its value is on
    producers.use([b]);
    producers.plan(builder, io, props({ a: true, b: true }));
    expect(producers.bind(values)).toBe(true);
    expect(values.da.ref.value).toBe(false);
    expect(values.db.ref.value).toBe(true);
    expect(producers.isActive(props({ a: true, b: false }), io)).toBe(false);

    // back: the same instance
    producers.use([counted, b]);
    producers.plan(builder, io, props({ a: true, b: false }));
    producers.bind(values);
    expect(values.da.ref.value).toBe(true);
    expect(made).toBe(1);
  });

  it('drops the instance of a producer no list holds any more: a replacement binds its slots alone, a removed one off', () => {
    const planned: string[] = [];
    const disposed: string[] = [];
    /** a producer of id `a` binding `tag` into `ta` where active */
    const tagged = (tag: string): ComposeProducer<boolean> => {
      const base = producer('a', planned);
      return {
        ...base,
        create: (c) => {
          const instance = base.create(c);
          return {
            ...instance,
            bind(values, active) {
              const changed = instance.bind(values, active);
              if (!active || values.ta.ref.value === tag) return changed;
              ValueCell.update(values.ta, tag);
              return true;
            },
            dispose: () => disposed.push(tag),
          };
        },
      };
    };
    const first = tagged('first');
    const list = new EffectList([first]);
    const producers = new ComposeProducers(list.producers, ctx);
    const values = { da: ValueCell.create(false), ta: ValueCell.create('') };
    producers.plan(builder, io, props({ a: true }));
    producers.bind(values);
    expect(values.ta.ref.value).toBe('first');

    // replaced: the old instance disposed, the new one binds the slots, nothing toggled per frame
    list.replace(tagged('second'));
    expect(disposed).toEqual(['first']);
    producers.use(list.producers);
    producers.plan(builder, io, props({ a: true }));
    expect(producers.bind(values)).toBe(true);
    expect(values.ta.ref.value).toBe('second');
    expect(values.da.ref.value).toBe(true);
    producers.plan(builder, io, props({ a: true }));
    expect(producers.bind(values)).toBe(false);

    // removed: disposed, its slot bound off
    list.remove('a');
    expect(disposed).toEqual(['first', 'second']);
    producers.use(list.producers);
    producers.plan(builder, io, props({ a: true }));
    expect(producers.bind(values)).toBe(true);
    expect(values.da.ref.value).toBe(false);
    producers.dispose();
    expect(disposed).toEqual(['first', 'second']);
  });

  it('binds a dropped instance off where its replacement does not draw (no instance to bind the slots)', () => {
    const planned: string[] = [];
    const first = producer('a', planned);
    const list = new EffectList([first]);
    const producers = new ComposeProducers(list.producers, ctx);
    const values = { da: ValueCell.create(false) };
    producers.plan(builder, io, props({ a: true }));
    producers.bind(values);
    expect(values.da.ref.value).toBe(true);
    // replaced, and off in the same tick: the new descriptor never made, the old one's slot not left on
    list.replace(producer('a', planned));
    producers.use(list.producers);
    producers.plan(builder, io, props({ a: false }));
    expect(producers.bind(values)).toBe(true);
    expect(values.da.ref.value).toBe(false);
    producers.dispose();
  });

  it('skips a producer whose instance cannot be made, said once', () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const broken: ComposeProducer<boolean> = {
      ...producer('a', []),
      create: () => {
        throw new Error('no');
      },
    };
    const producers = new ComposeProducers([broken], ctx);
    const values = { da: ValueCell.create(false) };
    producers.plan(builder, io, props({ a: true }));
    producers.plan(builder, io, props({ a: true }));
    expect(producers.bind(values)).toBe(false);
    expect(producers.product('occlusion')).toBeUndefined();
    expect(error).toHaveBeenCalledTimes(1);
    producers.dispose();
  });
});

describe('ComposeProducers, a producer off', () => {
  it('gets the placeholder of the compose programs to bind, none of its own targets', () => {
    let placeholder: unknown;
    const p: ComposeProducer<boolean> = {
      ...producer('a', []),
      create: (c) => {
        placeholder = c.placeholder;
        return { plan: () => {}, bind: () => false, setSize: () => {}, getByteCount: () => 0, dispose: () => {} };
      },
    };
    const producers = new ComposeProducers([p], ctx);
    producers.plan(builder, io, props({ a: true }));
    // a null texture: no storage, as the compose programs are made with
    expect((placeholder as { getWidth(): number }).getWidth()).toBe(0);
    producers.dispose();
  });
});

describe('EmissiveRenders', () => {
  /** a draw pass counting its emissive renders, `[target index, transparency]` per render */
  function fakeDrawPass() {
    const renders: [number, boolean][] = [];
    const made: { texture: object; size: number[] }[] = [];
    const drawPass = {
      targets: {
        createRenderTarget: (width: number, height: number) => {
          const target = {
            texture: {},
            size: [width, height],
            setSize: (w: number, h: number) => (target.size = [w, h]),
            getByteCount: () => 1,
            destroyed: false,
            destroy: () => {
              target.destroyed = true;
            },
          };
          made.push(target);
          return target;
        },
      },
      renderEmissive: (_b: unknown, _r: unknown, _c: unknown, _s: unknown, target: object, transparency: boolean) =>
        renders.push([made.indexOf(target as never), transparency]),
    } as unknown as DrawPass;
    return { drawPass, renders, made };
  }

  it('draws each kind once a compose, shared by the producers asking; an opaque scene one kind', () => {
    const { drawPass, renders, made } = fakeDrawPass();
    const emissive = new EmissiveRenders(drawPass, 8, 8);
    const opaque = { ...io, scene: { opacityAverage: 1 } as Scene };
    const transparent = { ...io, scene: { opacityAverage: 0.5 } as Scene };

    // bloom with transparency and the glow light (opaque emitters) in an opaque scene: one render, one target
    const a = emissive.texture(builder, opaque, true);
    expect(emissive.texture(builder, opaque, false)).toBe(a);
    expect(renders).toEqual([[0, false]]);

    // the next compose draws again, into the same target
    emissive.reset();
    expect(emissive.texture(builder, opaque, false)).toBe(a);
    expect(renders).toEqual([
      [0, false],
      [0, false],
    ]);

    // a transparent scene: two kinds, each drawn once
    emissive.reset();
    const t = emissive.texture(builder, transparent, true);
    expect(t).not.toBe(a);
    emissive.texture(builder, transparent, true);
    emissive.texture(builder, transparent, false);
    expect(renders.slice(2)).toEqual([
      [1, true],
      [0, false],
    ]);

    emissive.setSize(16, 4);
    expect(made.map((m) => m.size)).toEqual([
      [16, 4],
      [16, 4],
    ]);
    expect(emissive.getByteCount()).toBe(2);

    // disposed: its targets destroyed, made again when next asked for
    emissive.dispose();
    expect(made.map((m) => (m as unknown as { destroyed: boolean }).destroyed)).toEqual([true, true]);
    expect(emissive.getByteCount()).toBe(0);
    emissive.reset();
    expect(emissive.texture(builder, opaque, false)).not.toBe(a);
    expect(made.length).toBe(3);
  });
});
