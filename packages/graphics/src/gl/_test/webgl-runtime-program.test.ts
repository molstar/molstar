/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { QuadSchema, QuadValues } from '../compute/util.js';
import { acquireRuntimeProgram } from '../runtime-program.js';
import { getGLContext, tryGetGLContext } from './gl.js';

const good = ['void main() {', '    gl_FragColor = vec4(1.0, 0.0, 0.0, 1.0);', '}'].join('\n');
// line 3: an undeclared name, after a comment (its line kept: the source is not normalized)
const bad = ['// a comment', 'void main() {', '    gl_FragColor = vec4(missing);', '}'].join('\n');
// line 5: after a conditional (its lines kept by the preprocessor)
const badWithConditional = [
  '#ifdef dNothing',
  'float unused;',
  '#endif',
  'void main() {',
  '    gl_FragColor = vec4(missing);',
  '}',
].join('\n');

describe('a runtime program on WebGL', () => {
  const ctx = tryGetGLContext(16, 16);

  (ctx ? it : it.skip)(
    'is ready or fails with its errors in the lines of its fragment source, never drawing',
    { tags: ['medium'] },
    () => {
      const ctx = getGLContext(16, 16);
      const ok = acquireRuntimeProgram('test-webgl', { glsl: good });
      const failing = acquireRuntimeProgram('test-webgl', { glsl: bad });
      const conditional = acquireRuntimeProgram('test-webgl', { glsl: badWithConditional });
      expect(ctx.getProgramStatus(ok.shaderCode).state).toBe('unused');

      const items = [ok, failing, conditional].map((p) =>
        ctx.createComputeRenderItem('triangles', p.shaderCode, QuadSchema, { ...QuadValues }),
      );
      expect(ctx.getProgramStatus(ok.shaderCode)).toEqual({ state: 'ready' });

      const status = ctx.getProgramStatus(failing.shaderCode);
      expect(status.state).toBe('error');
      if (status.state !== 'error') return;
      expect(status.errors.some((e) => e.line === 3 && /missing/.test(e.message))).toBe(true);

      const withConditional = ctx.getProgramStatus(conditional.shaderCode);
      expect(withConditional.state === 'error' && withConditional.errors.some((e) => e.line === 5)).toBe(true);

      // a failed program draws nothing and throws nothing
      expect(() => items[1].render('compute')).not.toThrow();

      for (const item of items) item.destroy();
      ok.release();
      failing.release();
      conditional.release();
      ctx.destroy();
    },
  );

  (ctx ? it : it.skip)(
    'fails with its error where the preprocessor rejects its source, its render item made and never drawing',
    { tags: ['medium'] },
    () => {
      const ctx = getGLContext(16, 16);
      const rejected = acquireRuntimeProgram('test-webgl', { glsl: ['#bogus', good].join('\n') });
      let item: ReturnType<typeof ctx.createComputeRenderItem> | undefined;
      expect(() => {
        item = ctx.createComputeRenderItem('triangles', rejected.shaderCode, QuadSchema, { ...QuadValues });
      }).not.toThrow();
      const status = ctx.getProgramStatus(rejected.shaderCode);
      expect(status.state === 'error' && status.errors.some((e) => /bogus/.test(e.message))).toBe(true);
      expect(() => item!.render('compute')).not.toThrow();
      item!.destroy();
      rejected.release();
      ctx.destroy();
    },
  );
});
