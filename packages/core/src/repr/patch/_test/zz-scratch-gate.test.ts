import { describe, expect, it } from 'vitest';
import { applyPatch, diff, merge3 } from '../../patch.js';
import type { Node } from '../../tree/index.js';

const n = (kind: string, extra: Partial<Node> = {}): Node => ({ kind, ...extra });
const note = (text: string) => ({ type: 'comment', text, at: 'head' }) as any;

describe('gate scratch', () => {
  it('R18: remove last child drops children; a [] the node had kept', () => {
    const root = n('r', { children: [n('p', { id: 'p', children: [n('x')] })] });
    const r = applyPatch(root, { ops: [{ op: 'remove', at: ['p'], child: 0 }] }) as any;
    console.log('T1', JSON.stringify(r.root));
    const root2 = n('r', { children: [n('p', { id: 'p', children: [] })] });
    const r2 = applyPatch(root2, { ops: [{ op: 'insert', parent: ['p'], place: { index: 0 }, node: n('x') }, { op: 'remove', at: ['p'], child: 0 }] }) as any;
    console.log('T1b', JSON.stringify(r2.root), r2.ok);
    const root3 = n('r', { children: [n('p', { id: 'p', remarks: [note('a')] })] });
    const r3 = applyPatch(root3, { ops: [{ op: 'remark', at: ['p'], remarks: [] }] }) as any;
    console.log('T2', JSON.stringify(r3.root));
    // move of a node's last child to another parent
    const root4 = n('r', { children: [n('p', { id: 'p', children: [n('x')] }), n('q', { id: 'q', children: [n('y')] })] });
    const r4 = applyPatch(root4, { ops: [{ op: 'move', at: ['p'], child: 0, parent: ['q'], place: { index: 1 } }] }) as any;
    console.log('T1c', JSON.stringify(r4.root), JSON.stringify(r4.changes), JSON.stringify(r4.inverse ?? r4.inversePatch));
  });
  it('move of id-less child into id-only parent by last', () => {
    const root = n('r', { children: [n('p', { id: 'p', children: [n('x')] }), n('q', { id: 'q', children: [n('y', { id: 'y' })] })] });
    const r = applyPatch(root, { ops: [{ op: 'move', at: ['p'], child: 0, parent: ['q'], place: { last: true } }] }) as any;
    console.log('T6', r.ok, JSON.stringify(r.root), r.issues?.map((i: any) => i.code));
    const r2 = applyPatch(root, { ops: [{ op: 'insert', parent: ['q'], place: { last: true }, node: n('z') }] }) as any;
    console.log('T6b', r2.ok, r2.issues?.map((i: any) => i.code));
  });
  it('operator form by index', () => {
    const root = n('r', { children: [n('p', { id: 'p', children: [n('x')] })] });
    const op = [...['+']][0];
    const r = applyPatch(root, { ops: [{ op: 'insert', parent: ['p'], place: { index: 0 }, node: n(op, { args: [1, 2] }) }] }) as any;
    const r2 = applyPatch(root, { ops: [{ op: 'insert', parent: ['p'], place: { index: 0 }, node: n(op, { id: 'k', args: [1, 2] }) }] }) as any;
    const r3 = applyPatch(root, { ops: [{ op: 'insert', parent: ['p'], place: { index: 0 }, node: n(op, { children: [n('x')] }) }] }) as any;
    console.log('T7', r.ok, r2.ok, r2.issues?.map((i: any) => i.code), r3.ok, r3.issues?.map((i: any) => i.code));
  });
  it('merge: remark-only per child path', () => {
    const base = n('r', { children: [n('p', { id: 'p', children: [n('x', { params: { v: 1 } }), n('x', { params: { v: 2 } })] })] });
    const ours = n('r', { children: [n('p', { id: 'p', children: [n('x', { params: { v: 1 }, remarks: [note('o')] }), n('x', { params: { v: 2 } })] })] });
    const theirs = n('r', { children: [n('p', { id: 'p', children: [n('x', { params: { v: 1 } }), n('x', { params: { v: 2 }, remarks: [note('t')] })] })] });
    const m = merge3(base, ours, theirs) as any;
    console.log('T3', m.ok, JSON.stringify(m.root ?? m.conflicts));
    const theirs2 = n('r', { children: [n('p', { id: 'p', children: [n('x', { params: { v: 1 }, remarks: [note('t')] }), n('x', { params: { v: 2 } })] })] });
    const m2 = merge3(base, ours, theirs2) as any;
    console.log('T3b', m2.ok, JSON.stringify(m2.conflicts?.map((c: any) => [c.kind, c.at])));
    // ours adds a child, theirs remarks one
    const ours3 = n('r', { children: [n('p', { id: 'p', children: [n('x', { params: { v: 1 } }), n('x', { params: { v: 2 } }), n('x', { params: { v: 3 } })] })] });
    const m3 = merge3(base, ours3, theirs) as any;
    console.log('T4', m3.ok, JSON.stringify(m3.conflicts?.map((c: any) => [c.kind, c.at])));
    // both insert same id'd child equally
    const both = n('r', { children: [n('p', { id: 'p', children: [n('x', { params: { v: 1 } }), n('k', { id: 'k' }), n('x', { params: { v: 2 } })] })] });
    const m4 = merge3(base, both, both) as any;
    console.log('T8', m4.ok, JSON.stringify(m4.root));
    // ours inserts id'd k, theirs inserts id'd k at another place
    const other = n('r', { children: [n('p', { id: 'p', children: [n('k', { id: 'k' }), n('x', { params: { v: 1 } }), n('x', { params: { v: 2 } })] })] });
    const m5 = merge3(base, both, other) as any;
    console.log('T8b', m5.ok, JSON.stringify(m5.conflicts?.map((c: any) => [c.kind, c.at, c.ours.length, c.theirs.length])));
    // id-less parent in theirs only: base id'd only
    const b6 = n('r', { children: [n('p', { id: 'p', children: [n('a', { id: 'a' })] })] });
    const o6 = n('r', { children: [n('p', { id: 'p', params: { z: 1 }, children: [n('a', { id: 'a' })] })] });
    const t6 = n('r', { children: [n('p', { id: 'p', children: [n('a', { id: 'a' }), n('x')] })] });
    const m6 = merge3(b6, o6, t6) as any;
    console.log('T9', m6.ok, JSON.stringify(m6.root));
  });
  it('diff round trip mixed', () => {
    const a = n('r', { children: [n('p', { id: 'p', children: [n('x'), n('a', { id: 'a' }), n('y'), n('b', { id: 'b' }), n('x')] })] });
    const b = n('r', { children: [n('p', { id: 'p', children: [n('b', { id: 'b' }), n('x'), n('z'), n('a', { id: 'a', params: { q: 1 } }), n('x', { remarks: [note('r')] })] })] });
    const d = diff(a, b);
    console.log('T5', JSON.stringify(d.ops));
    const r = applyPatch(a, d) as any;
    console.log('T5r', r.ok, JSON.stringify(r.root) === JSON.stringify(b));
  });
});
