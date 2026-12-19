#!/usr/bin/env node
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Prints the workspace's package graph (`package-graph.mjs`): what is published, in layer order (a publish order),
 * each package with its role and internal dependencies.
 *
 * Usage: node scripts/workspace/graph.mjs [--all] [--mermaid] [--dependents <name>] [--why <from> <to>]
 *   --all         private packages too (the default is the published ones)
 *   --mermaid     a Mermaid flowchart instead of the list
 *   --dependents  what depends on a package, directly and through others
 *   --why         the shortest path of dependencies from one package to another
 * A name may leave out `@molstar/`.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { loadPackageGraph, RuntimeFields } from './package-graph.mjs';

const args = process.argv.slice(2);
const graph = loadPackageGraph();
const full = (name) => (graph.nodes.has(name) ? name : `@molstar/${name}`);
const short = (name) => name.replace(/^@molstar\//, '');
const argAfter = (flag, count = 1) => {
  const i = args.indexOf(flag);
  return i < 0 ? undefined : args.slice(i + 1, i + 1 + count).map(full);
};

function fail(message) {
  console.error(message);
  process.exit(1);
}
for (const name of [...(argAfter('--why', 2) ?? []), ...(argAfter('--dependents') ?? [])])
  if (!graph.nodes.has(name)) fail(`No package ${name} in the inventory.`);

const why = argAfter('--why', 2);
const dependents = argAfter('--dependents');
if (why) {
  const path = graph.pathBetween(why[0], why[1]);
  if (!path) fail(`${short(why[0])} does not depend on ${short(why[1])}.`);
  console.log([short(why[0]), ...path.map((edge) => `${short(edge.to)} (${edge.field})`)].join('\n  -> '));
} else if (dependents) {
  const direct = graph.dependentsOf(dependents[0]);
  const all = new Set();
  const visit = (name) => {
    for (const dep of graph.dependentsOf(name)) if (!all.has(dep)) all.add(dep) && visit(dep);
  };
  visit(dependents[0]);
  console.log(`${short(dependents[0])}: ${direct.length} direct, ${all.size} in all`);
  for (const name of [...all].sort()) console.log(`  ${direct.includes(name) ? '*' : ' '} ${short(name)}`);
} else {
  const names = [...graph.nodes.values()].filter((node) => args.includes('--all') || !node.private).map((n) => n.name);
  const layers = graph.layers(names);
  if (args.includes('--mermaid')) {
    const included = new Set(names);
    const id = (name) => short(name).replace(/[^A-Za-z0-9]/g, '_');
    console.log('flowchart BT');
    for (const name of names) console.log(`  ${id(name)}["${short(name)}"]`);
    for (const edge of graph.edges)
      if (included.has(edge.from) && included.has(edge.to) && RuntimeFields.includes(edge.field))
        console.log(`  ${id(edge.from)} ${edge.field === 'peerDependencies' ? '-.->' : '-->'} ${id(edge.to)}`);
  } else {
    layers.forEach((layer, i) => {
      console.log(`Layer ${i}`);
      for (const name of layer) {
        const node = graph.nodes.get(name);
        const deps = graph.edgesFrom(name).map((e) => short(e.to) + (e.field === 'peerDependencies' ? ' (peer)' : ''));
        const flags = [node.role, node.private ? 'private' : ''].filter(Boolean).join(', ');
        console.log(`  ${short(name)} [${flags}]${deps.length ? ` -> ${deps.sort().join(', ')}` : ''}`);
      }
    });
    const cycles = graph.cycles();
    if (cycles.length) console.log(`\nCycles:\n${cycles.map((c) => `  ${c.map(short).join(' -> ')}`).join('\n')}`);
  }
}
