/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A small kinemage with one list of each kind the extension draws: dots, vectors and balls (one shape each: Dots,
// Lines, Spheres). A caption names it; no @pdbfile.

export const Kin = `@kinemage 1
@caption A probe contact sketch for the extension's tests
@viewid {Front}
@zoom 1.2
@center 4 5 6
@master {contacts}
@master {main chain}
@group {Probe} dominant
@subgroup {small overlap}
@dotlist {contact dots} color=sky master={contacts}
{O GLY 7} sky 4.25,5.25,6.25
{N SER 8} sky 4.75,5.5,6.5
{N SER 8} pink 5.25,5.75,6.75
@group {Model}
@subgroup {trace}
@vectorlist {main chain} color=white width=2 master={main chain}
{CA GLY 7} P 3.0,4.0,5.0 {CA SER 8} 6.8,4.0,5.0
{CA THR 9} 8.1,7.4,5.5
@balllist {ions} color=lime radius=0.8
{ZN 101} r=0.8 5.0,5.0,8.0
{ZN 102} lime r=0.7 9.0,6.0,8.0
`;
