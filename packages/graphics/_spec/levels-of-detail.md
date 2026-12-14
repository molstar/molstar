# Levels of detail

A mesh, a tube or a surface is drawn at one of several levels (`LodLevelsValue`), an instance at the level of its depth
from the camera plane (`LodView.getRange`); finer levels may be made as a view wants them (`repr/levels-on-demand.ts`)
and, for a particle target, of the copies near the view alone (`repr/particles/representation/target/near-copies.ts`).

## 1. Nothing is dropped by a change of level

- **What a view draws is drawn at some level in every frame.** A change of level (by distance, a finer level made, let
  go, made again of other copies) shows an instance coarser or finer, never not at all. Why: a coarser shape for a frame
  is not noticed, a hole is; and a still image is one frame.
- **The coarsest level is always there, of everything**: made first, of every instance, never let go, never limited to a
  region. Every other rule falls back on it.
- **A finer level draws an instance only where it can**: made, its geometry drawing (`LevelsOnDemandKind.whenReady`),
  and holding that instance. Until then, and from the moment that stops being true, the next coarser level that can
  draws it (`LevelsOnDemand.refresh`: a level draws its range only if every coarser one does too; `setOff`).
- **Turned off before it is wrong, on after it is right.** What makes a level unable to draw an instance takes the level
  off before the frame that would show it is culled (`Scene.tellView`, from `Renderer.update`: the view told before
  anything is culled for it); a level is on again only once what it draws is made and told what draws it. Why: off a
  frame late is a hole for a frame.
- **While the levels are made again the coarsest draws everything** (`LevelsOnDemand.setPaused`, set when an update of
  the props or the data begins and told at once, unset as the levels are read again). The one of every item stays the
  coarsest where the count of levels changes: the finest are dropped or added. Why: the levels are made one after
  another, a finer one made again draws nothing till read, and the coarsest before it still left that range to it.
- **Two levels in a fade band both hold the instance** (`LodLevelsValue.fade`: a dither between them over a band before
  a boundary). The coarser level is drawn from the band's start, the finer one to its range's end: neither reaches past
  what it holds.

## 2. A level of the copies near a view

- **A finer level's visual is of the copies within a region about the view** (the view's volume to the level's end, a
  sphere about it twice as large; all copies for a view without an end or a list being moved). Why: a level's object of
  every copy of its targets costs by that count at each change, where a view draws a few of them at that level.
- **A level is drawn while the view's volume is within its region**, else it is off (§1). Near the region's edge its
  visuals are made again about the view, their geometry kept.
- **While they are made again the view is within the region before and the new one**, else the level is off; the new
  region is the level's once every visual is of its copies and what draws them is told. A level off when that began
  stays off until then, and so does one whose making was left unfinished. Why: until then some visuals hold the one
  region's copies and some the other's.
- **A view still within a level's region makes it again no sooner than `NearRemakeMs` after the last time; one outside
  it at once.** Why: near a region's edge the level still draws whole, so a view moving on steadily need not make it
  again each time it nears one; outside, the coarser level stands in until it is made.
- **Not covered**: a view of another camera (a ray pick's) is told as any, and can take levels off and have them made
  about it.

## 3. Held by a host

- **A host may hold the levels** (`LevelsOnDemand.setHeld`; a particle target's:
  `ParticleTargetRepresentation.setLevelsHeld`): while held nothing is made, made again about a view (§2) or let go.
  What is made draws on; a level turned off stays off, the coarser one in its place (§1 holds as it is). Released, the
  view is told again and what it wants is made. Why: a host that bounds its own work in a move (a task's time, a
  frame's) cannot bound what a view sets off here; held, a move costs what it draws.
- **Not a prop**: a change of props makes the levels again (the coarsest alone meanwhile, §1); a hold changes nothing
  drawn.
