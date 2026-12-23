# Lane FADES: a dither where a change of stage crosses render objects, worked as a thread

**Written after the work** from [its thread](../threads/fades.md) (the author: "lets follow the scaffold's method";
the thread template's records). No lane for the store's band: built and judged with the author in the orchestrator's
session; the off-store half handed to OFFSTORE-FADES ([its brief](offstore-fades.md)).

**Why**: the author, on sphere levels: "dither and fading could be useful for in between render objects even if same
kind"; the goal "not to find the best param values but enable the functionallity and show that it can be useful".

**Items**, what was built, in order:

1. **A band between a copy's stages in the page store**: the cull puts a copy in a band before a boundary at both
   stages, with complementary fades; one threshold function for the fragments and the sphere raster.
2. **Fade modes per side**: `dither`, `none`, `size` (the author: "Neither side dithers is not pointless if combined
   with a fade"); across two objects the larger overlap, within one its own `fade`; combined modes to followups.
3. **The band's image**: Gaussian surfaces in the store split a band copy's pixels between levels, none dropped.
4. **Fixes from a review**: `t` in the raster's 14 bits, the CPU's share as the cull reads it, a band clamped before the
   previous boundary. Two-sided bands dropped (the author: "not worth it").
5. **`fadeBy`**: the band taken by the copy, its spheres' centres or each fragment; only programs that draw such a band
   carry it (the author: "should not be costly when instance is used").
6. **An object's own range as a band off the store**: complementary ends, also with levels; a level draw's share in Å
   where `lodAt` reads it; the Automatic Detail preset's ranges as bands.
7. **A large copy's sweep**: by fragment its far rows change first, by the copy all at once.
8. **Off the store as in it** (OFFSTORE-FADES): WebGL's band between levels, modes and `fadeBy` for unmerged and merged
   objects on the CPU and GPU culls, the merge key, one fade rule, a target's band params reaching its levels.

**Not done**: a merged particle target drawn as levels of their own objects; gaussian, molecular and sites targets'
band params untested (blob only); combined modes; two representations' depth gap; the WebGL viewer by eye.
