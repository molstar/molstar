# Checklist: the eighth slice

- [x] the plan (this folder) (`e7d426538`)
- [x] S21: `binned.closed`, the pLDDT scheme closed above (`7f56da3b3`; the hover sweep's digests `369b596b6`)
- [x] S22: the NCBI genetic codes (`4b13c986a`)
- [x] S23: `emphasis.minBandPx` (`6c73910b1`)
- [x] S24: `setSectionFolded` loads the groups chunk (`880ca40d3`); blocks moved out (plan, Approach)
- [x] S25: `section.summary`, the language to `0.13.0` (`55c679e31`; the extensions' `requires` `d0874cfac`)
- [x] the checks: the quick lane over `packages/seq`, `packages/struct`, core's util (8,515 passed); the medium lane over
      the same (after the digests); `tsc -b`; lint (5 warnings, none new); format (`0abc128c8`); the instance's
      (`ec-ids`, `closed-work`, `links`, `file-size` ok; `no-design-citations` and `designs-in-specs` report only
      files outside this slice, as on the base); `check:workspace` stops at the registry dump for an unbuilt image
      (`packages/extensions/backgrounds`, not this slice's)
