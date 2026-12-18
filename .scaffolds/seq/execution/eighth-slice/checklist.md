# Checklist: the eighth slice

- [x] the plan (this folder) (`dd599cd27`)
- [x] S21: `binned.closed`, the pLDDT scheme closed above (`57f31908f`; the hover sweep's digests `f89eec839`)
- [x] S22: the NCBI genetic codes (`808db8304`)
- [x] S23: `emphasis.minBandPx` (`1cac65933`)
- [x] S24: `setSectionFolded` loads the groups chunk (`1097b790c`); blocks moved out (plan, Approach)
- [x] S25: `section.summary`, the language to `0.13.0` (`0d6e9b1e3`; the extensions' `requires` `e93b9fa30`)
- [x] the checks: the quick lane over `packages/seq`, `packages/struct`, core's util (8,515 passed); the medium lane over
      the same (after the digests); `tsc -b`; lint (5 warnings, none new); format (`833b5d5b7`); the instance's
      (`ec-ids`, `closed-work`, `links`, `file-size` ok; `no-design-citations` and `designs-in-specs` report only
      files outside this slice, as on the base); `check:workspace` stops at the registry dump for an unbuilt image
      (`packages/extensions/backgrounds`, not this slice's)
