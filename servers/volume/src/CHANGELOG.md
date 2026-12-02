# 0.9.8

- Add `idNormalization` config prop to serve requests by legacy (`1abc`) and extended (`pdb_00001abc`) PDB ids from the
  same storage.

# 0.9.7

- Avoid grid expansion when requiring unit cell.

# 0.9.6

- Add `health-check` endpoint + `healthCheckPath` config prop to report service health.

# 0.9.5

- Better query response box resolution.

# 0.9.4

- Support for CCP4 Mode 1.
- Asking for summary for a non-existing entry will now correctly return 404.
- Automatically determine max block size for large entries.

# 0.9.3

- Fixed a bug in CIFTools (BinaryCIF encoding).

# 0.9.2

- Changed "EM" naming access scheme.

# 0.9.1

- Removed max fractional dimension checking.
- Fix a bug in MDB packer.

# 0.9.0

- Rewrote pretty much everything to add downsampling.

# 0.8.4

- Add support for converting CCP4 mode 0 maps.

# 0.8.3

- Allow periodic boundary for P 1 spacegroup.

# 0.8.2

- Fixed axis ordering issue.

# 0.8.1

- Updated value encoding.

# 0.8.0

- Let's call this an initial version.
