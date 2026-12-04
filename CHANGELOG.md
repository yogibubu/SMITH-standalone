# Changelog

## 0.1.0rc8

- Resolve the rank of each projected coefficient block by SVD before
  normalizing individual directions. The tolerance scales with the source
  block and machine precision, avoiding amplification of cancellation noise
  without imposing an absolute 1e-8 cutoff.
- Correct the Ag3 D3h stretching decomposition to one A1' coordinate and two
  E' coordinates, with total Wilson B rank three.
- Add the reported Ag3 geometry as the packaged `ag3` example and regression
  tests for symmetry subspaces, rank, coefficient scaling, roundoff, and weak
  physical directions.
- Record the symmetry correction revision separately from the bundled
  implementation's base revision in `SMITH_PROVENANCE`.

Thanks to Maria Pilar de Lara-Castells for the report and reproducible test.
