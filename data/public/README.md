# Recovered public reference inputs

- `replication_timing/`: original published SB insertion file and selected
  processed timing columns, with their provenance records. The insertion file
  is hg18; the processed timing bins are hg38. No liftover is implied.
- `nonb_samples/`: chromosome-22 mirror-repeat/Z-DNA annotation samples and
  source manifests. These samples are not a complete genome-wide annotation.
- `source_metadata/`: technical retrieval manifests and public accession links
  for the source records. Full metadata snapshots containing contact or unrelated
  donor/sample details are not bundled.

The full 38 MB timing matrix remains at its original GEO URL with checksum in
`../../manifests/external_sources.tsv`; the selected columns used in the
archived calculation are bundled. Third-party data retain their source terms.
