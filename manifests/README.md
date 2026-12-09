# File inventory and source records

`file_manifest.tsv` lists every tracked project file except itself. It records
the repository-relative path, byte length, SHA-256, Git blob SHA-1, source label,
status and relevant packaging notes. The manifest excludes itself to avoid a
recursive checksum; Git records its own blob identifier in the repository tree.

Sources refer to supplied filenames, recovered ZIP members, public datasets or
the recorded original repository commit. They do not imply that missing raw
inputs or biological provenance have been independently authenticated. Status
labels distinguish historical material, provisional work and documentation.
`external_sources.tsv` records public source links and known checksums, including
the full timing reference matrix that is linked rather than bundled.

From the repository root, `python tools/verify_repository.py` checks the listed
bytes/hashes and Python syntax without running scientific scripts. See
[packaging notes](../docs/PACKAGING_NOTES.md) for what changed during consolidation.
