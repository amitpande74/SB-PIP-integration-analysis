# Public source provenance

`public_source_records.tsv` lists the public accessions and source URLs used in
the earlier file identification work. It also retains byte lengths and SHA-256
checksums of the previously retrieved source snapshots, which are not bundled.
Full GEO/ENCODE records can contain researcher contact information and unrelated
donor/sample metadata; those fields are outside this scientific code/data archive.

`timing_download_manifest.json` is the earlier technical download record, with
public URLs and file hashes only. Its listed `.soft` snapshots are linked in the
source index rather than included. The empty ENCODE track inventory records that
no track rows were retained by that earlier lookup; it is not evidence that the
underlying ENCODE resource contains no files.

`GSH1_README.md` preserves the previously recovered external GSH-method description
and its own source/licence information. The actual GSH interval file used in the
T-cell report still needs recovery; this description does not substitute for it.
