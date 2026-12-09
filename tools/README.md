# Repository file verification

Run the standard-library-only verification command from any directory:

```bash
python /path/to/SB-PIP-integration-analysis/tools/verify_repository.py
```

It reads `manifests/file_manifest.tsv` and checks each listed file's byte length,
SHA-256 and Git blob SHA-1. It also checks the syntax of every listed `.py` file
with `ast.parse`. The original root-level `g4_and_palindromes_triplexes.py` is the
single explicit syntax exclusion because it is an incomplete historical Colab
export; its size and hashes are still checked. No other Python source is silently
excluded.

The command only checks files listed in the manifest. The manifest itself is not
self-hashed. An alternative manifest can be selected with `--manifest PATH`;
an explicit relative path is resolved from the current working directory, while
file paths inside any manifest are resolved from this repository's root.

The output is JSON containing `verified_files`, `syntax_checked`,
`known_legacy_syntax_exclusions`, and `errors`. Any discrepancy produces a nonzero
exit code. This is a read-only integrity and syntax check: it does not import or
execute scientific scripts, regenerate outputs, access the network, or validate
biological conclusions. No additional packages or Git executable are needed.
