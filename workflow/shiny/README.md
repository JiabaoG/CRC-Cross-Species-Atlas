# Shiny code candidate

The application source is bound to the locally tested CRC Atlas Final Freeze v5. See `Source_binding.tsv` for the original and candidate hashes. The manuscript's fixed human-reference rZ model calibration is retained for all 30 Primary GEPs. The browser code for existing scientific views is included. Programme display labels and effective-signature summaries are left empty in the code-only tree pending a reviewed data binding. Code-only mode exposes no study payload.

## Use

Install R with `shiny`, `jsonlite`, `digest`, `htmltools` and `httpuv`. Observed test-environment versions are recorded in `environments/shiny-environment.tsv`.

From the repository root run `Rscript workflow/shiny/launch.R 7410` and open the printed loopback address. The launch port is selectable. Set `ATLAS_LANGUAGE_MODE=bilingual` to enable the language switch. The default is English. There is no change to the original running application.

An authorised local aggregate payload may be provided explicitly in a directory outside `app/www`.

```sh
CRC_SHINY_PAYLOAD_DIR="/absolute/path/to/approved/aggregate_payload" \
  Rscript workflow/shiny/launch.R 7410
```

Keep the input directory private. Use the six-file versioned payload with `DEV_DATA_MANIFEST.json`, `coverage.tsv`, `programs.tsv`, `figure6.tsv`, `figure3_program_info.json`, `model_sources.tsv` and `homepage_about.json`. The manifest format is 1 and its `files` object must map exactly those six filenames to lowercase SHA256 digests. Startup checks each digest, the frozen key schema, missing positions and score scale/version. This interface consumes the bound model scores and performs no new scoring.

The application retains its loopback request checks for the aggregate payload. This code candidate contains no coordinates, cell scores, clinical payload, reference rasters, or study lookup tables from the browser bundle. Adding any of those resources requires a separately reviewed binding of the exact asset set and browser access. The local code-only candidate does not prepare an internet deployment.

## Checks performed

Run `python3 tests/shiny/smoke.py` from the repository root. This starts the Shiny application object without a listening server, checks code-only startup, and validates a temporary synthetic aggregate fixture. The fixture exercises valid zero, unavailable scores, checksum rejection, calibration-version rejection, and the browser-directory path guard. It is not a replay of research results. The code-only projection has not been accepted as a public service.
