# Adding sources and materials

Read {doc}`/data`, {doc}`/the-data/quantities` and {doc}`/register` before adding
data. The [working rules](https://github.com/LupoLab/optmat/blob/main/AGENTS.md)
define the required evidence; this page gathers the workflow.

## A source or correction

1. Create `src/optmat/data/sources/<source>.toml`. Record the citation and DOI when
   available, technique, measurement conditions, density and wavelength conventions,
   uncertainties and their levels, and the location of every dataset or formula.
2. Write `tools/extract/<source>.py` to extract the printed tables. Preserve the
   printed strings. Values found only in the text go in inline `points` with their
   page. Reproduced values name their original source and are not fitted beside it.
3. Check the table image wherever extraction warnings or structural ambiguities
   affect values. Prefer printed numbers or supplied data to digitisation. The
   figure-extraction rules and approval requirements are in the working rules
   (TC-699); raster values are never fitted.
4. Express corrections as errata with the printed value, replacement, reason and
   evidence. Re-run extraction to change a data file; never hand-edit it.
5. Add {doc}`register` entries for the transcription, checks, corrections and doubts.
6. Rewrite the catalogue index with `uv run python tools/catalogue_index.py`. The
   index, `src/optmat/data/catalogue_index.json`, tells a search by material,
   quantity or formula which records to read; a test fails until it matches the
   records, after any edit to one. An installed copy whose index is out of date warns
   and reads the records themselves.
7. Run the extraction lane and full {doc}`testing` gate. If the data affect a fit,
   also follow {doc}`fitting`.

## Reproducing extraction

Extraction scripts read the curators' paper library. The package does not need this
private library at runtime. The library has two forms, and a script reads the one its
paper was curated from (TC-1097):

- **The earlier library** (`$PAPER_LIBRARY`), prepared with
  [paperextract](https://github.com/jtravs/paperextract): a directory per paper, named by
  the source record's `library` key. Its scripts call `table` and `attachment` of
  `tools/extract/_library.py`. It is superseded, and no new source is curated from it.
- **The research group's library** (`$GROUP_LIBRARY`), from which every new source is
  curated: one archive per paper, `<library>.zip`. Its scripts call `archive_table`,
  which takes the table's printed label as well as its id, because the archive's ids are
  positional and the label catches a renumbering. The library marks the cells on which
  its independent readings of the page disagree, and a table whose structure it could
  not confirm. `archive_table` refuses such a table until the script lists the marked
  cells as `checked` (or sets `structure_checked`): compare each with the table's image
  first, and record the comparison in the register entry. `archive_original` returns the
  paper's PDF, for a figure that is read from the drawing.

The table ids of the two forms differ, so a source is not moved from one to the other by
changing a path: its script is rewritten against the group library's tables and its
committed files must come out unchanged.

```sh
PAPER_LIBRARY=<path> GROUP_LIBRARY=<path> uv run poe test-library
```

A script whose library is not configured is skipped, and the summary says which.

The tests re-run the scripts into temporary output and compare with the committed
files. If the paper is unavailable in the library, state that limitation; a maintainer
must reproduce the extraction before the change can be verified. A transcription
must still be checked against its primary source, not reconstructed from memory.

## A material or quantity

Register the material in `src/optmat/data/materials.toml` before adding its data.
For a new gas, add the gas entry, sources, fit configuration and stored fit,
default-model choice with its reason, gallery example, accuracy rows and register
entries. Apply the fitting and verification requirements above.

A new quantity needs a vocabulary definition and documentation before data use it.
A new quantity family, medium or model family follows the
{doc}`/oeps/oep-0000-process` process. Shared functionality belongs in the core only
when a second medium needs it; the core must not import a medium's subpackage.
