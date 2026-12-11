# Changelog

## plyranges 1.35.2

- [`select()`](https://dplyr.tidyverse.org/reference/select.html) gives
  clearer errors
  ([\#99](https://github.com/tidyomics/plyranges/issues/99)). A column
  that does not exist gives tidyselect’s message, which names that
  column. A core range column, such as `start` or `strand`, gives a
  message that names only that column and suggests
  `.drop_ranges = TRUE`. Before, all of these errors listed every core
  column. plyranges now needs tidyselect 1.2.0 or later.

- [`select()`](https://dplyr.tidyverse.org/reference/select.html) on
  grouped ranges works again. Before, it stopped with an error for every
  column.

- grouped
  [`group_by()`](https://dplyr.tidyverse.org/reference/group_by.html),
  [`filter()`](https://dplyr.tidyverse.org/reference/filter.html) and
  [`summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  are faster, most of all with many groups. They number the groups by
  hashing and share one row partition of the groups.

- grouped
  [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html)
  evaluates expressions that call only pure base functions, such as
  [`mean()`](https://rdrr.io/pkg/BiocGenerics/man/mean.html) and
  arithmetic, without dplyr’s data mask. Other expressions still go
  through dplyr. plyranges now imports vctrs and needs dplyr 1.1.0 or
  later.

- grouped
  [`slice()`](https://rdrr.io/pkg/IRanges/man/slice-methods.html),
  [`slice_head()`](https://dplyr.tidyverse.org/reference/slice.html),
  [`slice_tail()`](https://dplyr.tidyverse.org/reference/slice.html),
  [`slice_min()`](https://dplyr.tidyverse.org/reference/slice.html) and
  [`slice_max()`](https://dplyr.tidyverse.org/reference/slice.html) are
  faster. Their time now grows linearly with the number of groups.
  Before, grouped
  [`slice()`](https://rdrr.io/pkg/IRanges/man/slice-methods.html) took
  time quadratic in it.

- [`slice_head()`](https://dplyr.tidyverse.org/reference/slice.html),
  [`slice_tail()`](https://dplyr.tidyverse.org/reference/slice.html),
  [`slice_min()`](https://dplyr.tidyverse.org/reference/slice.html),
  [`slice_max()`](https://dplyr.tidyverse.org/reference/slice.html) and
  [`slice_sample()`](https://dplyr.tidyverse.org/reference/slice.html)
  now cut an `n` larger than the ranges, or than a group, to that size,
  as dplyr does. Before, they stopped with an error.
  `slice_sample(replace = TRUE)` still draws `n` ranges.

- [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html) of a
  grouping column now updates the groups after the call, as in dplyr.
  Before,
  [`group_keys()`](https://dplyr.tidyverse.org/reference/group_data.html)
  and
  [`summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  used the old groups. This also applies to an indirect change: ranges
  grouped by `end` get new groups after `mutate(width = ...)`.

- [`group_by()`](https://dplyr.tidyverse.org/reference/group_by.html) on
  a double or complex column with `NA` or `NaN` now gives these rows
  groups of their own, as dplyr does. Before, they had no group:
  [`filter()`](https://dplyr.tidyverse.org/reference/filter.html) and
  [`slice()`](https://rdrr.io/pkg/IRanges/man/slice-methods.html)
  dropped them, and
  [`summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  gave wrong counts.

- [`join_overlap_left()`](https://tidyomics.github.io/plyranges/reference/overlap-joins.md)
  and its variants now accept `List` and `XStringSet` metadata columns
  on the right, for example `CharacterList`, `DNAStringSet`,
  `GRangesList` and `SplitDataFrameList`. Ranges without an overlap get
  an empty element in these columns. Before, the join stopped with
  “subscript contains NAs”
  ([\#91](https://github.com/tidyomics/plyranges/issues/91)).

- [`join_overlap_left()`](https://tidyomics.github.io/plyranges/reference/overlap-joins.md)
  and its variants now accept nested `DataFrame` and `data.frame`
  metadata columns on the right. Ranges without an overlap get a row of
  `NA` values in these columns.

- If all ranges overlap,
  [`join_overlap_left()`](https://tidyomics.github.io/plyranges/reference/overlap-joins.md)
  now keeps the levels of factor `Rle` columns on the right. If a column
  cannot hold missing values, the error message now names the column.

- If a metadata column named `distance` exists on only one side,
  `join_overlap_left(distance = TRUE)` now stops with an error. Before,
  it overwrote that column or stopped with an unclear error. If both
  sides have one, the suffixes rename them as usual.

- `join_overlap_left(distance = TRUE)` on `IRanges` now adds the
  distance column. Before, it ignored the argument.

- [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html) now
  keeps a base list value as one list column. Before, it split the list
  into several columns or recycled its first element
  ([\#91](https://github.com/tidyomics/plyranges/issues/91)).

- If some ranges have no overlap, `join_overlap_left(distance = TRUE)`
  and `join_overlap_left_directed(distance = TRUE)` now keep the types
  of the right metadata columns. Before, the columns of these ranges
  were out of order, and values changed type, for example from integer
  to character.

- [`group_split()`](https://dplyr.tidyverse.org/reference/group_split.html)
  now takes `.keep`, as the dplyr generic does. The old `keep` argument
  still works but gives a deprecation warning. This removes the S3
  generic/method warning in `R CMD check`
  ([\#104](https://github.com/tidyomics/plyranges/issues/104)).

- [`group_data()`](https://dplyr.tidyverse.org/reference/group_data.html)
  now works on ungrouped ranges. It returns one group that holds every
  range, as dplyr does. Before, the method was not registered.

- [`join_mcols_inner()`](https://tidyomics.github.io/plyranges/reference/mcols-joins.md)
  and
  [`join_mcols_left()`](https://tidyomics.github.io/plyranges/reference/mcols-joins.md)
  now pass `...` to
  [`S4Vectors::merge()`](https://rdrr.io/pkg/S4Vectors/man/Vector-merge.html),
  as documented. Before, any extra argument failed with “unused
  argument”.

- The validity check of anchored ranges now rejects an anchor with more
  than one value. Before, this check had no effect.

- removed the unregistered
  [`sample_n()`](https://dplyr.tidyverse.org/reference/sample_n.html)
  method, which dplyr never reached. Use
  [`slice_sample()`](https://dplyr.tidyverse.org/reference/slice.html)
  instead. Also removed unused internal code and unused imports.

## plyranges 1.35.1

- [Chen-Yang Su](https://github.com/chenyangsu) fixed
  [`slice_sample()`](https://dplyr.tidyverse.org/reference/slice.html),
  [`slice_min()`](https://dplyr.tidyverse.org/reference/slice.html) and
  [`slice_max()`](https://dplyr.tidyverse.org/reference/slice.html)
  ([\#133](https://github.com/tidyomics/plyranges/issues/133)):
  `weight_by` and `order_by` are now evaluated against the ranges, so
  they accept core columns such as `width` or `start` and expressions
  such as `width * gc`, as well as `Rle` metadata columns. This applies
  to grouped ranges too.
- fixed the *fluentGenomics* workflow link in the README
  ([\#132](https://github.com/tidyomics/plyranges/issues/132))

## plyranges 1.34.0

- added
  [`tile_ranges_directed()`](https://tidyomics.github.io/plyranges/reference/ranges-tile.md)
  and
  [`slide_ranges_directed()`](https://tidyomics.github.io/plyranges/reference/ranges-tile.md),
  strand-aware versions of
  [`tile_ranges()`](https://tidyomics.github.io/plyranges/reference/ranges-tile.md)
  and
  [`slide_ranges()`](https://tidyomics.github.io/plyranges/reference/ranges-tile.md)
  ([\#112](https://github.com/tidyomics/plyranges/issues/112),
  [\#127](https://github.com/tidyomics/plyranges/issues/127)). For
  `GRanges` only, they order tiles/windows on negative strand ranges
  from right to left, matching the direction of transcription, e.g.
  `tile_ranges_directed(gr, width = 2)`
- [Stevie Pederson](https://github.com/smped) fixed
  [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html) so
  that column names are kept exactly as given when new columns are added
  ([\#126](https://github.com/tidyomics/plyranges/issues/126))
- added tests for non-standard evaluation with metadata columns that
  share a name with a function (e.g. `gc`), after upstream changes in
  S4Vectors
- added a note to the README and the introduction vignette about
  [`between()`](https://tidyomics.github.io/plyranges/reference/element-setops.md),
  [`n()`](https://tidyomics.github.io/plyranges/reference/n.md) and
  [`n_distinct()`](https://tidyomics.github.io/plyranges/reference/n_distinct.md),
  which behave differently from the `dplyr` versions, and how to call
  the `dplyr` versions explicitly

## plyranges 1.32.0

- added new functionality for `slice_*`, as in dplyr, including head,
  tail, max, min and sample. These include the dplyr arguments such as
  `n`, `prop`, and `weight_by` (for sampling).
- added `join_mcols_left(x,y)` for GRanges `x` and tabular `y`
- added `distance=TRUE` option for `join_overlap_*`

## plyranges 1.31.5

- added `distance=TRUE` option for `join_overlap_*`
- added `join_mcols_left(x,y)` for GRanges `x` and tabular `y`

## plyranges 1.27.6

- added [`pull()`](https://dplyr.tidyverse.org/reference/pull.html)
  method for Ranges objects that extracts a single column as a vector
- moved `dplyr` to Depends and removing tidyverse reexports

## plyranges 1.9.3

- minor spelling and layout fixes to vignette,
- [@PeteHaitch](https://github.com/PeteHaitch) corrected table layout in
  vignette

## plyranges 1.9.2

- minor documentation fixes

## plyranges 1.9.1

- [Spencer Nystrom](https://github.com/snystrom) has made several
  significant contributions to the `join_nearest` family of functions:

  1.  `join_nearest_(x, y, ..., distance = TRUE)` family of functions
      now takes a new argument, `distance`, which allows the user to add
      a column for the distance of the nearest range `y` to that in `x`.
  2.  `add_nearest_distance_(x, y, ...)` family of functions, which will
      add a new metadata column to the `x` ranges object which contains
      the distance to its nearest neighbor in `y`. If there are no
      nearest neighbors, the new column will be given a missing value.

## plyranges 1.7.16

- refactoring of select internals, improved speed when casting a GRanges
  -\> DataFrame

## plyranges 1.7.15

- further fixes to reduce/disjoin internals

## plyranges 1.7.14

- fixes reduce/disjoin internals cleans up disjoin cases when an
  expansion occurs

## plyranges 1.7.13

- set tidyselect version to be v 1.0
- set coverage method for delegating ranges
- fix docs for bam reading

## plyranges 1.7.11

- move from
  [`tidyselect::vars_select()`](https://tidyselect.r-lib.org/reference/vars_select.html)
  to
  [`tidyselect::eval_select()`](https://tidyselect.r-lib.org/reference/eval_select.html)

## plyranges 1.7.7

- update handling of list columns,
  [`expand_ranges()`](https://tidyomics.github.io/plyranges/reference/ranges-expand.md)
  no longer takes cartesian product if lists are parallel.
  [`summarize()`](https://dplyr.tidyverse.org/reference/summarise.html)
  properly handles list column output without blowing out number of
  columns.

## plyranges 1.7.6

- adds method for
  [`dplyr::sample_n()`](https://dplyr.tidyverse.org/reference/sample_n.html)

## plyranges 1.7.5

- fixed issue [\#62](https://github.com/tidyomics/plyranges/issues/62)
  for Ranges construction, the
  [`as_granges()`](https://tidyomics.github.io/plyranges/reference/ranges-construct.md)
  and
  [`as_iranges()`](https://tidyomics.github.io/plyranges/reference/ranges-construct.md)
  functions now handle List columns correctly
- added in helper functions for dealing with names in Ranges. See
  `?ranges-names` for details.

## plyranges 1.7.4

- added [`slice()`](https://rdrr.io/pkg/IRanges/man/slice-methods.html)
  for Ranges, and GroupedRanges
- internals of grouping have been overhauled, but there shouldn’t be any
  user facing changes. It is now much faster to generate groupings.
- group information can be interrogated with
  [`dplyr::group_keys()`](https://dplyr.tidyverse.org/reference/group_data.html)
- a GRangesList can be obtained automatically from a
  GroupedGenomicRanges with
  [`dplyr::group_split()`](https://dplyr.tidyverse.org/reference/group_split.html)
- group indices can be generated with
  [`dplyr::group_indices()`](https://dplyr.tidyverse.org/reference/group_data.html)

## plyranges 1.7.3

- [`shift_downstream()`](https://tidyomics.github.io/plyranges/reference/ranges-shift.md)
  and
  [`shift_upstream()`](https://tidyomics.github.io/plyranges/reference/ranges-shift.md)
  now properly handle vector amounts of `shift`. Fixes issue
  [\#73](https://github.com/sa-lee/plyranges/issues/73)

## plyranges 1.7.2

- Left outer join overlap operations now work if either `x` or `y` have
  no metadata columns see
  [\#70](https://github.com/sa-lee/plyranges/issues/70)
- Left outer join overlap operations will also correctly behave in
  situations when there are no non-overlapping ranges.
- Left outer join overlaps no longer modify seqinfo (see
  here)\[<https://support.bioconductor.org/p/125623/>\]
- patch left outer join when `x` or `y` are IRanges, flesh out overlaps
  documentation.

## plyranges 1.7.1

- Reformatting `NEWS.md` so no longer softlinks to inst/NEWS

## plyranges 1.5.13

- plyranges release and devel have removed `unnest()` and replaced it
  with
  [`expand_ranges()`](https://tidyomics.github.io/plyranges/reference/ranges-expand.md)
  due to changes in the tidyr API. Please replace all uses of this
  function with
  [`expand_ranges()`](https://tidyomics.github.io/plyranges/reference/ranges-expand.md)

## plyranges 1.3.4

- fixed bind_ranges so it preserves rownames

## plyranges 1.1.5

- enable right generics to be called upon invoking plyranges functions
  without loading plyranges

## plyranges 1.1.4

- added tile/window methods
- fixed up documentation

## plyranges 1.1.3

- doc updates

## plyranges 1.1.2

- speed up of `group_by` methods
- refactor of BAM reading utilities

## plyranges 0.99.10

- refactored `set_width` out so it’s called internally by mutate
- along with `set_width` there are other internal `set_` methods
- add `_within_directed` variants for overlaps methods
- modified `overscope_ranges` to be an S3 method, should enable more
  refactoring in the future

## plyranges 0.99.9

<https://bioconductor.org/packages/devel/bioc/html/plyranges.html>

- package passed review and is now on Bioconductor devel branch!
- I’ve been pretty slack with updating the NEWS file but will be more
  diligent in the future.
