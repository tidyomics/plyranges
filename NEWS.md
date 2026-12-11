# plyranges 1.35.2

* `select()` gives clearer errors (#99). A column that does not exist
  gives tidyselect's message, which names that column. A core range column,
  such as `start` or `strand`, gives a message that names only that column
  and suggests `.drop_ranges = TRUE`. Before, all of these errors listed
  every core column. plyranges now needs tidyselect 1.2.0 or later.
* `select()` on grouped ranges works again. Before, it stopped with an
  error for every column.
* grouped `group_by()`, `filter()` and `summarise()` are faster, most of
  all with many groups. They number the groups by hashing and share one
  row partition of the groups.
* grouped `mutate()` evaluates expressions that call only pure base
  functions, such as `mean()` and arithmetic, without dplyr's data mask.
  Other expressions still go through dplyr. plyranges now imports vctrs
  and needs dplyr 1.1.0 or later.
* grouped `slice()`, `slice_head()`, `slice_tail()`, `slice_min()` and
  `slice_max()` are faster. Their time now grows linearly with the number
  of groups. Before, grouped `slice()` took time quadratic in it.
* `slice_head()`, `slice_tail()`, `slice_min()`, `slice_max()` and
  `slice_sample()` now cut an `n` larger than the ranges, or than a group,
  to that size, as dplyr does. Before, they stopped with an error.
  `slice_sample(replace = TRUE)` still draws `n` ranges.
* `mutate()` of a grouping column now updates the groups after the call,
  as in dplyr. Before, `group_keys()` and `summarise()` used the old groups.
  This also applies to an indirect change: ranges grouped by `end` get new
  groups after `mutate(width = ...)`.
* `group_by()` on a double or complex column with `NA` or `NaN` now gives
  these rows groups of their own, as dplyr does. Before, they had no group:
  `filter()` and `slice()` dropped them, and `summarise()` gave wrong counts.
* `join_overlap_left()` and its variants now accept `List` and
  `XStringSet` metadata columns on the right, for example `CharacterList`,
  `DNAStringSet`, `GRangesList` and `SplitDataFrameList`. Ranges without an
  overlap get an empty element in these columns. Before, the join stopped
  with "subscript contains NAs" (#91).
* `join_overlap_left()` and its variants now accept nested `DataFrame` and
  `data.frame` metadata columns on the right. Ranges without an overlap get
  a row of `NA` values in these columns.
* If all ranges overlap, `join_overlap_left()` now keeps the levels of
  factor `Rle` columns on the right. If a column cannot hold missing values,
  the error message now names the column.
* If a metadata column named `distance` exists on only one side,
  `join_overlap_left(distance = TRUE)` now stops with an error. Before, it
  overwrote that column or stopped with an unclear error. If both sides
  have one, the suffixes rename them as usual.
* `join_overlap_left(distance = TRUE)` on `IRanges` now adds the distance
  column. Before, it ignored the argument.
* `mutate()` now keeps a base list value as one list column. Before, it
  split the list into several columns or recycled its first element (#91).
* If some ranges have no overlap, `join_overlap_left(distance = TRUE)` and
  `join_overlap_left_directed(distance = TRUE)` now keep the types of the
  right metadata columns. Before, the columns of these ranges were out of
  order, and values changed type, for example from integer to character.


* `group_split()` now takes `.keep`, as the dplyr generic does. The old
  `keep` argument still works but gives a deprecation warning. This removes
  the S3 generic/method warning in `R CMD check` (#104).
* `group_data()` now works on ungrouped ranges. It returns one group that
  holds every range, as dplyr does. Before, the method was not registered.
* `join_mcols_inner()` and `join_mcols_left()` now pass `...` to
  `S4Vectors::merge()`, as documented. Before, any extra argument failed
  with "unused argument".
* The validity check of anchored ranges now rejects an anchor with more
  than one value. Before, this check had no effect.
* removed the unregistered `sample_n()` method, which dplyr never reached.
  Use `slice_sample()` instead. Also removed unused internal code and
  unused imports.

# plyranges 1.35.1

* [Chen-Yang Su](https://github.com/chenyangsu) fixed `slice_sample()`,
  `slice_min()` and `slice_max()` (#133): `weight_by` and `order_by` are now
  evaluated against the ranges, so they accept core columns such as `width`
  or `start` and expressions such as `width * gc`, as well as `Rle` metadata
  columns. This applies to grouped ranges too.
* fixed the *fluentGenomics* workflow link in the README (#132)

# plyranges 1.34.0

* added `tile_ranges_directed()` and `slide_ranges_directed()`, strand-aware
  versions of `tile_ranges()` and `slide_ranges()` (#112, #127). For `GRanges`
  only, they order tiles/windows on negative strand ranges from right to
  left, matching the direction of transcription, e.g.
  `tile_ranges_directed(gr, width = 2)`
* [Stevie Pederson](https://github.com/smped) fixed `mutate()` so that
  column names are kept exactly as given when new columns are added (#126)
* added tests for non-standard evaluation with metadata columns that share
  a name with a function (e.g. `gc`), after upstream changes in S4Vectors
* added a note to the README and the introduction vignette about
  `between()`, `n()` and `n_distinct()`, which behave differently from the
  `dplyr` versions, and how to call the `dplyr` versions explicitly

# plyranges 1.32.0 

* added new functionality for `slice_*`, as in dplyr,
  including head, tail, max, min and sample.
  These include the dplyr arguments such as `n`,
  `prop`, and `weight_by` (for sampling).
* added `join_mcols_left(x,y)` for GRanges `x` and
  tabular `y`
* added `distance=TRUE` option for `join_overlap_*`

# plyranges 1.31.5

* added `distance=TRUE` option for `join_overlap_*`
* added `join_mcols_left(x,y)` for GRanges `x` and
  tabular `y`

# plyranges 1.27.6

* added `pull()` method for Ranges objects that extracts a single column as a vector
* moved `dplyr` to Depends and removing tidyverse reexports 

# plyranges 1.9.3

* minor spelling and layout fixes to vignette, 
* [@PeteHaitch](https://github.com/PeteHaitch) corrected table layout in vignette

# plyranges 1.9.2

* minor documentation fixes

# plyranges 1.9.1

* [Spencer Nystrom](https://github.com/snystrom) has made several significant 
contributions to the `join_nearest` family of functions:
    
    1. `join_nearest_(x, y, ..., distance =  TRUE)` family of functions 
    now takes a new argument, `distance`, which allows the user to add a 
    column for the distance of the nearest range `y` to that in `x`.
    2. `add_nearest_distance_(x, y, ...)` family of functions, which will add 
    a new metadata column to the `x` ranges object which contains the distance to 
    its nearest neighbor in `y`. If there are no nearest neighbors, the new
    column will be given a missing value.

# plyranges 1.7.16

* refactoring of select internals, improved speed when casting a GRanges -> 
DataFrame

# plyranges 1.7.15

* further fixes to reduce/disjoin internals

# plyranges 1.7.14

* fixes reduce/disjoin internals cleans up disjoin cases when
an expansion occurs

# plyranges 1.7.13

* set tidyselect version to be v 1.0
* set coverage method for delegating ranges
* fix docs for bam reading

# plyranges 1.7.11

* move from `tidyselect::vars_select()` to `tidyselect::eval_select()`

# plyranges 1.7.7

* update handling of list columns, `expand_ranges()` no longer takes
cartesian product if lists are parallel. `summarize()` properly handles list
column output without blowing out number of columns. 

# plyranges 1.7.6 

* adds method for `dplyr::sample_n()`

# plyranges 1.7.5

* fixed issue #62 for Ranges construction, the `as_granges()` and `as_iranges()`
functions now handle List columns  correctly
* added in helper functions for dealing with names in Ranges. 
See `?ranges-names` for details.

# plyranges 1.7.4

* added `slice()` for Ranges, and GroupedRanges
* internals of grouping have been overhauled, but there
shouldn't be any user facing changes. It is now much faster
to generate groupings. 
* group information can be interrogated with `dplyr::group_keys()`
* a GRangesList can be obtained automatically from a GroupedGenomicRanges with `dplyr::group_split()`
* group indices can be generated with `dplyr::group_indices()`

# plyranges 1.7.3

* `shift_downstream()` and `shift_upstream()` now properly
handle vector amounts of `shift`. Fixes issue [#73](https://github.com/sa-lee/plyranges/issues/73)

# plyranges 1.7.2

* Left outer join overlap operations now work if either `x` or `y` have
no metadata columns see [#70](https://github.com/sa-lee/plyranges/issues/70) 
* Left outer join overlap operations will also correctly
behave in situations when there are no non-overlapping ranges.
* Left outer join overlaps no longer modify seqinfo (see here)[https://support.bioconductor.org/p/125623/]
* patch left outer join when `x` or `y` are IRanges, flesh out overlaps documentation.

# plyranges 1.7.1

* Reformatting `NEWS.md` so no longer softlinks to inst/NEWS

# plyranges 1.5.13  

* plyranges release and devel have removed `unnest()` and replaced it
with `expand_ranges()` due to changes in the tidyr API. Please replace
all uses of this function with `expand_ranges()`

# plyranges 1.3.4 

* fixed bind_ranges so it preserves rownames

# plyranges 1.1.5 

* enable right generics to be called upon invoking plyranges functions
without loading plyranges

# plyranges 1.1.4 

* added tile/window methods
* fixed up documentation

# plyranges 1.1.3 

* doc updates

# plyranges 1.1.2 

* speed up of `group_by` methods
* refactor of BAM reading utilities

# plyranges 0.99.10 

* refactored `set_width` out so it's called internally by mutate
* along with `set_width` there are other internal `set_` methods
* add `_within_directed` variants for overlaps methods
* modified `overscope_ranges` to be an S3 method, should enable more refactoring in the future

# plyranges 0.99.9

https://bioconductor.org/packages/devel/bioc/html/plyranges.html

- package passed review and is now on Bioconductor devel branch!
- I've been pretty slack with updating the NEWS file but will be more
diligent in the future.
