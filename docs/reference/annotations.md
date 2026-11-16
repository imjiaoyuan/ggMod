# Annotation catalogue and cache management

← [Function index](README.md) · [Shared contracts](../contracts.md)

Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## annotation_path

Resolve a genome id to a cached annotation file

Source: [R/io-annot.R](../../R/io-annot.R#L321) · R help: `?annotation_path` · [Rd source](../../man/annotation_path.Rd)

```r
annotation_path(genome, source = NULL, version = NULL, type = "gtf", install = FALSE)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `genome` | `required` | Genome id (e.g. `"hg38"`), or an existing file path — which is returned unchanged so callers can pass either without branching. |
| `source` | `NULL` | Optional catalogue filters. |
| `version` | `NULL` | Optional catalogue filters. |
| `type` | `"gtf"` | "gtf" (default) or "cytoband". |
| `install` | `FALSE` | Download the annotation when it is not cached yet. |

### Return value

The file path, or NULL when the annotation is absent and `install = FALSE`.

### Use and limits

Requires a matching cached annotation. install defaults to FALSE; TRUE explicitly permits downloading. Custom local GTF paths avoid a catalogue download.

### Example (cache)

```r
annotation_path("hg38", install = FALSE)
```

## install_annotation

Downloads the GTF (or cytoband table) into `annotation_cache_dir` and builds the tabix
index, so later runs read the cached file instead of a fresh parse. Idempotent: an
already installed annotation is kept unless `force = TRUE`.

Source: [R/io-annot.R](../../R/io-annot.R#L264) · R help: `?install_annotation` · [Rd source](../../man/install_annotation.Rd)

```r
install_annotation(
  genome,
  source = NULL,
  version = NULL,
  type = "gtf",
  force = FALSE,
  quiet = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `genome` | `required` | Genome id, e.g. `"hg38"`. See `list_annotations`. |
| `source` | `NULL` | Annotation source ("GENCODE", "Ensembl", "Ensembl Plants", "UCSC"); NULL picks the catalogue default. |
| `version` | `NULL` | Version string; NULL picks the catalogue default. |
| `type` | `"gtf"` | "gtf" (default) or "cytoband". |
| `force` | `FALSE` | Re-download even when the file is already cached. |
| `quiet` | `FALSE` | Suppress progress messages. |

### Return value

The cached file path, invisibly.

### Use and limits

Downloads and writes into the user annotation cache. Source/version filters select the catalogue entry; force permits replacement.

Direct checks in this function (literal message parts; values may be appended):

- Error: no built-in annotation for genome ' ... ' ... ; see list_annotations()
- Error: download failed for

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (network)

```r
install_annotation("hg38", type = "gtf")
```

## list_annotations

List built-in annotations and their local status

Source: [R/io-annot.R](../../R/io-annot.R#L212) · R help: `?list_annotations` · [Rd source](../../man/list_annotations.Rd)

```r
list_annotations(genome = NULL, type = "gtf", installed_only = FALSE)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `genome` | `NULL` | Restrict to one genome id (NULL = all). |
| `type` | `"gtf"` | "gtf" (default) or "cytoband". |
| `installed_only` | `FALSE` | Keep only entries already in the cache. |

### Return value

data.frame with genome, source, version, status, path, size_mb and a `default` flag
marking the preferred source per genome.

### Use and limits

Lists catalogue entries and local cache status without downloading. The catalogue can include multiple sources/versions; select the matching assembly.

### Example (synthetic)

```r
list_annotations()
```

## print_annotations

Built-in annotation catalogue (console view)

Source: [R/io-annot.R](../../R/io-annot.R#L361) · R help: `?print_annotations` · [Rd source](../../man/print_annotations.Rd)

```r
print_annotations(genome = NULL, installed_only = FALSE)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `genome` | `NULL` | Restrict to one genome id. |
| `installed_only` | `FALSE` | Show only installed annotations. |

### Return value

The `list_annotations` data.frame, invisibly.

### Use and limits

Lists catalogue entries and local cache status without downloading. The catalogue can include multiple sources/versions; select the matching assembly.

### Example (synthetic)

```r
print_annotations()
```

## remove_annotation

Remove a cached built-in annotation

Source: [R/io-annot.R](../../R/io-annot.R#L340) · R help: `?remove_annotation` · [Rd source](../../man/remove_annotation.Rd)

```r
remove_annotation(genome, source = NULL, version = NULL, type = "gtf")
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `genome` | `required` | Genome id. |
| `source` | `NULL` | Optional catalogue filters. |
| `version` | `NULL` | Optional catalogue filters. |
| `type` | `"gtf"` | "gtf" (default) or "cytoband". |

### Return value

TRUE when a file was deleted.

### Use and limits

Deletes the selected annotation from the user cache. Inspect list_annotations() before choosing genome/source/version.

### Example (destructive)

```r
remove_annotation("hg38", type = "gtf")
```
