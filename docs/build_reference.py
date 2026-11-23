#!/usr/bin/env python3
"""Generate/check offline API and module references from current R sources and Rd.

Run from the repository root after installing current ggMod:
  python3 docs/build_reference.py
  python3 docs/build_reference.py --check
Curated examples/caveats live in docs/reference-notes.json.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent
GROUPS = {
    'readers': 'Input readers, caches and region objects',
    'annotations': 'Annotation catalogue and cache management',
    'statistics': 'Aggregation and statistics',
    'enrichment': 'Region annotation, enrichment and AI',
    'locus': 'Locus figures and prepared panels',
    'browsers': 'Signal browsers and standalone tracks',
    'summaries': 'QC, interval and metagene figures',
    'layers': 'Composable ggplot layers',
    'transforms': 'Coordinate, motif and smoothing helpers',
    'themes-entrypoints': 'Themes, export and application entry points',
}
MODULES = {
 'const': 'Modification registry and S3 constructors. Initialises the shared SAM-code mapping used by R and C; region constructors define annotation input currency.',
 'io-bam-core': 'Shared indexed BAM scanning, tag normalisation, CIGAR depth and read-selection utilities. DNA/RNA readers share these helpers; coverage counts alignments rather than modification calls.',
 'io-ctbam': 'C/T conversion reader. MD/CIGAR information identifies reference cytosines and molecule strand; calls are discrete converted/retained states.',
 'io-agbam': 'A/G conversion reader for 6mA chemistry. Infers molecule orientation from conversions and applies reference adenine/partner-thymine rules.',
 'io-dna-bam': 'MM/ML DNA reader. Builds indexed queries, streams chunks, dispatches batched C parsing and filters requested modifications.',
 'io-rna-bam': 'RNA reader and shared-code renaming. Applies optional exon-union filtering; this mode assumes actual RNA input data.',
 'io-bed': 'BED/cytoband parsing, BED row packing and annotation layers. BED starts convert to 1-based genomic coordinates; the layer preserves genomic alignment.',
 'io-bigwig': 'Native bigWig reader and chromosome dictionary access. Reads one file/query at a time through the zlib C backend; rtracklayer is not required.',
 'io-gtf': 'GTF/GFF normalisation, bgzip/tabix indexing, gene/transcript grouping and display-window gene clipping. May write converted/indexed support files.',
 'io-annot': 'Built-in assembly catalogue and user-cache lifecycle. Explicit source/version/type selection distinguishes download, lookup and removal.',
 'io-modcalls': 'Per-call bgzip/tabix cache storage and random-access loading. Cache replay reconstructs call-derived layouts, not full original BAM records.',
 'io-modpos': 'Position/bin aggregation and aggregate-cache storage. n_mod/n_calls is methylation frequency; mod_fraction is a cross-mod call share.',
 'io-bedmethyl': 'Streams modkit extended bedMethyl with a per-process query cache. Aggregate valid coverage has different evidence and filtering semantics from per-read calls.',
 'io-extract': 'Streams modkit per-read extract into reads/meth locus lists and caches broad queries. Winning-state probabilities provide bounded competing-state evidence.',
 'io-parse': 'Region and expression-table parsing plus batched text parser wrappers. Coordinate parsing is shared by plots and entry points.',
 'io-vcf': 'Indexed VCF loading, variant type/shape/palette normalisation and read/variant overlap helpers. Variant/HP labels are displayed; phasing is not inferred.',
 'io-dmr': 'Modkit region/single-site/segment result import. Normalises counts/effects while preserving source distinctions and score-ranking semantics.',
 'mod-motif': 'IUPAC expansion, named motif resolution and indexed-reference context checks. Expansion is bounded to prevent combinatorial growth.',
 'mod-threshold': 'Automatic threshold estimation from call-probability distributions and low-level mixture-model support. Estimated thresholds depend on input distribution.',
 'mod-classify': 'Modified/canonical/ambiguous classification, read-level filtering and chemistry-aware call processing before downstream summaries.',
 'proc-phasing': 'Scans pre-existing HP/PS tags and forms haplotype/phase-set sample groups. Missing/untagged reads follow explicit keep/drop rules.',
 'proc-pipeline': 'Deprecated whole-BAM extraction wrapper. Explicit reader/cache calls are preferred so region limits and aggregate-fraction handling remain visible.',
 'calc-segmeth': 'Batched interval aggregation, BED interval merging for scanning, optional GMM bimodality and two-sample Fisher tests. Separates call-position and read-overlap counts.',
 'calc-stats': 'KS comparison, per-read modification summaries and k-site methylation-pattern entropy. Statistical units and missing/low-coverage values matter.',
 'calc-wgmeth': 'Whole-genome/selected-alignment aggregation into headered seven-column BED-style or four-column DSS summaries. Output coordinate conventions differ by format.',
 'calc-annotate': 'Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence.',
 'calc-enrich': 'Gene assignment and native feature enrichment, optional GO/KEGG/GREAT wrappers and one-shot enrichment figures. Target/background choice belongs to the caller.',
 'calc-interpret': 'AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation. Remote calls are explicit and optional.',
 'calc-recommend': 'Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation. AI receives inventory metadata.',
 'xfm-modspace': 'Genomic-site ranks, inverse lookup, display-tick thinning and the rank-to-drawn-frame map. Tick density is separate from data aggregation.',
 'xfm-smooth': 'Normalised kernels, convolution, sliding methylation windows, numeric masking and automatic site-count window sizing.',
 'pl-locus': 'Locus input orchestration, read layout, band allocation and panel layer builders. Maintains the shared genomic/mod-space bridge and DNA/RNA defaults.',
 'pl-metagene': 'Gene-body mean profiles with fixed-bp flanks and strand-aware orientation, distinct from relative positions along reads.',
 'pl-metagene-heatmap': 'Per-gene binned matrices, optional clustering and mean-profile/heatmap composition. max_rows bounds quadratic clustering cost.',
 'pl-bigwig': 'Multi-track signal browser and multi-window grids with genes, BED/link/motif tracks, side heatmaps and cytoband ideograms.',
 'pl-bed': 'Standalone linear BED-track figure using the shared reader, label ordering and interval packing.',
 'pl-circular': 'Per-read and signal-ring circular figures, directional signal scaling, gene/BED rings and free-space label placement.',
 'pl-composite': 'TE-family consensus-position modification profiles using interval, reference and consensus inputs that are not in the curated local dataset.',
 'pl-enrich': 'Native enrichment dot/bar/lollipop and term-gene figures. Normalises supported result tables without manufacturing missing gene membership or p-values.',
 'pl-haplotype': 'Compares two already constructed haplotype/sample interval tables for allele-specific methylation visualisation.',
 'pl-heatmap': 'Interval-by-sample methylation heatmaps with coverage filters and optional row/column clustering.',
 'pl-link': 'Standalone paired-anchor arcs with normalised apex height, per-file order and optional numeric colour gradients.',
 'pl-motif': 'Standalone linear directional motif glyphs or rectangles, with strand splitting and per-file labels.',
 'pl-qc': 'Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition. Count units differ among views.',
 'pl-scatter': 'Two-sample interval-fraction scatter with optional DMR highlighting and density/trend overlays.',
 'pl-dmr': 'Source-aware DMR volcano and annotation-category bar figures. Effect scales and significance availability follow imported result semantics.',
 'pl-scoredist': 'BAM-derived probability density and threshold reference lines. n_sample is currently forwarded as a read cap.',
 'pl-segplot': 'Interval methylation strip/violin/ridge/combined views, category labels and coverage filtering.',
 'pl-themes': 'Standalone theme family and wrapper defaults. High-level plot functions can apply additional framing and layout rules.',
 'pl-track-coverage': 'Low-level coverage/frequency layers and binned data preparation. freq is calls per distinct read; meth_frac uses call classification.',
 'pl-track-gene': 'Genome-browser gene-model layers, CDS/UTR geometry, intron arrows, labels and transcript expansion/clipping.',
 'pl-track-read': 'Read packing, call-mark layers and call-derived per-read preparation. Layout rows are display coordinates, not additional biological measurements.',
 'pl-track-smooth': 'Low-level link, probability and smoothed-line/heatmap layers. These draw prepared values; they do not run a full analysis pipeline.',
 'pl-raster': 'Optional read-layer rasterisation and device-aware plot state. Rasterisation affects file representation, not analysis counts.',
 'pl-multiomics': 'Composes matched-build signal and locus blocks with one frame/axis/highlight layout. Owns shared parameters; block lists carry per-plot settings.',
 'RcppExports': 'Handwritten native .Call bridge despite the historical filename. These are R C API wrappers, with no Rcpp dependency.',
 'cli': 'Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher. Only advertised modes/flags are CLI operations.',
 'mcp-protocol': 'JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle.',
 'mcp-validate': 'JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy.',
 'mcp-registry': 'Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders.',
 'mcp-artifacts': 'Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations.',
 'mcp-tools': 'Schema-limited adapters from MCP requests to installed R APIs. Tool properties define a supported subset of each underlying function.',
 'mcp-discovery': 'Bounded file inventory and exact gene-to-region resolution. Discovery reads metadata/headers, skips hidden entries and directory symlinks, and does not fetch sequence bodies.',
 'mcp-api': 'Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help.',
 'mcp-jobs': 'Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling.',
}
NATIVE = {
 'aggregate': 'Hash-based grouped call/read/count summaries and interval assignment',
 'assign': 'Region-to-gene/feature interval assignment and category operations',
 'bed': 'BED row parsing and interval metadata conversion',
 'bedmethyl': 'Streaming extended bedMethyl parsing and aggregate counts',
 'bigwig': 'Binary bigWig dictionary, zoom/block decode and zlib decompression',
 'cigar': 'CIGAR reference mapping, aligned spans and exact CIGAR-aware depth',
 'ctparse': 'C/T and A/G conversion-state extraction from aligned sequence/MD',
 'delta': 'MM delta decoding and modification read positions',
 'extract': 'Streaming modkit extract parsing and winner/negative-call handling',
 'gmm': 'One-dimensional Gaussian mixture fitting for interval bimodality',
 'gtf': 'Batched GTF parsing, exon merging and transcript grouping',
 'init': 'Explicit registered .Call symbol/arity table and DLL initialisation',
 'modparse': 'MM/ML decoding, registry mapping and batched locus/segment processing',
 'motif': 'Motif matching and indexed-position context helpers',
 'pack': 'Read/annotation interval packing and per-read display preparation',
 'profile': 'Binned read/call frequencies and strand-aware gene-body profiles',
 'smooth': 'Window kernels, convolution and sliding call summaries',
 'stats': 'Fisher/KS, read summaries and methylation-pattern entropy',
 'transform': 'Classification, coordinate ranks and call filtering/transforms',
 'tsvparse': 'Batched cached-call/cached-position TSV decoding',
 'vcf': 'Variant table parsing and allele/read comparison helpers',
}


def seq(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def plain(value):
    text = '\n\n'.join(seq(value)).strip()
    text = re.sub('‘([^’]+)’', r'`\1`', text)
    return text


def cell(text):
    return ' '.join(plain(text).split()).replace('|', '\\|')


def group(name, file):
    stem = Path(file).stem
    if name in ['save_plot', 'ggMod_cli', 'run_webui', 'run_mcp_server'] or stem == 'pl-themes':
        return 'themes-entrypoints'
    if stem == 'io-annot':
        return 'annotations'
    if stem.startswith('io-') or stem == 'const':
        return 'readers'
    if stem in ['calc-segmeth', 'calc-stats', 'calc-wgmeth']:
        return 'statistics'
    if stem.startswith('calc-'):
        return 'enrichment'
    if name.startswith('layer_') or stem.startswith('pl-track-'):
        return 'layers'
    if stem == 'pl-locus':
        return 'locus'
    if stem in ['pl-bigwig', 'pl-circular', 'pl-bed', 'pl-link', 'pl-motif', 'pl-multiomics']:
        return 'browsers'
    if stem.startswith('pl-'):
        return 'summaries'
    return 'transforms'


def signature(f, wrap=True):
    args = []
    for name, default in (f['defaults'] or {}).items():
        args.append(name + (' = ' + default if default else ''))
    one = f['name'] + '(' + ', '.join(args) + ')'
    if len(one) <= 98 or not wrap:
        return one
    return f['name'] + '(\n  ' + ',\n  '.join(args) + '\n)'


def source(f):
    return f'[{f["file"]}](../../{f["file"]}#L{f["line"]})'


def render(data, notes):
    functions = data['functions']
    public = sorted(data['exports'])
    assert set(public) == set(notes), 'Every public function needs curated notes and an example'
    assert set(Path(p).stem for p in data['modules']) == set(MODULES), 'Module roles need updating'
    routes = {n: group(n, functions[n]['file']) for n in public}
    pages = {}
    total_params = 0
    for key, title in GROUPS.items():
        names = [n for n in public if routes[n] == key]
        parts = [f'# {title}', '', '← [Function index](README.md) · [Shared contracts](../contracts.md)', '',
                 'Generated from source signatures and R help, with curated examples/caveats.',
                 'Run examples from the repository root after `source("docs/reference-data.R")`.',
                 'That setup reads a bounded local BAM window, creates interval/cache inputs under',
                 '`output/docs/reference/`, and defines the variables used below.',
                 'Example labels describe prerequisites, not a claim that optional services were tested.', '']
        for name in names:
            f = functions[name]
            rd = f['rd']
            sections = rd['sections']
            entry = notes[name]
            assert rd, f'Missing Rd page for {name}'
            desc = plain(sections.get('description') or sections.get('title'))
            parts += [f'## {name}', '', desc, '',
                      f'Source: {source(f)} · R help: `?{name}` · [Rd source](../../{rd["path"]})', '',
                      '```r', signature(f), '```', '',
                      '### Parameters', '', '| Parameter | Default | Meaning |', '|---|---|---|']
            defaults = f['defaults'] or {}
            if not defaults:
                parts += ['| (none) | — | This function has no formal arguments. |']
            for param, default in defaults.items():
                meaning = rd['arguments'].get(param)
                assert meaning and meaning.strip(), f'Undocumented parameter: {name}.{param}'
                total_params += 1
                val = default or ('forwarded arguments' if param == '...' else 'required')
                parts += [f'| `{param}` | `{cell(val)}` | {cell(meaning)} |']
            result = plain(sections.get('value'))
            assert result, f'Missing return contract: {name}'
            parts += ['', '### Return value', '', result, '', '### Use and limits', '', entry['notes'], '']
            details = plain(sections.get('details'))
            if details and details != desc:
                parts += ['Additional R help details:', '', details, '']
            extra = plain(sections.get('section'))
            if extra:
                parts += ['### Additional behavior', '', extra, '']
            errors = seq(f.get('error_literals'))
            warnings = seq(f.get('warning_literals'))
            if errors or warnings:
                parts += ['Direct checks in this function (literal message parts; values may be appended):', '']
                for label, messages in [('Error', errors), ('Warning', warnings)]:
                    for msg in messages:
                        parts += [f'- {label}: {cell(msg)}']
                parts += ['', 'Checks performed by called readers/helpers may produce additional diagnostics.', '']
            parts += [f'### Example ({entry["kind"]})', '', '```r', entry['example'], '```', '']
        pages[f'docs/reference/{key}.md'] = '\n'.join(parts)
    parts = ['# Function reference', '', '← [Documentation index](../README.md)', '',
             f'This index covers all **{len(public)} exported functions**. Each card has the full',
             'source signature, one row per formal parameter, return contract, usage limits',
             'and a curated example. Read [shared data/result contracts](../contracts.md) first.', '',
             'Examples use `source("docs/reference-data.R")` from the repository root.',
             '`local` uses curated data; `synthetic` demonstrates a small artificial input;',
             '`external` needs user data; `optional`/`network` need dependencies/services;',
             '`interactive` starts an application; `cache` needs installed annotation;',
             '`destructive` removes cached files; `deprecated` shows a retained legacy API.',
             'The latter examples are templates and are not run by the local example driver.', '',
             '| Function | Purpose | Module | Example prerequisites |', '|---|---|---|---|']
    for name in public:
        f = functions[name]
        parts += [f'| [{name}]({routes[name]}.md#{name.lower()}) | {cell(f["rd"]["sections"]["title"])} | `{Path(f["file"]).name}` | {notes[name]["kind"]} |']
    parts += ['', '## Maintenance', '',
              'Edit R roxygen comments for parameter/return descriptions and',
              '`docs/reference-notes.json` for curated examples/caveats. Regenerate R help,',
              'install the current package, then run:', '', '```sh',
              'python3 docs/build_reference.py', 'python3 docs/build_reference.py --check', '```', '',
              'The generator checks public-function/parameter/return coverage and inventories',
              'all top-level named R functions plus registered C calls. It does not prove',
              'semantic completeness or exercise external services. Runtime example results',
              'are produced separately by `Rscript docs/run_reference_examples.R`.', '',
              '[Module and internal-symbol inventory](modules.md) · [Native backend](native.md) · [CLI specification](cli.md)', '']
    pages['docs/reference/README.md'] = '\n'.join(parts)
    parts = ['# Source modules and internal functions', '',
             '← [Function index](README.md) · [Architecture and entry points](../feature-matrix.md)', '',
             f'The package has {len(data["modules"])} R source modules and {len(functions)} top-level named',
             f'function definitions ({len(public)} exported, {len(functions)-len(public)} internal).',
             'Anonymous/nested callbacks are implementation details, not additional public APIs.',
             'The following inventory records module responsibility, static package call',
             'dependencies, exported interfaces and every internal signature. Internal names',
             'are not a stable user API. Follow source links for implementation and callers;',
             'a dependency shown here is a syntactic call, not necessarily an executed path.', '',
             '## Data flow', '', '```text',
             'BAM / conversion / text readers -> call tables -> caches / statistics / figures',
             'BED + GTF -> region annotation -> gene assignment / enrichment -> optional AI',
             'bigWig + annotations -> signal browsers / circos / integrated composition',
             'CLI / WebUI / MCP -> selected installed R APIs -> native .Call hot paths',
             '```', '']
    for file, members in data['modules'].items():
        names = seq(members)
        deps = sorted({functions[c]['file'] for n in names for c in seq(functions[n]['calls'])
                       if c in functions and functions[c]['file'] != file})
        parts += [f'## {Path(file).name}', '', MODULES[Path(file).stem], '',
                  f'Source: [{file}](../../{file})', '']
        pubs = [n for n in names if n in public]
        if pubs:
            parts += ['Public API: ' + ', '.join(f'[{n}]({routes[n]}.md#{n.lower()})' for n in pubs) + '.', '']
        else:
            parts += ['This module has no exported functions; it supports the interfaces above.', '']
        if deps:
            parts += ['Direct package-call dependencies: ' + ', '.join(f'`{Path(d).name}`' for d in deps) + '.', '']
        internals = [n for n in names if n not in public]
        if internals:
            parts += ['| Internal function | Signature | Purpose / documented result |', '|---|---|---|']
        for name in internals:
            f = functions[name];rd = f.get('rd')
            summary = plain(rd['sections'].get('description')) if rd else ''
            if not summary:
                summary = 'Native-call adapter' if f['native'] else MODULES[Path(file).stem].split('.')[0]
            parts += [f'| [{name}](../../{file}#L{f["line"]}) | `{cell(signature(f, False))}` | {cell(summary)} |']
        parts += ['']
    pages['docs/reference/modules.md'] = '\n'.join(parts)
    # The registration table is the authoritative C-call boundary.
    init = (ROOT / 'src/init.c').read_text()
    registered = re.findall(r'\{"([^"]+)",\s*\(DL_FUNC\)\s*&?(\w+),\s*(\d+)\}', init)
    assert registered, 'Unable to parse native registration table'
    cdefs = {}
    for p in sorted((ROOT / 'src').glob('*.c')):
        for m in re.finditer(r'\bSEXP\s+(\w+)\s*\([^;{}]*\)\s*\{', p.read_text()):
            cdefs[m[1]] = p.relative_to(ROOT).as_posix()
    parts = ['# Native backend reference', '', '← [Function index](README.md) · [R modules](modules.md)', '',
             'The backend uses the native R C API and zlib. `RcppExports.R` is a historical',
             'bridge filename; the package does not use Rcpp. C functions are registered',
             f'explicitly in `src/init.c` ({len(registered)} registered calls in this checkout).',
             'These entries are implementation interfaces; user code should use R wrappers.', '',
             '| C module | Responsibility |', '|---|---|']
    for p in sorted((ROOT / 'src').glob('*.c')):
        assert p.stem in NATIVE, f'Missing C module role: {p.name}'
        parts += [f'| [{p.name}](../../src/{p.name}) | {NATIVE[p.stem]} |']
    parts += ['', 'Headers: `utils.h` supplies shared allocation/collection utilities,',
              '`cigar_shared.h` supplies CIGAR logic, and `bigwig.h` declares the binary reader.', '',
              '## Registered calls', '', '| Registered symbol | Arguments | Implementation | R adapters |', '|---|---|---|---|']
    for symbol, impl, arity in registered:
        adapters = [n for n, f in functions.items() if any(symbol in call for call in seq(f['native']))]
        target = cdefs.get(impl)
        assert target, f'No C implementation: {impl}'
        parts += [f'| `{symbol}` | {arity} | [{target}](../../{target}) | ' + ', '.join(f'`{n}`' for n in adapters) + ' |']
    parts += ['', '## Change contracts', '',
              'Allocate/protect all R objects correctly; use Rf_error() for fatal validation.',
              'Batch work across reads/intervals in one .Call rather than dispatching per site.',
              'A new C entry requires implementation, registration/arity and an R wrapper.',
              'After C changes, clean generated objects and reinstall; source loading alone',
              'is not proof that the installed shared library contains the edit.', '']
    pages['docs/reference/native.md'] = '\n'.join(parts)
    parts = ['# Complete CLI flag specification', '',
             '← [CLI usage guide](../cli-reference.md) · [Function index](README.md)', '',
             'Generated from the installed mode specifications after checking source API signatures.',
             'Defaults below are the effective destination defaults of parse_flag_args(),',
             'including paired positive/negative flags and shared specification groups.',
             'NULL can mean an assay-dependent choice made later by the plotting function.',
             'Mode-level required inputs and mutual exclusions are described in the usage guide;',
             'a listed flag does not bypass those checks.', '']
    all_flags = set()
    def value_text(value):
        if value is None:
            return 'NULL'
        if isinstance(value, bool):
            return 'TRUE' if value else 'FALSE'
        if isinstance(value, dict):
            return value_text(next(iter(value.values()))) if len(value) == 1 else json.dumps(value)
        if isinstance(value, list):
            return 'c(' + ', '.join(value_text(v) for v in value) + ')'
        return json.dumps(value, ensure_ascii=False)
    for mode, specs in data['cli'].items():
        parts += [f'## {mode}', '', '| Flag / alias | R destination | Type | Effective default | Validation | Meaning |',
                  '|---|---|---|---|---|---|']
        for spec in specs:
            flags = seq(spec['flags'])
            all_flags.update(flags)
            flag_text = ' / '.join('`' + f + '`' for f in flags)
            default = value_text(spec['effective_default'])
            validation = value_text(spec.get('validate'))
            parts += [f'| {flag_text} | `{spec["dest"]}` | `{spec["type"]}` | `{cell(default)}` | `{cell(validation)}` | {cell(spec["help"])} |']
        parts += ['']
    pages['docs/reference/cli.md'] = '\n'.join(parts)
    for line in (ROOT / 'docs/cli-reference.md').read_text().splitlines():
        if not line.startswith('|'):
            continue
        for flag in re.findall(r'`(--[A-Za-z0-9-]+)`', line):
            assert flag in all_flags, f'Unsupported flag in curated CLI table: {flag}'

    pages['docs/reference/coverage.json'] = json.dumps({
        'public_functions': public, 'formal_parameter_rows': total_params,
        'r_modules': sorted(data['modules']), 'named_r_functions': sorted(functions),
        'registered_c_calls': [s for s, impl, arity in registered],
        'cli_modes': sorted(data['cli']), 'cli_flag_names': sorted(all_flags),
        'example_prerequisites': {n: notes[n]['kind'] for n in public},
        'scope': 'Static reference coverage; runtime/external validation is separate.'
    }, indent=2) + '\n'
    return pages


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    options = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='ggmod-reference-') as temp:
        inventory = Path(temp) / 'inventory.json'
        subprocess.run(['Rscript', 'docs/reference_inventory.R', str(inventory)],
                       cwd=ROOT, check=True)
        data = json.loads(inventory.read_text())
    notes = json.loads((ROOT / 'docs/reference-notes.json').read_text())
    pages = render(data, notes)
    stale = []
    for path, text in pages.items():
        p = ROOT / path
        if not p.exists() or p.read_text() != text:
            if options.check:
                stale.append(path)
            else:
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(text)
    if stale:
        raise SystemExit('Stale generated reference files:\n' + '\n'.join(stale))
    print(f'{len(pages)} reference files {"checked" if options.check else "generated"}; '
          f'{len(data["exports"])} public functions, {len(data["modules"])} R modules')


if __name__ == '__main__':
    main()
