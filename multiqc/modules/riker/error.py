"""Parse riker `error` outputs (error-mismatch.txt, error-indel.txt, error-overlap.txt).

Each file has one row per (stratifier, covariate) combination, e.g. error rate by base
quality ('bq') or by read cycle. The row where both are 'all' holds the overall metrics for
the sample, and is the one reported in General Stats. When the `read_num,cycle` or `cycle`
stratifier is present, the mismatch rate is also plotted by cycle, and the first cycle is
compared against a baseline at cycles 11 to 20.

"""

import logging
from collections import defaultdict
from collections.abc import Callable

from multiqc.plots import bargraph, linegraph
from multiqc.plots.bargraph import BarPlotConfig

from .util import read_tsv, to_float, to_int

log = logging.getLogger(__name__)

# Cycles pooled as the baseline for cycle 1, past the noisy early cycles and any inline UMI.
_BASELINE_CYCLES = range(11, 21)


def parse_reports(module):
    parsed_samples = set()
    parsed_samples |= _parse_mismatch(module)
    parsed_samples |= _parse_indel(module)
    parsed_samples |= _parse_overlap(module)
    return parsed_samples


def _is_overall_row(row) -> bool:
    """The `all / all` row holds the overall (unstratified) metrics for a sample."""
    return row.get("stratifier") == "all" and row.get("covariate") == "all"


def _cycle_key(row) -> tuple[str | None, int] | None:
    """Return `(read, cycle)` for a `read_num,cycle` or `cycle` row, with read `None` for the latter."""
    stratifier = row.get("stratifier")
    covariate = row.get("covariate", "")
    try:
        if stratifier == "read_num,cycle":
            read, _, cycle = covariate.partition(",")
            return read, to_int(cycle)
        if stratifier == "cycle":
            return None, to_int(covariate)
    except ValueError:
        return None
    return None


def _read_overall_rows(
    module,
    search_key: str,
    section: str,
    columns: dict[str, tuple[str, Callable]],
) -> dict[str, dict[str, float | int | None]]:
    """
    Collect the overall (`all / all`) row for each sample from one kind of error file.

    `columns` maps the key stored in MultiQC to (riker column name, parser). The stored key
    can differ from riker's column name: the mismatch and indel files both have a `q_score`
    column, and they share the General Stats namespace, so the indel one is renamed.
    """
    data_by_sample: dict[str, dict[str, float | int | None]] = {}

    for f in module.find_log_files(search_key, filehandles=True):
        for row in read_tsv(f["f"], source=f["fn"]):
            sample = row.get("sample")
            # skip the stratified rows, only the overall row is used for the summary.
            if not sample or not _is_overall_row(row):
                continue
            s_name = module.clean_s_name(sample, f)
            try:
                data_by_sample[s_name] = {key: parse(row[col]) for key, (col, parse) in columns.items()}
            except (KeyError, TypeError, ValueError) as e:
                log.warning(f"riker: skipping row in {f['fn']} for sample {sample}: {e}")
                continue
            module.add_data_source(f, s_name, section=section)

    return module.ignore_samples(data_by_sample)


def _read_cycle_counts(module) -> dict[str, dict[str | None, dict[int, tuple[int, int]]]]:
    """Collect `(total_bases, error_bases)` by read and cycle for each sample of the mismatch files."""
    counts_by_sample: dict[str, dict[str | None, dict[int, tuple[int, int]]]] = {}

    for f in module.find_log_files("riker/error_mismatch", filehandles=True):
        counts_in_file: dict[str, dict[str | None, dict[int, tuple[int, int]]]] = defaultdict(lambda: defaultdict(dict))
        for row in read_tsv(f["f"], source=f["fn"]):
            sample = row.get("sample")
            key = _cycle_key(row) if sample else None
            if key is None:
                continue
            try:
                counts_in_file[sample][key[0]][key[1]] = (to_int(row["total_bases"]), to_int(row["error_bases"]))
            except (KeyError, TypeError, ValueError) as e:
                log.warning(f"riker: skipping row in {f['fn']} for sample {sample}: {e}")

        for sample, by_read in counts_in_file.items():
            s_name = module.clean_s_name(sample, f)
            # Prefer read 1 / read 2 rows over the pooled `cycle` rows when riker wrote both.
            reads = {r: c for r, c in by_read.items() if r is not None} or dict(by_read)
            counts_by_sample[s_name] = reads

    return counts_by_sample


def _pct(x):
    """riker reports error rates as fractions; MultiQC shows them as percentages."""
    return x * 100 if x is not None else None


def _parse_mismatch(module) -> set:
    data_by_sample = _read_overall_rows(
        module,
        "riker/error_mismatch",
        section="error_mismatch",
        columns={
            "total_bases": ("total_bases", to_int),
            "error_bases": ("error_bases", to_int),
            "frac_error": ("frac_error", to_float),
            "q_score": ("q_score", to_float),
        },
    )
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    counts_by_sample = _read_cycle_counts(module)
    for s_name, data in data_by_sample.items():
        data.update(_first_cycle_summary(counts_by_sample.get(s_name, {})))

    headers = {
        "frac_error": {
            "title": "Mismatch rate",
            "description": "Percentage of aligned bases that mismatch the reference (riker error)",
            "min": 0,
            "suffix": "%",
            "modify": _pct,
            "format": "{:,.3f}",
            "scale": "OrRd",
        },
        "q_score": {
            "title": "Mismatch Q",
            "description": "Mismatch error rate as a Phred-scaled quality score (higher is better)",
            "min": 0,
            "format": "{:,.1f}",
            "scale": "RdYlGn",
            # same information as the mismatch rate, so it is hidden by default.
            "hidden": True,
        },
        "cycle1_frac_error": {
            "title": "Cycle 1 mismatch",
            "description": "Percentage of bases at the first cycle of each read that mismatch the reference",
            "min": 0,
            "suffix": "%",
            "modify": _pct,
            "format": "{:,.3f}",
            "scale": "OrRd",
            "hidden": True,
        },
        "cycle1_fold": {
            "title": "Cycle 1 fold",
            "description": "Mismatch rate at cycle 1 divided by the pooled mismatch rate at cycles 11 to 20",
            "min": 0,
            "suffix": "x",
            "format": "{:,.2f}",
            "scale": "OrRd",
            "hidden": True,
        },
    }
    module.general_stats_addcols(data_by_sample, headers, namespace="error")
    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_mismatch")
    _add_by_cycle_section(module, {s: counts_by_sample[s] for s in data_by_sample if s in counts_by_sample})
    return set(data_by_sample.keys())


def _first_cycle_summary(by_read: dict[str | None, dict[int, tuple[int, int]]]) -> dict[str, float | None]:
    """Mismatch rate at cycle 1, and its fold over cycles 11 to 20, with every read pooled."""
    pooled: dict[int, list[int]] = defaultdict(lambda: [0, 0])
    for by_cycle in by_read.values():
        for cycle, (total, errors) in by_cycle.items():
            pooled[cycle][0] += total
            pooled[cycle][1] += errors

    first_total, first_errors = pooled.get(1, (0, 0))
    first = first_errors / first_total if first_total > 0 else None
    baseline_total = sum(pooled[c][0] for c in _BASELINE_CYCLES if c in pooled)
    baseline_errors = sum(pooled[c][1] for c in _BASELINE_CYCLES if c in pooled)
    baseline = baseline_errors / baseline_total if baseline_total > 0 else None
    return {
        "cycle1_frac_error": first,
        "cycle1_fold": first / baseline if first is not None and baseline else None,
    }


def _add_by_cycle_section(module, counts_by_sample: dict[str, dict[str | None, dict[int, tuple[int, int]]]]) -> None:
    by_cycle: dict[str, dict[int, float]] = {}
    for s_name, by_read in counts_by_sample.items():
        for read, cycles in by_read.items():
            label = s_name if read is None else f"{s_name}_{read}"
            by_cycle[label] = {c: 100 * e / t for c, (t, e) in sorted(cycles.items()) if t > 0}
    by_cycle = {label: rates for label, rates in by_cycle.items() if rates}
    if not by_cycle:
        return

    pconfig = {
        "id": f"{module.anchor}_error_mismatch_by_cycle",
        "title": f"{module.name}: Mismatch rate by cycle",
        "ylab": "Mismatch rate (%)",
        "xlab": "Cycle",
        "x_decimals": False,
        "ymin": 0,
        "tt_label": "<b>cycle {point.x}</b>: {point.y:.4f} %",
    }
    module.add_section(
        name="Mismatch rate by cycle",
        anchor=f"{module.anchor}-error-mismatch-by-cycle",
        description="Percentage of aligned bases that mismatch the reference at each cycle, from riker's `error` tool.",
        helptext="""
            Riker's `error` tool compares every aligned base that passes its mapping and base
            quality filters to the reference. Cycle 1 is the first base of the read as sequenced.
            When riker is run with the `read_num,cycle` stratifier, read 1 and read 2 are shown as
            separate `_R1` / `_R2` samples.

            The hidden `Cycle 1 fold` General Statistics column divides the cycle 1 mismatch rate by
            the pooled rate at cycles 11 to 20. The baseline skips the first ten cycles, which are
            noisier and may hold an inline barcode or UMI.

            A spike at the first cycles points to damage or misincorporation at fragment ends, for
            example from end repair or gap filling during library preparation. Known variant sites
            are only excluded when riker was given a VCF, so germline variants add a flat offset to
            every cycle.
        """,
        plot=linegraph.plot(by_cycle, pconfig),
    )


def _parse_indel(module) -> set:
    data_by_sample = _read_overall_rows(
        module,
        "riker/error_indel",
        section="error_indel",
        columns={
            "indel_total_bases": ("total_bases", to_int),
            "num_insertions": ("num_insertions", to_int),
            "num_inserted_bases": ("num_inserted_bases", to_int),
            "num_deletions": ("num_deletions", to_int),
            "num_deleted_bases": ("num_deleted_bases", to_int),
            "frac_indel_error": ("frac_indel_error", to_float),
            "indel_q_score": ("q_score", to_float),
        },
    )
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    headers = {
        "frac_indel_error": {
            "title": "Indel rate",
            "description": "Insertion + deletion events per aligned base, as a percentage (riker error)",
            "min": 0,
            "suffix": "%",
            "modify": _pct,
            # indel rates are usually ~10x lower than mismatch rates, so show more decimals.
            "format": "{:,.4f}",
            "scale": "OrRd",
        },
        "indel_q_score": {
            "title": "Indel Q",
            "description": "Indel error rate as a Phred-scaled quality score (higher is better)",
            "min": 0,
            "format": "{:,.1f}",
            "scale": "RdYlGn",
            "hidden": True,
        },
    }
    module.general_stats_addcols(data_by_sample, headers, namespace="error")
    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_indel")
    return set(data_by_sample.keys())


# Overlap disagreement categories: (riker column, label, explanation).
_OVERLAP_CATEGORIES = [
    (
        "bases_mismatching_ref_and_mate",
        "Read differs from mate and reference",
        "likely sequencing error",
    ),
    (
        "bases_matching_mate_but_not_ref",
        "Read and mate agree, differ from reference",
        "likely pre-sequencing error, e.g. PCR or DNA damage",
    ),
    (
        "bases_in_three_way_disagreement",
        "Read, mate and reference all differ",
        "",
    ),
]


def _parse_overlap(module) -> set:
    columns: dict[str, tuple[str, Callable]] = {"overlapping_read_bases": ("overlapping_read_bases", to_int)}
    columns.update({col: (col, to_int) for col, _, _ in _OVERLAP_CATEGORIES})
    data_by_sample = _read_overall_rows(module, "riker/error_overlap", section="error_overlap", columns=columns)
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    # Plot each category as a percentage of overlapping bases. Raw counts would make samples
    # with deeper coverage look worse, so normalize them to compare samples fairly.
    bar_data: dict[str, dict[str, float]] = {}
    for s_name, row in data_by_sample.items():
        total = row["overlapping_read_bases"]
        if not total:
            continue
        bar_data[s_name] = {col: 100.0 * (row[col] or 0) / total for col, _, _ in _OVERLAP_CATEGORIES}

    if bar_data:
        cats = {col: {"name": label} for col, label, _ in _OVERLAP_CATEGORIES}
        pconfig = BarPlotConfig(
            id=f"{module.anchor}_error_overlap",
            title=f"{module.name}: Overlapping read pair disagreements",
            ylab="% of overlapping bases",
            cpswitch=False,
            tt_decimals=4,
            tt_suffix="%",
        )
        module.add_section(
            name="Overlapping read pair errors",
            anchor=f"{module.anchor}-error-overlap",
            description=(
                "Where the two reads of a pair overlap, each base is checked against both the mate "
                "and the reference, to separate sequencing errors from errors already in the DNA."
            ),
            helptext="""
                When both reads of a pair cover the same reference position, riker compares the
                read's base to its mate's base and to the reference:

                * **Read differs from mate and reference** - the mate agrees with the reference, so
                  the error most likely happened during sequencing of this read.
                * **Read and mate agree, differ from reference** - both reads carry the same change,
                  so it was most likely present before sequencing (e.g. a PCR error or DNA damage),
                  or is a real variant not excluded by `--vcf`.
                * **Read, mate and reference all differ** - rare; often low-quality bases.

                Values are percentages of all overlapping bases. Samples with short inserts have more
                overlapping bases and so give more reliable estimates.
            """,
            plot=bargraph.plot(bar_data, cats, pconfig),
        )

    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_overlap")
    return set(data_by_sample.keys())
