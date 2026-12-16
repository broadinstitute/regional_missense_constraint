import logging
import re
import subprocess
from typing import List, Optional, Set, Tuple, Union

import hail as hl
import scipy
from gnomad.resources.grch38.gnomad import all_sites_an
from gnomad.resources.grch38.reference_data import vep_context
from gnomad.resources.resource_utils import DataException
from gnomad.utils.constraint import (
    annotate_with_mu,
    compute_expected_variants,
    count_variants_by_group,
)
from gnomad.utils.file_utils import (
    check_file_exists_raise_error,
    file_exists,
    repartition_for_join,
)

# from gnomad.utils.intervals import explode_intervals_to_loci #TODO: Uncomment when methods PR#789 is merged
# TODO: Remove this import when methods PR#789 is merged
from gnomad.utils.reference_genome import get_reference_genome
from gnomad.utils.vep import explode_by_vep_annotation, filter_vep_transcript_csqs
from gnomad_constraint.resources.resource_utils import (
    get_models,
    get_mutation_ht,
    get_per_variant_expected_dataset,
)

from rmc.resources.basics import (
    CONSTRAINT_PREFIX,
    TEMP_PATH,
    TEMP_PATH_WITH_FAST_DEL,
    TEMP_PATH_WITH_SLOW_DEL,
)
from rmc.resources.gnomad import constraint_ht
from rmc.resources.reference_data import (
    GENCODE_VERSION,
    VEP_VERSION,
    clinvar_plp_mis_haplo,
    ndd_de_novo,
    transcript_cds,
    transcript_ref,
)
from rmc.resources.resource_utils import (
    CONSTRAINT_VERSION,
    CURRENT_GNOMAD_VERSION,
    KEEP_CODING_CSQ,
    MISSENSE,
)
from rmc.resources.rmc import (
    CURRENT_FREEZE,
    FINAL_ANNOTATIONS,
    FREEZES,
    MIN_EXOMES_AN_PERCENT,
    MIN_EXP_MIS,
    NO_BREAKS_RESOURCE,
    P_VALUE,
    SIMUL_SEARCH_ANNOTATIONS,
    UNIONABLE_RESOURCES,
    constraint_prep,
    context_with_oe,
    context_with_oe_dedup,
    filtered_context,
    mis_oe_percentiles,
    no_breaks_he_path,
    oe_bin_counts_tsv,
    rmc_browser,
    rmc_coverage_stats_ht,
    rmc_downloads_resource_paths,
    rmc_results,
    simul_search_bucket_path,
    simul_search_round_bucket_path,
    single_search_bucket_path,
    single_search_round_ht_path,
)
from rmc.utils.data_loading import (
    create_transcript_ref,
    import_clinvar,
    import_de_novo_variants,
)
from rmc.utils.generic import (
    filter_context_using_gnomad,
    filter_to_region_type,
    get_aa_from_context,
    get_annotations_from_context_ht_vep,
    get_constraint_transcript_sets,
    get_constraint_transcripts,
    get_coverage_correction_expr,
    get_gnomad_public_release,
    get_ref_aa,
    keep_criteria,
    process_context_ht,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("constraint_utils")
logger.setLevel(logging.INFO)


GROUPINGS = [
    "context",
    "ref",
    "alt",
    "methylation_level",
    "annotation",
    "modifier",
    "transcript",
    "exomes_AN_percent",
]
"""
Fields to group by when calculating expected variants per variant type.

Fields based off of gnomAD LoF repo.
"""


# TODO: Remove this function when methods PR#789 is merged
def explode_intervals_to_loci(
    intervals: Union[hl.Table, hl.expr.IntervalExpression],
    interval_field: Optional[str] = None,
    keep_intervals: Optional[bool] = False,
) -> Union[hl.Table, hl.expr.ArrayExpression]:
    """
    Expand intervals to loci and key by loci, or return loci range expression.

    :param intervals: Hail Table or Interval Expression.
    :param interval_field: Name of the interval field. Only required if input is a Hail Table. Default is None.
    :param keep_intervals: If True, keep the original intervals as a column in output. Only applies if input is a Hail Table. Default is False.
    :return: If input is a Hail Table, returns exploded Table keyed by locus. If input is an IntervalExpression, returns position array expression.
    """
    assert isinstance(intervals, hl.Table) or isinstance(
        intervals, hl.expr.IntervalExpression
    ), "Input must be a Table or IntervalExpression!"

    if isinstance(intervals, hl.Table) and (
        not interval_field or keep_intervals is None
    ):
        raise ValueError(
            "`interval_field` and `keep_intervals` must be defined if input is a Table!"
        )
    assert (
        interval_field in intervals.row
    ), "`interval_field` must be an annotation present on input Table!"
    intervals_expr = (
        intervals
        if isinstance(intervals, hl.expr.IntervalExpression)
        else intervals[interval_field]
    )
    intervals_start_expr = hl.if_else(
        intervals_expr.includes_start,
        intervals_expr.start.position,
        intervals_expr.start.position + 1,
    )
    intervals_end_expr = hl.if_else(
        intervals_expr.includes_end,
        intervals_expr.end.position + 1,
        intervals_expr.end.position,
    )
    if isinstance(intervals, hl.Table):
        intervals = intervals.annotate(
            pos=hl.range(intervals_start_expr, intervals_end_expr)
        ).explode("pos")
        intervals = intervals.key_by(
            locus=hl.locus(
                intervals[interval_field].start.contig,
                intervals.pos,
                reference_genome=get_reference_genome(intervals[interval_field]),
            )
        )

        fields_to_drop = ["pos"]
        if not keep_intervals:
            fields_to_drop.append(interval_field)

        return intervals.drop(*fields_to_drop)

    logger.warning(
        "Input is an IntervalExpression, so function will return ArrayExpression of"
        " positions  within input intervals. To fully explode intervals to loci, we"
        " recommend annotating your dataset with the returned ArrayExpression,"
        " exploding the array, and converting the positions to loci!"
    )
    return hl.range(intervals_start_expr, intervals_end_expr)


def add_obs_annotation(
    ht: hl.Table,
    gnomad_data_type: str = "exomes",
) -> hl.Table:
    """
    Add observed variant count for each variant in input Table.

    Check if locus/allele are present in gnomAD and add as annotation.

    :param ht: Input Table.
    :param gnomad_data_type: gnomAD data type. Used to retrieve public release and coverage resources.
        Must be one of 'exomes' or 'genomes' (check is done within `public_release`).
        Default is 'exomes'.
    :return: Table with observed variant annotation.
    """
    logger.info("Adding observed annotation...")
    gnomad_ht = get_gnomad_public_release(gnomad_data_type)
    gnomad_ht = gnomad_ht.filter(
        keep_criteria(
            gnomad_ht.ac,
            gnomad_ht.af,
            gnomad_ht.filters,
        )
    )
    ht = ht.annotate(_obs=gnomad_ht.index(ht.key))
    return ht.transmute(observed=hl.int(hl.is_defined(ht._obs)))


def get_fwd_cumulative_count_expr(
    group_expr: hl.expr.StringExpression,
    count_expr: hl.expr.Int64Expression,
) -> hl.expr.DictExpression:
    """
    Return annotation with the cumulative number of variant counts (non-inclusive).

    Function can return either the cumulative expected and observed counts.

    Value returned is non-inclusive (does not include value of row) due to the nature of `hl.scan`
    and needs to be corrected later.

    This function can produce the scan when searching for the first break or when searching for additional break(s).

    :param group_expr: Transcript or transcript subsection expression. Used to group count values.
    :param count_expr: Variant count expression.
    :return: DictExpression containing scan expressions for cumulative variant counts for `search_expr`.
        Keys of DictExpression are the elements in `group_expr`.
    """
    return hl.scan.group_by(group_expr, hl.scan.sum(count_expr))


def adjust_fwd_cumulative_count_expr(
    cumulative_count_expr: hl.expr.DictExpression,
    count_expr: hl.expr.Int64Expression,
    group_expr: hl.expr.StringExpression,
) -> hl.expr.Int64Expression:
    """
    Adjust the scan with the cumulative number of variant counts.

    This adjustment is necessary because scans are always one line behind, and we want the values to match per line.

    This function can correct the scan created when searching for the first break or when searching for additional break(s).

    .. note::

        This function expects that `cumulative_count_expr` is a DictExpression keyed by elements in `group_expr`.

    :param cumulative_count_expr: DictExpression containing scan expression with cumulative variant counts per site.
    :param count_expr: IntExpression with variant counts at site.
    :param group_expr: StringExpression containing transcript or transcript subsection information.
    :return: Adjusted cumulative variant counts expression.
    """
    return hl.if_else(
        # Check if the current transcript/section exists in the cumulative count dictionary
        # If it doesn't exist, that means this is the first line in the HT for that particular transcript
        # The first line of a scan is always missing, but we want it to exist
        # Thus, set the cumulative count equal to the current observed value
        hl.is_missing(cumulative_count_expr.get(group_expr)),
        count_expr,
        # Otherwise, add the current count to the scan to make sure the cumulative value isn't one line behind
        cumulative_count_expr[group_expr] + count_expr,
    )


# NOTE: This is no longer needed because expected values are now calculated per-variant upstream
def calculate_exp_from_mu(
    context_ht: hl.Table,
    possible_ht: hl.Table,
    locus_type: str,
    groupings: List[str] = GROUPINGS,
    overwrite: bool = False,
    n_partitions: int = 5000,
) -> hl.Table:
    """
    Annotate context Table with the per-variant (locus-allele) expected counts based on the per-variant mu.

    .. note::

        - Assumes that input Tables (context and possible) are annotated with all of the fields in `groupings` and that
            the names match exactly.
        - Assumes that input Table is annotated with `cpg`, `mu_snp` (raw mutation rate probability
            without coverage correction), and `possible_variants`.
        - Assumes that input Table is filtered to autosomes/PAR only, X nonPAR only, or Y nonPAR only.
        - Assumes that input Table contains coverage and plateau models in its global annotations
            (`coverage_model`, `plateau_models`).
        - Adds `expected` annotation to context Table. Note that the `expected` variant annotation added to `possible_ht`
            reflects the total proportion of expected variant for a given variant type across the exome. The `expected` annotation
            added to the context Table reflects the proportion of expected variation for a given variant per transcript.

    :param context_ht: Variant-level input context Table.
    :param possible_ht: Table containing the number of possible and predicted proportion observed
        (precursor to expected variant count) variants per variant type.
    :param locus_type: Locus type of input Table. One of "X", "Y", or "autosomes".
        NOTE: Will treat any input other than "X" or "Y" as autosomes.
    :param groupings: List of Table fields used to group Table to adjust mutation rate.
        Table must be annotated with these fields. Default is `GROUPINGS`.
    :param overwrite: Whether to overwrite temporary data. Default is False.
    :param n_partitions: Number of desired partitions for temporary grouped context Table. Default is 5000.
    :return: Table annotated with per-variant expected counts.
    """
    # NOTE: annotating with dummy observed_variants because `compute_expected_variants` expects it
    possible_ht = possible_ht.annotate(observed_variants=possible_ht.possible_variants)
    mu_expr = possible_ht.mu_snp
    cov_corr_expr = get_coverage_correction_expr(
        possible_ht.exomes_AN_percent, possible_ht.coverage_model
    )

    # TODO: uncomment when the other models exist
    # Used this for testing:
    # plateau_model = hl.experimental.read_expression(
    #     "gs://gnomad/v4.1/constraint_an/models/gnomad.v4.1.plateau.autosome_par.he"
    # )
    # if locus_type == "X":
    #    plateau_model = (
    #        get_models(model_type="plateau", genomic_region="chrx_non_par").he(),
    #    )
    # elif locus_type == "Y":
    #    plateau_model = (
    #        get_models(model_type="plateau", genomic_region="chry_non_par").he(),
    #    )
    # else:
    #    plateau_model = get_models(model_type="plateau").he()
    plateau_model = get_models(model_type="plateau").he()

    agg_expr = {
        "mu": hl.agg.sum(mu_expr * cov_corr_expr),
        "mu_agg": hl.agg.sum(mu_expr),
    }
    agg_expr.update(
        compute_expected_variants(
            ht=possible_ht,
            plateau_models_expr=plateau_model,
            mu_expr=mu_expr,
            cov_corr_expr=cov_corr_expr,
            possible_variants_expr=possible_ht.possible_variants,
            cpg_expr=possible_ht.cpg,
        )
    )

    logger.info(
        "Grouping by %s and computing expected counts per grouping...", groupings
    )
    group_ht = (
        possible_ht.group_by(*groupings).aggregate(**agg_expr).drop("observed_variants")
    )
    group_ht = group_ht.checkpoint(
        f"{TEMP_PATH_WITH_SLOW_DEL}/context_exp_group.ht",
        _read_if_exists=not overwrite,
        overwrite=overwrite,
    )
    group_ht = hl.read_table(
        f"{TEMP_PATH_WITH_SLOW_DEL}/context_exp_group.ht", _n_partitions=n_partitions
    )

    logger.info(
        "Annotating expected counts per allele by distributing expected counts equally"
        " among all alleles in each grouping..."
    )
    group_ht = group_ht.annotate(
        expected=group_ht.expected_variants / group_ht.possible_variants
    ).select("expected")
    context_ht = context_ht.annotate(
        **group_ht.index(*[context_ht[g] for g in groupings])
    )
    context_ht = context_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/{locus_type}_context_exp.ht",
        _read_if_exists=not overwrite,
        overwrite=overwrite,
    )
    return context_ht


# NOTE: We no longer need this function because expected values are calculated per-variant upstream
def create_possible_hts(
    ht: hl.Table,
    locus_type: str = "autosomes",
    additional_grouping: List[str] = [
        "cpg",
        "annotation",
        "modifier",
        "transcript",
        "exomes_AN_percent",
    ],
    mu_ht_partitions: int = 100,
    overwrite: bool = False,
) -> hl.Table:
    """
    Create Table with possible variants per variant type for each locus type.

    Function adds the following annotations required for expected variants calculation downstream:
        - `possible_variants`: Number of possible variants per variant type.
        - `mu_snp`: Mutation rate.
        - `cpg`: CpG status.
        - `predicted_proportion_observed`: Precursor to expected variants annotation.
            Calculated by multiplying aggregated `mu_snp` against plateau model slope and
            adding plateau model intercept.
        - `expected_variants`: Expected number of variants.

    Region types are:
        - autosome/PAR
        - chrX nonPAR
        - chrY nonPAR

    :param ht: Context Table.
    :param locus_type: Locus type to filter to. One of "autosomes", "chrX", or "chrY".
        Default is "autosomes".
    :param additional_grouping: Additional fields to group by when calculating possible variants.
        These fields are added on top of the context, ref, alt, and methylation level grouping.
        Default is ["cpg", "annotation", "modifier", "transcript", "exomes_AN_percent"].
    :param mu_ht_partitions: Number of desired partitions for mutation rate HT. Default is 100.
    :param overwrite: Whether to overwrite temporary data. Default is False.
    :return: Table filtered to `locus_type` with possible variants per variant type.
    """
    logger.info("Filtering to region: %s", locus_type)
    ht = filter_to_region_type(ht, locus_type)

    logger.info(
        "Counting number of possible variants by variant type + transcript grouping..."
    )
    possible_ht = count_variants_by_group(
        ht,
        additional_grouping=additional_grouping,
        use_table_group_by=True,
    )
    mu_ht = hl.read_table(
        get_mutation_ht().path, _n_partitions=mu_ht_partitions
    ).select("mu_snp")
    possible_ht = annotate_with_mu(possible_ht, mu_ht)
    possible_ht = possible_ht.transmute(possible_variants=possible_ht.variant_count)

    # Annotate HT globals with models
    possible_ht = possible_ht.annotate_globals(
        # TODO: Uncomment lines below when chrX/chrY, coverage models are ready
        # plateau_x_models=get_models(
        #     model_type="plateau", genomic_region="chrx_non_par"
        # ).he(),
        # plateau_y_models=get_models(
        #     model_type="plateau", genomic_region="chry_non_par"
        # ).he(),
        # Used this for testing
        # coverage_model=hl.experimental.read_expression(
        #     "gs://gnomad/v4.1/constraint_an/models/gnomad.v4.1.coverage.autosome_par.he"
        # ),
        coverage_model=get_models(model_type="coverage").he(),
    )
    possible_ht = possible_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/{locus_type}_possible_variants.ht",
        _read_if_exists=not overwrite,
        overwrite=overwrite,
    )
    return possible_ht


# NOTE: This function is no longer needed because the filtered context HT is now created upstream
def create_filtered_context_ht(
    csq: Set[str] = KEEP_CODING_CSQ,
    n_partitions: int = 10000,
    overwrite: bool = False,
    additional_grouping: List[str] = [
        "cpg",
        "annotation",
        "modifier",
        "transcript",
        "exomes_AN_percent",
    ],
    mu_ht_partitions: int = 100,
    canonical_only: bool = True,
) -> None:
    """
    Create allele-level VEP context Table with constraint annotations including expected variant counts.

    This Table is used to create the constraint prep Table.

    Table contains only missense, nonsense, read-through, and synonymous alleles in all canonical
    protein-coding transcripts as annotated by VEP. Table is filtered to alleles not found
    or rare in gnomAD exomes at covered sites.

    :param csq: Variant consequences to filter Table to. Default is `KEEP_CODING_CSQ`.
    :param n_partitions: Number of desired partitions for the Table. Default is 10000.
    :param overwrite: Whether to overwrite temporary data. Default is False.
    :param additional_grouping: Additional fields to group by when calculating possible variants.
        These fields are added on top of the context, ref, alt, and methylation level grouping.
        Default is ["cpg", "annotation", "modifier", "transcript", "exomes_AN_percent"].
    :param mu_ht_partitions: Number of desired partitions for mutation rate HT. Default is 100.
    :param canonical_only: Whether to filter to canonical transcripts only. Default is True.
    :return: None; writes Table to path.
    """
    logger.info(
        "Preprocessing VEP context HT to filter to missense, nonsense, and"
        " synonymous variants, and add constraint annotations..."
    )
    # NOTE: Constraint outlier transcripts are not removed
    ht = process_context_ht(filter_to_canonical=canonical_only, filter_csq=csq)

    logger.info(
        "Filtering context HT to all covered sites not found or rare in gnomAD"
        " exomes and checkpointing..."
    )
    ht = filter_context_using_gnomad(ht, "exomes")
    # Reducing number of partitions as the VEP context table has 62k
    ht = ht.naive_coalesce(n_partitions)
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/processed_context.ht",
        _read_if_exists=not overwrite,
        overwrite=overwrite,
    )

    logger.info("Calculating expected values per allele and checkpointing...")
    ht = (
        calculate_exp_from_mu(
            filter_to_region_type(ht, "autosomes"),
            create_possible_hts(
                ht=ht,
                locus_type="autosomes",
                additional_grouping=additional_grouping,
                mu_ht_partitions=mu_ht_partitions,
                overwrite=overwrite,
            ),
            locus_type="autosomes",
        )
        # TODO: Uncomment lines below when chrX/chrY models are ready
        # .union(calculate_exp_from_mu(
        #    filter_to_region_type(ht, "chrX"),
        #    create_possible_hts(
        #        ht=ht,
        #        locus_type="chrX",
        #        additional_grouping=additional_grouping,
        #        mu_ht_partitions=mu_ht_partitions,
        #        overwrite=overwrite,
        #    ),
        #    locus_type="X",
        #    )
        # )
        # .union(calculate_exp_from_mu(
        #    filter_to_region_type(ht, "chrY"),
        #    create_possible_hts(
        #        ht=ht,
        #        locus_type="chrY",
        #        additional_grouping=additional_grouping,
        #        mu_ht_partitions=mu_ht_partitions,
        #        overwrite=overwrite,
        #    ),
        #    locus_type="Y",
        #    )
        # )
    )
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/context_exp.ht",
        _read_if_exists=not overwrite,
        overwrite=overwrite,
    )
    # Repartition HT
    ht = hl.read_table(
        f"{TEMP_PATH_WITH_FAST_DEL}/context_exp.ht", _n_partitions=n_partitions
    )

    # Check for negative expected values
    zero_exp = ht.filter(ht.expected <= 0)
    negative_exp = zero_exp.filter(zero_exp.expected < 0).count()
    if negative_exp > 0:
        # NOTE: in v2, we found negative expected values for a handful of alleles on chrY
        # due to negative coefficient in the model on this chr
        # (we decided to remove these sites for v2)
        raise DataException(
            f"Found {negative_exp} variants with negative expected values!"
        )
    if zero_exp.count() > 0:
        logger.warning(
            "Found %d variants with zero expected values!",
            zero_exp.count() - negative_exp,
        )

    logger.info(
        "Annotating context HT with number of observed variants and writing out..."
    )
    ht = add_obs_annotation(ht)
    ht.write(filtered_context.path, overwrite=True)


def create_constraint_prep_ht(
    filter_csq: Set[str] = {MISSENSE},
    n_partitions: int = 10000,
    overwrite: bool = True,
    directory_post_fix: str = "coverage_corrected",
    path_post_fix: str = "coverage_corrected",
    constraint_version: str = CONSTRAINT_VERSION,
    variant_idx: int = 0,
    freeze: int = CURRENT_FREEZE,
    keep_transcripts: Set[str] = None,
) -> None:
    """
    Create locus-level constraint prep Table from filtered context Table.

    Function filters to Ensembl transcripts in `keep_transcripts`, or to canonical
    Ensembl transcripts if `keep_transcripts` is unset, and removes transcripts with
    zero expected values transcript-wide.

    This Table is used in the first step of regional constraint breakpoint search.

    Table can be filtered to variants with specific consequences before aggregation by locus.

    :param filter_csq: Consequences to filter to before aggregating by locus.
        If empty, no consequence filtering is done. Default is {`MISSENSE`}.
    :param n_partitions: Number of desired partitions for the Table. Default is 10000.
    :param overwrite: Whether to overwrite Table. Default is True.
    :param directory_post_fix: Directory suffix for reading per-variant expected dataset. Default is "coverage_corrected".
    :param path_post_fix: File suffix to use for reading per-variant expected dataset. Default is "coverage_corrected".
    :param constraint_version: gnomAD constraint version used to read the per-variant
        expected dataset. Default is `CONSTRAINT_VERSION`.
    :param variant_idx: Index of observed and expected arrays to use. Default is 0 (corresponds to counts calculated on gnomAD-wide / "global" frequencies).
    :param freeze: RMC freeze number. Default is `CURRENT_FREEZE`.
    :param keep_transcripts: Desired set of transcripts to search.
        If set, function will filter to these transcripts instead of canonical
        transcripts. Default is None.
    :return: None; writes Table to path.
    """
    # NOTE: Observed counts upstream now includes variants with AF <= 0.001 instead of AF < 0.001.
    # The resource path below is called from an alternative (non-main) branch of gnomad-constraint repo:
    # https://github.com/broadinstitute/gnomad-constraint/blob/fa2412e03b86bee714d9a6b6ed44e5a0bd9320f5/gnomad_constraint/resources/resource_utils.py#L410
    ht = get_per_variant_expected_dataset(
        directory_post_fix=directory_post_fix,
        path_post_fix=path_post_fix,
        version=constraint_version,
    ).ht()
    # Filter to Ensembl transcripts in the desired transcript set
    # NOTE: All MANE Select transcripts in GENCODE v39 are canonical, but not all canonical transcripts are MANE Select
    if keep_transcripts:
        logger.info(
            "Filtering to %i specified Ensembl transcripts...", len(keep_transcripts)
        )
        transcript_expr = hl.literal(keep_transcripts).contains(ht.transcript)
    else:
        logger.info("Filtering to canonical Ensembl transcripts...")
        transcript_expr = ht.canonical
    ht = ht.filter(transcript_expr & ht.transcript.startswith("ENST"))
    # Count number of transcripts after filtering
    found_transcripts = ht.aggregate(hl.agg.collect_as_set(ht.transcript))
    logger.info("Found %d transcripts after filtering...", len(found_transcripts))
    if keep_transcripts:
        missing_transcripts = keep_transcripts - found_transcripts
        if missing_transcripts:
            raise DataException(
                f"{len(missing_transcripts)} transcripts are missing from the"
                f" per-variant expected dataset: {missing_transcripts}"
            )
    # Obs and exp counts are arrays to account for different frequency strata
    ht = ht.annotate(
        observed=ht.calibrate_mu.observed_variants[variant_idx],
        expected=ht.expected_variants[variant_idx],
    )
    if filter_csq:
        logger.info("Filtering to %s...", filter_csq)
        ht = ht.filter(hl.literal(filter_csq).contains(ht.annotation))

    logger.info("Aggregating by locus...")
    # Context HT is keyed by locus and allele, which means there is one row for every possible missense variant
    # This means that any locus could be present up to three times (once for each possible missense)
    ht = ht.group_by("locus", "transcript").aggregate(
        observed=hl.agg.sum(ht.observed),
        expected=hl.agg.sum(ht.expected),
    )

    transcript_group = ht.group_by("transcript").aggregate(
        observed=hl.agg.sum(ht.observed),
        expected=hl.agg.sum(ht.expected),
    )
    # NOTE: Temp paths are freeze scoped so concurrent freezes don't collide, and are
    # always recomputed: their contents also depend on `filter_csq`, `variant_idx`, and
    # `keep_transcripts`, which the path doesn't capture
    transcript_group = transcript_group.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_transcript_group.ht",
        overwrite=True,
    )
    zero_exp = transcript_group.filter(transcript_group.expected == 0)
    if zero_exp.count() > 0:
        logger.warning(
            "Found %d transcripts with zero expected values across the entire"
            " transcript!",
            zero_exp.count(),
        )
        zero_exp_transcripts = zero_exp.aggregate(
            hl.agg.collect_as_set(zero_exp.transcript)
        )
        ht = ht.filter(
            hl.literal(zero_exp_transcripts).contains(ht.transcript), keep=False
        )

    ht = ht.annotate(expected=hl.if_else(ht.expected == 0, 1e-09, ht.expected))
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_transcripts_nonzero_exp.ht",
        overwrite=True,
    )

    logger.info("Adding section annotation...")
    # Add transcript start and stop CDS positions
    # NOTE: RMC freezes 1-7 used `gene_model` resource to get transcript start and stops
    # rather than CDS
    build = ht.locus.dtype.reference_genome.name
    if not file_exists(transcript_ref.versions[build].path):
        logger.warning("Transcript reference resources do not exist -- creating now...")
        create_transcript_ref(
            build, overwrite=not file_exists(transcript_cds.versions[build].path)
        )
    transcript_ht = transcript_ref.ht().select("cds_start", "cds_end")
    ht = ht.annotate(
        start=transcript_ht[ht.transcript].cds_start,
        stop=transcript_ht[ht.transcript].cds_end,
    )
    ht = ht.annotate(section=hl.format("%s_%s_%s", ht.transcript, ht.start, ht.stop))
    ht = ht.key_by("locus", "section").drop("start", "stop", "transcript")

    ht = ht.naive_coalesce(n_partitions)
    ht.write(constraint_prep.versions[freeze].path, overwrite=overwrite)


def get_obs_exp_expr(
    obs_expr: hl.expr.Int64Expression,
    exp_expr: hl.expr.Float64Expression,
) -> hl.expr.Float64Expression:
    """
    Return observed/expected annotation based on inputs.

    Cap observed/expected (OE) value at 1. This is to avoid pulling out regions that are
    enriched for missense variation. Code in this pipeline is looking for missense constraint,
    so regions with an OE >= 1.0 can be grouped together.

    Function can generate observed/expected values across the entire transcript or
    section of a transcript depending on inputs.
    Function can also generate 'forward' (moving from smaller to larger positions") or
    'reverse' (moving from larger to smaller positions) section obs/exp values.

    :param obs_expr: Expression containing number of observed variants.
    :param exp_expr: Expression containing number of expected variants.
    :return: Observed/expected expression.
    """
    return hl.nanmin(obs_expr / exp_expr, 1)


def get_reverse_cumulative_obs_exp_expr(
    section_obs_expr: hl.expr.Int64Expression,
    section_exp_expr: hl.expr.Float64Expression,
    fwd_cumulative_obs_expr: hl.expr.Int64Expression,
    fwd_cumulative_exp_expr: hl.expr.Float64Expression,
) -> hl.expr.StructExpression:
    """
    Return the "reverse" cumulative section observed and expected variant counts in a struct.

    The reverse counts are the counts moving from larger to smaller positions
    (backwards from the end of the transcript back to the beginning of the transcript).
    Reverse cumulative value = total section value - forward cumulative value.

    :param section_obs_expr: Expression containing total observed variant counts for transcripts or transcript subsections.
    :param section_exp_expr: Expression containing total expected variant counts for transcripts or transcript subsections.
    :param fwd_cumulative_obs_expr: Expression containing cumulative observed variant counts per site.
    :param fwd_cumulative_exp_expr: Expression containing cumulative expected variant counts per site.
    :return: Struct with reverse cumulative observed and expected variant counts per site.
    """
    return hl.struct(
        # NOTE: Adding hl.max to exp expression to make sure reverse exp is never negative
        # Without this, ran into errors where reverse exp was -5e-14
        # Picked 1e-09 here as tiny number that is not 0
        # ExAC code also did not allow reverse exp to be zero, as this breaks the likelihood ratio tests
        reverse_cumulative_obs=section_obs_expr - fwd_cumulative_obs_expr,
        reverse_cumulative_exp=hl.nanmax(
            section_exp_expr - fwd_cumulative_exp_expr, 1e-09
        ),
    )


def annotate_fwd_exprs(ht: hl.Table) -> hl.Table:
    """
    Annotate input Table with the forward section cumulative observed, expected, and observed/expected values.

    .. note::

        'Forward' refers to moving through the transcript from smaller to larger chromosomal positions.

    Expects input HT to contain the following fields:
        - section
        - observed
        - expected

    Adds the following fields:
        - fwd_cumulative_obs
        - fwd_cumulative_exp
        - fwd_oe

    :param ht: Input Table.
    :return: Table with forward values (cumulative obs, exp, and forward o/e) annotated.
    """
    logger.info("Getting forward cumulative observed and expected variant counts...")
    ht = ht.annotate(
        fwd_cumulative_obs=adjust_fwd_cumulative_count_expr(
            cumulative_count_expr=get_fwd_cumulative_count_expr(
                group_expr=ht.section,
                count_expr=ht.observed,
            ),
            count_expr=ht.observed,
            group_expr=ht.section,
        ),
        fwd_cumulative_exp=adjust_fwd_cumulative_count_expr(
            cumulative_count_expr=get_fwd_cumulative_count_expr(
                group_expr=ht.section,
                count_expr=ht.expected,
            ),
            count_expr=ht.expected,
            group_expr=ht.section,
        ),
    )

    logger.info("Getting forward observed/expected counts and returning...")
    return ht.annotate(
        fwd_oe=get_obs_exp_expr(
            obs_expr=ht.fwd_cumulative_obs, exp_expr=ht.fwd_cumulative_exp
        )
    )


def annotate_reverse_exprs(ht: hl.Table) -> hl.Table:
    """
    Annotate input Table with the reverse section cumulative observed, expected, and observed/expected values.

    .. note::

        'Reverse' refers to moving through the transcript from larger to smaller chromosomal positions.

    Expects input HT to contain the following fields:
        - section_obs
        - section_exp
        - fwd_cumulative_obs
        - fwd_cumulative_exp

    Adds the following fields:
        - reverse_cumulative_obs
        - reverse_cumulative_exp
        - reverse_oe

    :param ht: Input Table.
    :return: Table with reverse values annotated.
    """
    logger.info("Getting reverse cumulative observed and expected variant counts...")
    # Reverse cumulative value = total value - forward cumulative value
    ht = ht.annotate(
        **get_reverse_cumulative_obs_exp_expr(
            section_obs_expr=ht.section_obs,
            section_exp_expr=ht.section_exp,
            fwd_cumulative_obs_expr=ht.fwd_cumulative_obs,
            fwd_cumulative_exp_expr=ht.fwd_cumulative_exp,
        )
    )
    logger.info("Getting reverse observed/expected counts and returning...")
    # Set reverse o/e to missing if reverse expected value is 0 (to avoid NaNs)
    return ht.annotate(
        reverse_oe=get_obs_exp_expr(
            ht.reverse_cumulative_obs, ht.reverse_cumulative_exp
        )
    )


def get_dpois_expr(
    oe_expr: hl.expr.Float64Expression,
    obs_expr: hl.expr.Int64Expression,
    exp_expr: hl.expr.Float64Expression,
) -> hl.expr.StructExpression:
    """
    Calculate probability densities (natural log) of the observed values under a Poisson model.

    Poisson rate for each region is defined as expected * given observed/expected values.

    :param oe_expr: Expression of observed/expected value.
    :param obs_expr: Expression containing observed variants count.
    :param exp_expr: Expression containing expected variants count.
    :return: Natural log of the probability density under Poisson model.
    """
    # log_p = True returns the natural logarithm of the probability density
    return hl.dpois(obs_expr, exp_expr * oe_expr, log_p=True)


def annotate_max_chisq_per_section(
    ht: hl.Table,
    freeze: int,
    suffix: Optional[str] = None,
) -> hl.Table:
    """
    Get maximum chi square value per transcript or transcript subsection.

    Expects input HT to contain the following fields:
        - section
        - chisq

    Adds the following field:
        - section_max_chisq

    :param ht: Input Table.
    :param freeze: RMC data freeze number.
    :param suffix: Suffix to append to the checkpoint file name.
    :return: Table annotated with maximum chi square value per transcript or transcript subsection.
    """
    group_ht = ht.group_by("section").aggregate(
        # hl.agg.max ignores NaNs
        section_max_chisq=hl.agg.max(ht.chisq)
    )
    group_ht = group_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_group_max_chisq{f'_{suffix}' if suffix is not None else ''}.ht",
        overwrite=True,
    )
    return ht.annotate(section_max_chisq=group_ht[ht.section].section_max_chisq)


def search_for_break(
    ht: hl.Table,
    search_num: int,
    freeze: int,
    chisq_threshold: float = scipy.stats.chi2.ppf(1 - P_VALUE, 1),
    min_num_exp_mis: float = MIN_EXP_MIS,
    save_chisq_ht: bool = False,
) -> hl.Table:
    """
    Search for breakpoints in a transcript or within a transcript subsection.

    Also checkpoints intermediate table with max chi square values per transcript
    or transcript subsection.

    Expects input HT to contain the following fields:
        - locus
        - section
        - fwd_cumulative_exp
        - fwd_cumulative_obs
        - fwd_oe
        - reverse_cumulative_obs
        - reverse_cumulative_exp
        - reverse_oe
        - section_obs
        - section_exp
        - section_oe

    Also expects:
        - Input HT was created using a VEP context HT.
        - Multiallelic variants in input HT have been split.

    :param ht: Input Table.
    :param search_num: Search iteration number (e.g., second round of searching for single break would be 2).
    :param freeze: RMC data freeze number.
    :param chisq_threshold: Chi-square significance threshold.
        Default is `scipy.stats.chi2.ppf(1 - P_VALUE, 1)`.
        Default value used in ExAC was 10.8, which corresponds to a p-value of 0.001
        with 1 degree of freedom.
        (https://www.itl.nist.gov/div898/handbook/eda/section3/eda3674.htm)
    :param min_num_exp_mis: Minimum number of expected missense per transcript/transcript section.
        Sections that have fewer than this number of expected missense variants will not
        be computed (chi square will be annotated as a missing value).
        Default is `MIN_EXP_MIS`.
    :param save_chisq_ht: Whether to save HT with chi square values annotated for every locus.
        This saves a lot of extra data and should only occur once.
        Default is False.
    :return: Table annotated with whether position is a breakpoint (`is_break`).
    """
    logger.info(
        "Creating section null (no regional variability in missense depletion)"
        " and alt (evidence of domains of missense constraint) probability densities..."
    )
    logger.info(
        "Skipping breakpoints that create at least one section that has < %i"
        " expected missense variants...",
        min_num_exp_mis,
    )
    ht = ht.annotate(
        total_null=hl.or_missing(
            (ht.fwd_cumulative_exp >= min_num_exp_mis)
            & (ht.reverse_cumulative_exp >= min_num_exp_mis),
            # Add forwards section null (going through positions from smaller to larger)
            # section_null = stats.dpois(section_obs, section_exp*overall_obs_exp)[0]
            get_dpois_expr(
                oe_expr=ht.section_oe,
                obs_expr=ht.fwd_cumulative_obs,
                exp_expr=ht.fwd_cumulative_exp,
            )
            # Add reverse section null (going through positions from larger to smaller)
            + get_dpois_expr(
                oe_expr=ht.section_oe,
                obs_expr=ht.reverse_cumulative_obs,
                exp_expr=ht.reverse_cumulative_exp,
            ),
        )
    )
    ht = ht.annotate(
        total_alt=hl.or_missing(
            hl.is_defined(ht.total_null),
            # Add forward section alt
            # section_alt = stats.dpois(section_obs, section_exp*section_obs_exp)[0]
            get_dpois_expr(
                oe_expr=ht.fwd_oe,
                obs_expr=ht.fwd_cumulative_obs,
                exp_expr=ht.fwd_cumulative_exp,
            )
            # Add reverse section alt
            + get_dpois_expr(
                oe_expr=ht.reverse_oe,
                obs_expr=ht.reverse_cumulative_obs,
                exp_expr=ht.reverse_cumulative_exp,
            ),
        )
    )

    logger.info("Adding chisq annotation and getting max chisq per section...")
    ht = ht.annotate(
        chisq=hl.or_missing(
            hl.is_defined(ht.total_alt),
            2 * (ht.total_alt - ht.total_null),
        )
    )
    all_loci_chisq_ht_path = (
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_round{search_num}_all_loci_chisq.ht"
    )
    if save_chisq_ht:
        all_loci_chisq_ht_path = (
            f"{CONSTRAINT_PREFIX}/{CURRENT_GNOMAD_VERSION}/{freeze}/all_loci_chisq.ht"
        )
    ht = ht.checkpoint(all_loci_chisq_ht_path, overwrite=True)

    ht = annotate_max_chisq_per_section(ht, freeze)
    return ht.annotate(
        is_break=((ht.chisq == ht.section_max_chisq) & (ht.chisq >= chisq_threshold))
    )


def annotate_subsection_exprs(ht: hl.Table) -> hl.Table:
    """
    Annotate total observed, expected, and observed/expected (OE) counts for each section of a transcript.

    Expects input HT to contain the following fields:
        - section
        - observed
        - expected

    Adds the following fields:
        - section_obs
        - section_exp
        - section_oe

    :param ht: Input Table.
    :return: Table annotated with section observed, expected, and OE counts.
    """
    logger.info(
        "Getting total observed and expected counts for each transcript or transcript"
        " subsection..."
    )
    group_ht = ht.group_by("section").aggregate(
        section_obs=hl.agg.sum(ht.observed),
        section_exp=hl.agg.sum(ht.expected),
    )
    ht = ht.annotate(**group_ht[ht.section])
    logger.info(
        "Getting observed/expected value for each transcript or transcript"
        " subsection..."
    )
    return ht.annotate(
        section_oe=get_obs_exp_expr(obs_expr=ht.section_obs, exp_expr=ht.section_exp)
    )


def process_sections(
    ht: hl.Table,
    search_num: int,
    freeze: int,
    chisq_threshold: float = scipy.stats.chi2.ppf(1 - P_VALUE, 1),
    save_chisq_ht: bool = False,
):
    """
    Search for breaks within given transcripts or transcript subsections using per-site observed and expected variant counts.

    Expects that input Table has the following annotations:
        - section
        - observed
        - expected

    :param ht: Input Table.
    :param search_num: Search iteration number (e.g., second round of searching for single break would be 2).
    :param freeze: RMC data freeze number.
    :param chisq_threshold: Chi-square significance threshold. See docstring for `search_for_break` for details.
    :param save_chisq_ht: Whether to save HT with chi square values annotated for every locus.
        This saves a lot of extra data and should only occur during the initial search round.
        Default is False.
    :return: Table annotated with whether position is a breakpoint.
    """
    logger.info("Annotating section total observed, expected, and obs/exp...")
    ht = annotate_subsection_exprs(ht)

    logger.info("Annotating forward cumulative observed, expected, and obs/exp...")
    ht = annotate_fwd_exprs(ht)

    logger.info("Annotating reverse cumulative observed, expected, and obs/exp...")
    ht = annotate_reverse_exprs(ht)
    tmp_obs_exp_annot_path = f"{TEMP_PATH_WITH_FAST_DEL}/rmc/freeze{freeze}_single_search_prep_round{search_num}_chisq{chisq_threshold}.ht"
    ht = ht.checkpoint(tmp_obs_exp_annot_path, overwrite=True)

    logger.info("Searching for a break in each section and returning...")
    ht = search_for_break(
        ht,
        search_num,
        freeze=freeze,
        chisq_threshold=chisq_threshold,
        save_chisq_ht=save_chisq_ht,
    )
    return ht


def create_no_breaks_he(freeze: int, overwrite: bool) -> None:
    """
    Write final no breaks HailExpression.

    :param freeze: RMC freeze number.
    :param overwrite: Whether to overwrite output data if it exists.
    :return: None; function writes HailExpression to resource path.
    """
    # Get the sections (transcript_start_stop) found in first round of simultaneous breaks search
    simul_results_path = simul_search_round_bucket_path(
        search_num=1,
        bucket_type="final_results",
        freeze=freeze,
    )
    simul_ht = hl.read_table(
        f"{simul_results_path}/merged.ht",
    )
    simul_sections = simul_ht.aggregate(hl.agg.collect_as_set(simul_ht.section))

    # Read in the no break found HT from the first round of single search
    ht = hl.read_table(
        single_search_round_ht_path(
            search_num=1,
            is_break_found=False,
            is_breakpoint_only=False,
            freeze=freeze,
        )
    )
    ht = ht.filter(~hl.literal(simul_sections).contains(ht.section))
    no_break_sections = ht.aggregate(hl.agg.collect_as_set(ht.section))
    logger.info(
        "%i transcripts did not have any evidence of RMC", len(no_break_sections)
    )
    no_break_transcripts = hl.map(lambda x: x.split("_")[0], no_break_sections)
    hl.experimental.write_expression(
        no_break_transcripts, no_breaks_he_path(freeze), overwrite=overwrite
    )


def merge_simul_break_temp_hts(
    input_hts_path: str,
    batch_phrase: str,
    query_phrase: str,
    output_ht_path: str,
    overwrite: bool,
    google_project: str = "broad-mpg-gnomad",
) -> None:
    """
    Read in simultaneous breaks temporary HTs at specified path and merge.

    .. note::

        - Assumes temp HTs are keyed by "section" or ("section", "i", "j")
        - Assumes temp HTs contain all annotations in SIMUL_BREAK_ANNOTATIONS

    :param input_hts_path: Path to bucket containing input temporary HTs.
    :param batch_phrase: String indicating name associated with HTs created
        using Hail Batch jobs, e.g. "under", or "batch_temp_chisq".
    :param query_phrase: String indicating name associated with HTs created
        using Hail Query jobs via Dataproc, e.g. "dataproc", or "dataproc_temp_chisq".
    :param output_ht_path: Desired path for output HT.
    :param overwrite: Whether to overwrite output HT if it exists.
    :param google_project: Google project to use to read data from requester-pays buckets.
        Default is 'broad-mpg-gnomad'.
    :return: None; function writes HT to specified path.
    """
    logger.info("Collecting all HT paths...")
    temp_ht_paths = (
        subprocess.check_output(
            ["gsutil", "-u", f"{google_project}", "ls", f"{input_hts_path}"]
        )
        .decode("utf8")
        .strip()
        .split("\n")
    )

    intermediate_hts = []
    ht_count = 0
    for ht_path in temp_ht_paths:
        ht_path = ht_path.strip("/")
        if (batch_phrase in ht_path or query_phrase in ht_path) and ht_path.endswith(
            "ht"
        ):
            ht_count += 1
            logger.info("Working on %s", ht_path)
            temp = hl.read_table(ht_path)
            if temp.count() > 0:
                # Temp Tables are keyed by section, i, j
                # Rekey and select only the required fields so the union below works
                # This `key_by` should not shuffle because `section` is already the first key
                temp = temp.key_by("section")
                row_fields = set(temp.row)
                if len(SIMUL_SEARCH_ANNOTATIONS.intersection(row_fields)) < len(
                    SIMUL_SEARCH_ANNOTATIONS
                ):
                    raise DataException(
                        "The following fields are missing from the temp table:"
                        f" {SIMUL_SEARCH_ANNOTATIONS.difference(row_fields)}!"
                    )
                temp = temp.select(*SIMUL_SEARCH_ANNOTATIONS)
                intermediate_hts.append(temp)

    logger.info("Found %i HTs and appended %i", ht_count, len(intermediate_hts))
    if len(intermediate_hts) == 0:
        raise DataException(
            "All temp tables had 0 rows. Please double check the temp tables!"
        )
    ht = intermediate_hts[0].union(*intermediate_hts[1:])
    ht.write(output_ht_path, overwrite=overwrite)


def get_break_search_round_nums(
    rounds_path: str,
    round_num_regex: str = r"round(\d+)/$",
    google_project: str = "broad-mpg-gnomad",
) -> List[int]:
    r"""
    Get round numbers for a particular type of break search, e.g. single break search.

    Function returns all round numbers for a particular type of break search
    by matching the round paths in a top-level bucket to a regex pattern.
    Regex matches from all capture groups and match instances in a given path are merged.
    Every round number, regardless of whether breaks were discovered, is returned.

    :param rounds_path: Path to top-level bucket containing break search round buckets.
    :param round_num_regex: Regex pattern to match the round number
        in a round bucket path. Default is r'round(\d+)/$'.
    :param google_project: Google project to use to read data from requester-pays buckets.
        Default is 'broad-mpg-gnomad'.
    :return: Sorted list of round numbers.
    """
    r = re.compile(round_num_regex)
    round_paths = (
        subprocess.check_output(
            ["gsutil", "-u", f"{google_project}", "ls", f"{rounds_path}"]
        )
        .decode("utf8")
        .strip()
        .split("\n")
    )
    round_nums = []
    for path in round_paths:
        m = r.findall(path)
        if len(m) > 0:
            # Merge all capture groups and match instances
            round_nums.append(int("".join("".join(t) for t in m)))
    return sorted(round_nums)


def check_break_search_round_nums(
    freeze: int = CURRENT_FREEZE,
    google_project: str = "broad-mpg-gnomad",
) -> List[int]:
    """
    Check for valid single and simultaneous break search round number outputs.

    Function checks that single and simultaneous search round numbers match, are
    increasing consecutive integers starting at 1, and that at least one search round was run.

    .. note::

        Assumes there is a folder for each search round run, regardless of whether there were breaks discovered

    :param freeze: RMC freeze number. Default is CURRENT_FREEZE.
    :param google_project: Google project to use to read data from requester-pays buckets.
        Default is 'broad-mpg-gnomad'.
    :return: Sorted list of round numbers.
    """
    # Get sorted round numbers
    single_search_round_nums = get_break_search_round_nums(
        single_search_bucket_path(freeze=freeze),
        google_project=google_project,
    )
    simul_search_round_nums = get_break_search_round_nums(
        simul_search_bucket_path(freeze=freeze),
        google_project=google_project,
    )
    logger.info(
        "Single search round numbers: %s\nSimultaneous search round numbers: %s",
        ",".join(map(str, single_search_round_nums)),
        ",".join(map(str, simul_search_round_nums)),
    )
    if len(single_search_round_nums) == 0 or len(simul_search_round_nums) == 0:
        raise DataException(
            "No rounds recorded for at least one of single and simultaneous search,"
            " please double-check!"
        )
    if single_search_round_nums != list(range(1, max(single_search_round_nums) + 1)):
        raise DataException(
            "Single search round numbers are not consecutive and increasing from 1,"
            " please double-check!"
        )
    if simul_search_round_nums != list(range(1, max(simul_search_round_nums) + 1)):
        raise DataException(
            "Simultaneous search round numbers are not consecutive and increasing from"
            " 1, please double-check!"
        )
    if single_search_round_nums != simul_search_round_nums:
        raise DataException(
            "Round numbers from single and simultaneous searches do not match, please"
            " double-check!"
        )
    if len(single_search_round_nums) == 1:
        logger.warning(
            "Only one break search round recorded. Either no breaks were found or break"
            " search is not complete, please double-check!"
        )
    return single_search_round_nums


def merge_round_no_break_ht(
    search_num: int,
    freeze: int,
    keep_annotations: Set[str] = FINAL_ANNOTATIONS,
) -> hl.Table:
    """
    Get merged single and simultaneous search no-break table from a given round of break search.

    Function starts with the round-specific single search no-breaks table
    and removes all sections in the round-specific simultaneous search breaks table.

    :param search_num: Search iteration number
        (e.g., second round of searching for single break would be 2).
    :param freeze: RMC data freeze number.
    :param keep_annotations: Fields to keep in the table. Default is `CONSTRAINT_ANNOTATIONS`.
    :return: Table of loci in sections where no breaks were found in the break search round. Schema:
        ----------------------------------------
        Row fields:
            'locus': locus<GRCh37>
            'section': str
            ...
        ----------------------------------------
        Key: ['locus', 'section']
        ----------------------------------------
        Note that there may be additional row fields depending on `keep_annotations`.
    """
    single_no_break_path = single_search_round_ht_path(
        search_num=search_num,
        is_break_found=False,
        is_breakpoint_only=False,
        freeze=freeze,
    )
    check_file_exists_raise_error(
        single_no_break_path,
        error_if_not_exists=True,
        error_if_not_exists_msg=(
            f"No table found at {single_no_break_path}. Please double-check!"
        ),
    )
    ht = hl.read_table(single_no_break_path)

    # Check that all fields in `keep_annotations` are in the table
    row_fields = set(ht.row)
    if len(keep_annotations.intersection(row_fields)) < len(keep_annotations):
        raise DataException(
            "The following fields are missing from the break search result table:"
            f" {keep_annotations.difference(row_fields)}!"
        )
    ht = ht.select(*keep_annotations)

    simul_results_path = simul_search_round_bucket_path(
        search_num=search_num,
        bucket_type="final_results",
        freeze=freeze,
    )
    simul_break_path = f"{simul_results_path}/merged.ht"
    if file_exists(simul_break_path):
        simul_ht = hl.read_table(simul_break_path)
        simul_sections = simul_ht.aggregate(hl.agg.collect_as_set(simul_ht.section))
        ht = ht.filter(~hl.literal(simul_sections).contains(ht.section))
    else:
        logger.warning(
            "Simul breaks results HT (round %i) did not exist. Please double check"
            " that this was expected!",
            search_num,
        )
    return ht


def calculate_oe_neq_1_chisq(
    obs_expr: hl.expr.Int64Expression,
    exp_expr: hl.expr.Float64Expression,
) -> hl.expr.Float64Expression:
    """
    Check for significance that observed/expected values for regions are different from 1.

    Formula is: (obs - exp)^2 / exp.

    :param obs_expr: Observed variant counts.
    :param exp_expr: Expected variant counts.
    :return: Chi-squared value.
    """
    return ((obs_expr - exp_expr) ** 2) / exp_expr


def merge_rmc_hts(
    round_nums: List[int],
    freeze: int,
    overwrite_temp: bool = False,
) -> hl.Table:
    """
    Get table of final RMC sections after all break searches are complete.

    :param round_nums: List of round numbers to merge results across.
    :param freeze: RMC data freeze number.
    :param overwrite_temp: Whether to overwrite intermediate temporary data if it already exists.
        If False, will read existing intermediate temporary data rather than overwriting.
        Default is False.
    :return: Table of final RMC sections. Schema:
        ----------------------------------------
        Row fields:
            'section_obs': int64
            'section_exp': float64
            'section_oe': float64
            'section_chisq': float64
            'transcript': str
            'interval': interval<locus<GRCh37>>
        ----------------------------------------
        Key: ['interval', 'transcript']
        ----------------------------------------
    """
    logger.warning(
        "This function performs a join followed by a rekey, which will trigger a"
        " shuffle!"
    )
    if len(round_nums) < 2:
        raise DataException(
            "At least two rounds of break search are needed if evidence of RMC is"
            " found, please double-check!"
        )

    logger.info(
        "Collecting and merging no-break HTs from each search round starting at round"
        " 2..."
    )
    hts = []
    for search_num in round_nums[1:]:
        # For each search round:
        # Get locus-level merged no-break table (no breaks in both single and simultaneous searches)
        ht = merge_round_no_break_ht(
            search_num=search_num,
            freeze=freeze,
            keep_annotations=FINAL_ANNOTATIONS,
        )
        # Group to section-level and retain section obs- and exp-related annotations
        ht = ht.group_by("section").aggregate(
            section_obs=hl.agg.take(ht.section_obs, 1)[0],
            section_exp=hl.agg.take(ht.section_exp, 1)[0],
            section_oe=hl.agg.take(ht.section_oe, 1)[0],
            chrom=hl.agg.take(ht.locus.contig, 1)[0],
        )
        hts.append(ht)
    rmc_ht = hts[0].union(*hts[1:])
    rmc_ht = rmc_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_search_union.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    # Calculate chi-square value for each section having O/E different from 1
    rmc_ht = rmc_ht.annotate(
        section_chisq=calculate_oe_neq_1_chisq(rmc_ht.section_obs, rmc_ht.section_exp)
    )

    # Convert section label to transcript and start and end positions
    rmc_ht = rmc_ht.key_by()
    rmc_ht = rmc_ht.transmute(
        transcript=rmc_ht.section.split("_")[0],
        start_pos=hl.int(rmc_ht.section.split("_")[1]),
        end_pos=hl.int(rmc_ht.section.split("_")[2]),
    )

    # TODO: Check that transcripts are fully covered
    # (Check that all section start and end positions
    # line up to cover transcript start/end positions)
    # TODO: Check that section start/ends reflect breakpoints found in searches

    # Convert start and end positions to interval
    rmc_ht = rmc_ht.transmute(
        interval=hl.parse_locus_interval(
            hl.format(
                "[%s:%s-%s]",
                rmc_ht.chrom,
                rmc_ht.start_pos,
                rmc_ht.end_pos,
            )
        ),
    )
    rmc_ht = rmc_ht.key_by("interval", "transcript")
    return rmc_ht


def get_oe_annotation(ht: hl.Table, freeze: int) -> hl.Table:
    """
    Annotate input Table with observed to expected missense (OE) ratio per transcript.

    Use regional OE value if available, otherwise use transcript OE value.

    .. note::

        - Assumes `constraint_prep` Table is missense-specific
        - Assumes input Table has `locus` and `trancript` annotations
        - OE values are transcript specific
        - Assumes merged RMC results HT exists
        - Assumes merged RMC results HT is annotated per transcript section with:
            - `section_oe`: Missense observed/expected ratio
            - `interval`: Transcript section start position to end position

    :param hl.Table ht: Input Table.
    :param freeze: RMC data freeze number.
    :return: Table with `oe` annotation.
    """
    # NOTE: Constraint prep is read at `freeze` rather than at the default freeze.
    # Freeze 3's constraint prep contains only the MANE Plus Clinical transcripts that
    # freeze 2 didn't search, so reading the default freeze (2) here would leave
    # `transcript_oe` missing for every freeze 3 transcript.
    rmc_prep_ht = constraint_prep.versions[freeze].ht().select_globals()
    # Add transcript annotation from section field as this is required for joins to other tables
    rmc_prep_ht = rmc_prep_ht.annotate(transcript=rmc_prep_ht.section.split("_")[0])
    group_rmc_prep_ht = rmc_prep_ht.group_by("transcript").aggregate(
        obs=hl.agg.sum(rmc_prep_ht.observed),
        exp=hl.agg.sum(rmc_prep_ht.expected),
    )
    # Recalculating transcript level OE ratio because previous OE ratio (`overall_oe`)
    # is capped at 1 for regional missense constraint calculation purposes
    group_rmc_prep_ht = group_rmc_prep_ht.annotate(
        transcript_oe=group_rmc_prep_ht.obs / group_rmc_prep_ht.exp
    )
    group_rmc_prep_ht = group_rmc_prep_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_group_rmc_prep.ht", overwrite=True
    )

    ht = ht.annotate(
        transcript_oe=group_rmc_prep_ht[ht.transcript].transcript_oe,
    )
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/temp_freeze_{freeze}_transcript_oe_annotated.ht",
        overwrite=True,
    )

    check_file_exists_raise_error(
        rmc_browser.versions[freeze].path,
        error_if_not_exists=True,
        error_if_not_exists_msg="Merged RMC results table does not exist!",
    )
    rmc_ht = rmc_browser.versions[freeze].ht()
    # Explode on regions and create intervals
    rmc_ht = rmc_ht.explode(rmc_ht.regions)
    rmc_ht = rmc_ht.annotate(
        interval=hl.interval(
            rmc_ht.regions.start_coordinate,
            rmc_ht.regions.stop_coordinate,
            includes_start=True,
            includes_end=True,
        )
    ).key_by("interval", "transcript")

    # Annotate with RMC OE
    rmc_exploded = explode_intervals_to_loci(
        rmc_ht, interval_field="interval", keep_intervals=False
    ).key_by("locus", "transcript")
    ht = ht.annotate(section_oe=rmc_exploded[ht.locus, ht.transcript].regions.oe)

    # Annotate with RMC OE where available, otherwise select transcript OE
    return ht.transmute(oe=hl.coalesce(ht.section_oe, ht.transcript_oe))


def dedup_annot(
    ht: hl.Table,
    annot: str,
    get_min: bool,
    key_fields: Tuple[str, str] = ("locus", "alleles"),
) -> hl.Table:
    """
    Deduplicate annotation within input Table.

    Function will group input Table by `key_fields`, select either the min or max value of
    `annot`, and optionally retain transcript ID.

    :param ht: Input Table.
    :param annot: Name of annotation to be deduplicated.
    :param get_min: Whether to get minimum value of annotation.
    :param keep_transcript: Whether to retain transcript ID.
    :param key_fields: Key fields to use for deduplication.
    """
    select_fields = ["transcript", annot]
    ht = ht.key_by(*(key_fields)).select(*select_fields)
    ht = ht.collect_by_key()

    if get_min:
        ht = ht.annotate(**{annot: hl.nanmin(ht.values[annot])})
    else:
        ht = ht.annotate(**{annot: hl.nanmax(ht.values[annot])})

    ht = ht.annotate(
        **{"transcript": ht.values.find(lambda x: x[annot] == ht[annot]).transcript}
    )
    return ht.drop("values")


def create_context_with_oe(
    freeze: int,
    filter_to_canonical: bool = False,
    missense_str: str = MISSENSE,
    n_partitions: int = 10000,
    overwrite_temp: bool = False,
    filter_outliers: bool = False,
    vep_version: str = "105",
) -> None:
    """
    Filter VEP context Table to missense variants in canonical transcripts, and add missense observed/expected.

    Function writes two Tables:
        - `context_with_oe`: Table of all missense variants in canonical transcripts + all annotations
            (includes duplicate variants, i.e. those in multiple transcripts).
            Annotations are: transcript, most severe consequence, codons, reference and alternate amino acids,
            Polyphen-2, and SIFT.
        - `context_with_oe_dedup`: Deduplicated version of `context_with_oe` that only contains missense o/e and transcript annotations.

    :param freeze: RMC data freeze number.
    :param filter_to_canonical: Whether to filter to canonical transcripts only. Default is False.
    :param missense_str: String representing missense variant consequence. Default is MISSENSE.
    :param n_partitions: Number of desired partitions for the VEP context Table.
        Repartition VEP context Table to this number on read.
        Default is 10000.
    :param overwrite_temp: Whether to overwrite intermediate temporary (OE-independent) data if it already exists.
        If False, will read existing intermediate temporary data rather than overwriting.
        Default is False.
    :param filter_outliers: Whether to filter out outlier transcripts. Default is False.
    :param vep_version: VEP version to use. Default is "105".
    :return: None; function writes Table to resource path.
    """
    logger.info(
        "Reading in SNPs-only, VEP-annotated context HT and filtering to missense"
        " variants in canonical transcripts..."
    )
    # Using vep_context.path to read in table with fewer partitions
    # VEP context resource has 62164 partitions
    ht = (
        hl.read_table(vep_context.versions[vep_version].path)
        .select_globals()
        .select("vep", "was_split")
    )
    ht = ht.naive_coalesce(n_partitions)
    ht = filter_vep_transcript_csqs(
        t=ht,
        vep_root="vep",
        synonymous=False,
        canonical=filter_to_canonical,
        protein_coding=True,
        ensembl_only=True,
        filter_empty_csq=True,
        csqs={missense_str},
    )
    if filter_outliers:
        logger.info("Importing set of transcripts to keep...")
        transcripts = get_constraint_transcripts(outlier=False)
        ht = ht.filter(transcripts.contains(ht.transcript_consequences.transcript_id))

    # Explode VEP and annotate `transcript_consequences` as top level field
    ht = explode_by_vep_annotation(ht, "transcript_consequences")
    ht = get_annotations_from_context_ht_vep(ht)
    # Save context Table to temporary path with specified deletion policy because this is a very large file
    # and relevant information will be saved at `context_with_oe` (written below)
    # Checkpointing here to force this expensive computation to compute
    # before joining with RMC tables in `get_oe_annotation`
    # This computation is expensive, so overwrite only if specified (otherwise, read existing file)
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_SLOW_DEL}/vep_context_mis_only_annot.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )

    logger.info(
        "Adding regional missense constraint missense o/e annotation and writing to"
        " resource path..."
    )
    ht = get_oe_annotation(ht, freeze)
    ht = ht.key_by("locus", "alleles", "transcript")
    ht = ht.checkpoint(
        context_with_oe.versions[freeze].path,
        overwrite=True,
    )
    logger.info("Output OE-annotated context HT fields: %s", set(ht.row))

    logger.info(
        "Creating dedup context with oe (with oe and transcript annotations only)..."
    )
    ht = dedup_annot(ht, annot="oe", get_min=True)
    ht.write(
        context_with_oe_dedup.versions[freeze].path,
        overwrite=True,
    )
    logger.info("Output OE-annotated dedup context HT fields: %s", set(ht.row))


def get_transcript_cds_intervals(
    transcripts: Set[str],
) -> List[hl.utils.Interval]:
    """
    Get the CDS exon intervals of each input transcript.

    Used to prune partitions when reading the VEP context HT.

    .. note::

        These are per exon intervals, not one interval per transcript. A transcript's
        first to last coding coordinate spans its introns, which for large transcripts
        is more than an order of magnitude more loci than the coding sequence itself.

    :param transcripts: Set of transcripts.
    :return: List of CDS exon intervals.
    """
    ht = transcript_cds.ht()
    ht = ht.filter(hl.literal(transcripts).contains(ht.transcript))
    rows = ht.key_by().select("transcript", "interval").collect()
    missing = transcripts - {r.transcript for r in rows}
    if missing:
        raise DataException(
            f"{len(missing)} transcripts are missing from `transcript_cds`, so their"
            f" loci would be dropped from the context HT: {missing}"
        )
    return [r.interval for r in rows]


def annot_rmc_with_start_stop_aas(
    ht: hl.Table,
    overwrite_temp: bool,
    freeze: int = CURRENT_FREEZE,
) -> hl.Table:
    """
    Annotate RMC regions HT with amino acids at region starts and stops.

    .. note::

        The context HT is deliberately not filtered to canonical transcripts:
        `keep_transcripts` and `intervals` already restrict it, and filtering would
        drop non-canonical transcripts (e.g. MANE Plus Clinical) before their amino
        acids are looked up, leaving their regions permanently missing amino acids.

    :param ht: Input RMC regions HT.
    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
    :param freeze: RMC freeze number. Default is `CURRENT_FREEZE`.
    :return: RMC regions HT annotated with amino acid information for region starts and stops.
    """
    logger.info("Getting amino acid information from context HT...")
    rmc_transcripts = ht.aggregate(hl.agg.collect_as_set(ht.transcript))
    # Get amino acid information from context table for variants in chosen transcripts
    # NOTE: Intervals cover every CDS exon, not just region starts/stops, because the
    # amino acid fixes below need exon boundaries and transcript-wide maximum amino
    # acid numbers
    context_ht = get_aa_from_context(
        overwrite_temp=overwrite_temp,
        freeze=freeze,
        keep_transcripts=rmc_transcripts,
        intervals=get_transcript_cds_intervals(rmc_transcripts),
    )
    # Get reference AA label for each locus-transcript combination in context HT
    context_ht = get_ref_aa(
        ht=context_ht,
        overwrite_temp=overwrite_temp,
        freeze=freeze,
    )
    # NOTE: For transcripts on the negative strand, `start_aa` is the larger AA number and
    # `stop_aa` is the smaller number
    ht = ht.annotate(
        start_aa=context_ht[ht.start_coordinate, ht.transcript].ref_aa,
        stop_aa=context_ht[ht.stop_coordinate, ht.transcript].ref_aa,
    )
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_rmc_results_aa_annot.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    return check_and_fix_missing_aa(ht, context_ht, overwrite_temp, freeze=freeze)


def join_and_fix_aa(ht: hl.Table, fix_ht: hl.Table) -> hl.Table:
    """
    Add start and stop amino acid information from fix_ht to ht.

    :param ht: Input HT. Should be RMC regions HT annotated with amino acid
        information for region starts and stops.
    :param fix_ht: HT start and stop amino acids only for RMC regions that were
        previously missing amino acid information.
    :return: RMC regions HT annotated with amino acid information from fix HT.
    """
    return ht.annotate(
        start_aa=hl.if_else(
            hl.is_missing(ht.start_aa),
            fix_ht[ht.interval, ht.transcript].start_aa,
            ht.start_aa,
        ),
        stop_aa=hl.if_else(
            hl.is_missing(ht.stop_aa),
            fix_ht[ht.interval, ht.transcript].stop_aa,
            ht.stop_aa,
        ),
    )


def fix_transcript_start_stop_aas(
    ht: hl.Table,
    context_ht: hl.Table,
    overwrite_temp: bool,
    freeze: int = CURRENT_FREEZE,
) -> hl.Table:
    """
    Fix missing start or stop amino acid at transcript start or stop coordinates.

    Fix for transcript starts missing amino acid annotations:
        - Met1 (if + strand)
        - Largest amino acid (if - strand)

    Fix for transcript ends missing amino acid annotations:
        - Largest amino acid (if + strand)
        - Met1 (if - strand)

    :param ht: Input HT. Should be RMC regions HT annotated with amino acid
        information for region starts and stops.
    :param context_ht: Table with reference AA identity and number per locus-transcript
        combination in VEP context HT. Keys are ["locus", "transcript"].
    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
    :param freeze: RMC freeze number. Used to name temporary data.
        Default is `CURRENT_FREEZE`.
    :return: HT containing start and stop amino acids only for RMC regions that were
        previously missing amino acid information at transcript stops/ends.
    """
    # Filter to regions missing AA at transcript starts/ends
    miss_start_stop_ht = ht.filter(
        (hl.is_missing(ht.start_aa) & ht.is_transcript_start)
        | (hl.is_missing(ht.stop_aa) & ht.is_transcript_stop)
    )
    # A freeze can have nothing to fix, and `hl.literal` can't type an empty set
    if miss_start_stop_ht.count() == 0:
        logger.info("No transcript starts or stops are missing amino acids...")
        return ht
    # Correct any applicable starts/ends to Met1
    miss_start_stop_ht = miss_start_stop_ht.annotate(
        start_aa=hl.or_missing(
            hl.is_missing(miss_start_stop_ht.start_aa),
            # Set all missing + strand transcript starts to Met1
            hl.or_missing(
                miss_start_stop_ht.strand == "+",
                "Met1",
            ),
        ),
        stop_aa=hl.or_missing(
            hl.is_missing(miss_start_stop_ht.stop_aa),
            hl.or_missing(
                # Set all missing - strand transcript stops to Met1
                miss_start_stop_ht.strand == "-",
                "Met1",
            ),
        ),
    )
    miss_start_stop_ht = miss_start_stop_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_transcript_start_stop_missing_aa.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )

    # Filter context HT to keep only transcripts missing annotations
    miss_start_stop_transcripts = miss_start_stop_ht.aggregate(
        hl.agg.collect_as_set(miss_start_stop_ht.transcript)
    )
    context_ht = context_ht.filter(
        hl.literal(miss_start_stop_transcripts).contains(context_ht.transcript)
    )

    # Keep amino acid + amino acid number and drop irrelevant annotations
    max_aa_ht = context_ht.select("ref_aa", aa_num=hl.int(context_ht.ref_aa[3:]))

    # Get largest defined amino acids present in context HT for each
    # transcript that is missing an amino acid at its CDS start or end
    max_aa_grp_ht = max_aa_ht.group_by("transcript").aggregate(
        largest_aa=hl.agg.max(max_aa_ht.aa_num)
    )
    max_aa_grp_ht = max_aa_grp_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_max_aa_per_transcript_group.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    max_aa_ht = max_aa_ht.key_by("transcript")
    max_aa_ht = max_aa_ht.annotate(
        largest_aa=max_aa_grp_ht[max_aa_ht.transcript].largest_aa,
    )
    max_aa_ht = max_aa_ht.filter(max_aa_ht.aa_num == max_aa_ht.largest_aa)

    # Annotate largest amino acid back onto original HT
    miss_start_stop_ht = miss_start_stop_ht.annotate(
        largest_aa=max_aa_ht[miss_start_stop_ht.transcript].ref_aa,
    )
    miss_start_stop_ht = miss_start_stop_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_ts_missing_start_stop_largest.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )

    # Fill in amino acid annotations at loci missing annotations
    miss_start_stop_ht = miss_start_stop_ht.annotate(
        start_aa=hl.if_else(
            hl.is_missing(miss_start_stop_ht.start_aa),
            miss_start_stop_ht.largest_aa,
            miss_start_stop_ht.start_aa,
        ),
        stop_aa=hl.if_else(
            hl.is_missing(miss_start_stop_ht.stop_aa),
            miss_start_stop_ht.largest_aa,
            miss_start_stop_ht.stop_aa,
        ),
    )
    ht = join_and_fix_aa(ht, miss_start_stop_ht)
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_rmc_results_transcript_start_stop_aa_fix.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    return ht


def fix_region_start_stop_aas(
    ht: hl.Table,
    context_ht: hl.Table,
    overwrite_temp: bool,
    freeze: int = CURRENT_FREEZE,
) -> hl.Table:
    """
    Fix missing start or stop amino acid information for non-transcript starts and stops.

    .. note::

        - This function assumes that all start coordinates missing AA annotations are one position larger than
            the previous exon stop position. (This was the case in RMC freeze 7.)
            This means that the real start coordinate should be at the next exon start.
        - This function assumes that all stop coordinates missing AA annotations are one position smaller than
            the following exon start position. (This was the case in RMC freeze 7.)
            This means that the real stop coordinate should be at the previous exon stop.
        - See this ticket for more information about RMC freeze 7:
            https://github.com/broadinstitute/rmc_production/issues/120

    Fix for region start coordinates missing AA annotations:
        - Function adds amino acid from following exon start to fix missing AA annotation

    Fix for region stop coordinates missing AA annotations:
        - Function adds amino acid from previous exon stop to fix missing AA annotation

    :param ht: Input HT. Should be RMC regions HT annotated with amino acid
        information for region starts and stops.
    :param context_ht: Table with reference AA identity and number per locus-transcript
        combination in VEP context HT. Keys are ["locus", "transcript"].
    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
    :param freeze: RMC freeze number. Used to name temporary data.
        Default is `CURRENT_FREEZE`.
    :return: HT containing start and stop amino acids only for RMC regions that were
        previously missing amino acid information.
    """
    missing_ht = ht.filter(hl.is_missing(ht.start_aa) | hl.is_missing(ht.stop_aa))
    missing_ht = missing_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_region_start_stop_missing_aa.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    # A freeze can have nothing to fix, and `hl.literal` can't type an empty set
    if missing_ht.count() == 0:
        logger.info("No region starts or stops are missing amino acids...")
        return ht
    missing_transcripts = hl.literal(
        missing_ht.aggregate(hl.agg.collect_as_set(missing_ht.transcript))
    )

    # Read in CDS HT resource
    cds_ht = transcript_cds.ht()
    # Filter CDS and context HT to transcripts with internal missing start or stop AAs
    context_ht = context_ht.filter(missing_transcripts.contains(context_ht.transcript))
    cds_ht = cds_ht.filter(missing_transcripts.contains(cds_ht.transcript))
    cds_ht = cds_ht.annotate(
        exon_start=cds_ht.interval.start,
        exon_stop=cds_ht.interval.end,
    )

    # Create two versions of CDS HT to fix missing region start and stop AAs
    def _create_exon_position_ht(
        cds_ht: hl.Table,
        fix_missing_start: bool,
        overwrite_temp: bool,
        freeze: int = freeze,
    ) -> hl.Table:
        """
        Create Table keyed by either exon start or stop position.

        :param cds_ht: CDS HT resource filtered to transcripts missing region start or stop
            AA annotations only.
        :param fix_missing_start: Whether the output HT is designed to fix region starts
            that are missing AA annotations.
            If True, will return the Table keyed by the exon stop and annotated with the next exon start.
            If False, will return the Table keyed by the exon start and annotated with the previous exon stop.
        :param overwrite_temp: Whether to overwrite temporary data.
            If False, will read existing temp data rather than overwriting.
            If True, will overwrite temp data.
        :param freeze: RMC freeze number. Used to name temporary data.
            Default is the enclosing function's `freeze`.
        :return: CDS HT keyed by either exon start or stop position and transcript.
        """
        if fix_missing_start:
            # Reorder HT so that _prev_nonnull returns the next exon start
            # Region starts missing AAs need to get adjusted to use the AA from the next
            # exon start (this will now be from the previous row due to the reorder
            # and prev nonnull scan)
            checkpoint_path = (
                f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_cds_start_fix.ht"
            )
            cds_ht = cds_ht.order_by(
                hl.asc(cds_ht.transcript), hl.desc(cds_ht.exon_start)
            )
            cds_ht = cds_ht.annotate(
                next_exon_start=hl.scan._prev_nonnull(cds_ht.exon_start)
            )
            cds_ht = cds_ht.key_by(cds_ht.exon_stop, cds_ht.transcript)
        else:
            # Reorder HT to ensure that the correct exon stop number is returned
            # (the previous key is interval and transcript)
            # Region stops missing AAs need to get adjusted to use the AA from the
            # previous exon stop
            checkpoint_path = (
                f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_cds_stop_fix.ht"
            )
            cds_ht = cds_ht.order_by("transcript", "exon_stop")
            cds_ht = cds_ht.annotate(
                prev_exon_stop=hl.scan._prev_nonnull(cds_ht.exon_stop)
            )
            cds_ht = cds_ht.key_by(cds_ht.exon_start, cds_ht.transcript)

        cds_ht = cds_ht.checkpoint(
            checkpoint_path,
            _read_if_exists=not overwrite_temp,
            overwrite=overwrite_temp,
        )
        return cds_ht

    # Get relevant exon start and stop positions
    start_fix_ht = _create_exon_position_ht(
        cds_ht=cds_ht,
        fix_missing_start=True,
        overwrite_temp=overwrite_temp,
        freeze=freeze,
    )
    stop_fix_ht = _create_exon_position_ht(
        cds_ht=cds_ht,
        fix_missing_start=False,
        overwrite_temp=overwrite_temp,
        freeze=freeze,
    )
    missing_ht = missing_ht.annotate(
        next_exon_start=hl.or_missing(
            hl.is_missing(missing_ht.start_aa),
            start_fix_ht[
                hl.locus(
                    missing_ht.start_coordinate.contig,
                    missing_ht.start_coordinate.position - 1,
                ),
                missing_ht.transcript,
            ].next_exon_start,
        ),
        prev_exon_stop=hl.or_missing(
            hl.is_missing(missing_ht.stop_aa),
            stop_fix_ht[
                hl.locus(
                    missing_ht.stop_coordinate.contig,
                    missing_ht.stop_coordinate.position + 1,
                ),
                missing_ht.transcript,
            ].prev_exon_stop,
        ),
    )
    missing_ht = missing_ht.annotate(
        start_aa=hl.if_else(
            hl.is_missing(missing_ht.start_aa),
            context_ht[missing_ht.next_exon_start, missing_ht.transcript].ref_aa,
            missing_ht.start_aa,
        ),
        stop_aa=hl.if_else(
            hl.is_missing(missing_ht.stop_aa),
            context_ht[missing_ht.prev_exon_stop, missing_ht.transcript].ref_aa,
            missing_ht.stop_aa,
        ),
    )
    missing_ht = missing_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_region_start_stop_missing_aa_exon_annot.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    ht = ht.annotate(
        start_coordinate=hl.if_else(
            hl.is_missing(ht.start_aa),
            start_fix_ht[
                hl.locus(
                    ht.start_coordinate.contig,
                    ht.start_coordinate.position - 1,
                ),
                ht.transcript,
            ].next_exon_start,
            ht.start_coordinate,
        ),
        stop_coordinate=hl.if_else(
            hl.is_missing(ht.stop_aa),
            stop_fix_ht[
                hl.locus(
                    ht.stop_coordinate.contig,
                    ht.stop_coordinate.position + 1,
                ),
                ht.transcript,
            ].prev_exon_stop,
            ht.stop_coordinate,
        ),
    )
    ht = join_and_fix_aa(ht, missing_ht)
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_rmc_results_all_aa_fix.ht",
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )
    return ht


def check_and_fix_missing_aa(
    ht: hl.Table,
    context_ht: hl.Table,
    overwrite_temp: bool,
    freeze: int = CURRENT_FREEZE,
) -> hl.Table:
    """
    Check for and fix any missing amino acid information in RMC regions HT.

    :param ht: Input Table. Should be RMC regions HT annotated with amino acid
        information for region starts and stops.
    :param context_ht: Table with reference AA identity and number per locus-transcript
        combination in VEP context HT. Keys are ["locus", "transcript"].
    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
    :param freeze: RMC freeze number. Used to name temporary data.
        Default is `CURRENT_FREEZE`.
    :return: Fixed RMC regions HT annotated with amino acid information
        for region starts and stops, including starts and stops that are previously
        missing annotations.
    """

    def _missing_aa_check(ht: hl.Table) -> Union[hl.Table, None]:
        """
        Check input Table for missing amino acid (AA) annotations.

        Function returns Table of rows missing amino acid annotations.

        :param ht: Input Table.
        :return: Table with rows missing AA annotation,
            otherwise None.
        """
        missing_ht = ht.filter(hl.is_missing(ht.start_aa) | hl.is_missing(ht.stop_aa))
        missing_start_or_stop = missing_ht.count()
        if missing_start_or_stop != 0:
            logger.info(
                "%i regions are missing either their stop or start AA!",
                missing_start_or_stop,
            )
            return missing_ht
        return None

    missing_ht = _missing_aa_check(ht)
    if not missing_ht:
        return ht

    # Get CDS start/stops from CDS HT
    transcript_ht = transcript_ref.ht()

    # Annotate whether RMC region is at the beginning or end of the transcript in coordinate space
    # Also add strand annotation from `transcript_ref`
    # NOTE: this section does not work for gnomAD v2 internal RMC results
    # The start and stop positions in the current freeze 7 internal table are
    # transcript start and stop positions, NOT transcript CDS start and end positions
    ht = ht.annotate(**transcript_ht[ht.transcript])
    ht = ht.annotate(
        # NOTE: This is actually the transcript end for transcripts on the negative strand
        is_transcript_start=ht.start_coordinate.position == ht.cds_start,
        is_transcript_stop=ht.stop_coordinate.position == ht.cds_end,
    )
    # NOTE: We adjusted transcript starts and stops that were missing AA annotations for gnomAD v2
    # Some starts and stops had uninformative amino acid information in the VEP context HT:
    # Amino acid was annotated as "X"
    # VEP context HT was created using VEP version 85, GENCODE version 19
    ht = fix_transcript_start_stop_aas(ht, context_ht, overwrite_temp, freeze=freeze)
    ht = fix_region_start_stop_aas(ht, context_ht, overwrite_temp, freeze=freeze)

    # Double check that all rows have defined AA annotations
    missing_ht = _missing_aa_check(ht)
    if missing_ht:
        raise DataException(
            f"{missing_ht.count()} rows still don't have AA annotations! Please double"
            " check."
        )
    return ht


def add_globals_rmc_browser(
    ht: hl.Table,
    extra_transcripts: Set[str] = None,
) -> hl.Table:
    """
    Annotate HT globals with RMC transcript information.

    Function is used when reformatting RMC results for browser release.

    Annotates two structs (each field is a set of transcript IDs, not a count):
        - `transcripts`: Sets across QC-pass transcripts only — all QC-pass transcripts and those with/without evidence of RMC.
        - `all_transcripts`: Sets across all transcripts — all transcripts, those with/without evidence of RMC, outlier
            transcripts (overall, no-exp, and count), and transcripts without evidence of RMC that carry a low coverage
            and/or low mappability constraint gene flag.

    .. note::

        Transcript sets describe only the transcripts a freeze covers: canonical
        transcripts plus `extra_transcripts`. Scoping to canonical here is not
        optional -- the constraint HT contains every protein-coding transcript, so
        using it unscoped would report transcripts that were never searched as
        lacking evidence of RMC, including in the public downloads created by
        `create_rmc_release_downloads`.

    :param HT: Input Table. Should be RMC regions HT annotated with amino acid
        information for region starts and stops.
    :param extra_transcripts: Additional transcripts covered by this freeze on top of
        the canonical transcripts, e.g. the transcripts unique to the MANE Select plus
        clinical set. Assumed to be present in the constraint HT. Default is None.
    :return: RMC regions HT with updated globals annotations.
    """
    # Get all transcripts with evidence of RMC
    rmc_transcripts = hl.literal(ht.aggregate(hl.agg.collect_as_set(ht.transcript)))

    # Derive every constraint-HT transcript set in a single aggregation pass.
    # Outlier transcripts are also split into those missing at least one class of
    # variation ("no_exp" constraint flags) and those with outlier counts of variation,
    # and transcripts flagged for low coverage or low mappability are kept.
    # NOTE: Only the covered set is scoped to canonical here; every other set is scoped
    # by intersecting with it below, so `extra_transcripts` keep their flags
    constraint_sets = get_constraint_transcript_sets(
        {
            "all": {"all_transcripts": True, "filter_to_canonical": True},
            "outlier": {"outlier": True},
            "no_exp_outlier": {"outlier": True, "outlier_class": "no_exp"},
            "count_outlier": {"outlier": True, "outlier_class": "count"},
            "low_coverage": {
                "all_transcripts": True,
                "gene_flag": "low_exome_coverage",
            },
            "low_mappability": {
                "all_transcripts": True,
                "gene_flag": "low_exome_mapping_quality",
            },
        },
    )
    # Get all transcripts covered by this freeze from constraint HT
    all_transcripts = constraint_sets["all"]
    if extra_transcripts:
        all_transcripts = all_transcripts.union(hl.literal(extra_transcripts))

    # Catch a freeze covering non-canonical transcripts that was released without
    # `extra_transcripts`, which would drop those transcripts from the released sets
    # NOTE: This can't catch the case where none of the missing transcripts have RMC
    uncovered_transcripts = hl.eval(rmc_transcripts.difference(all_transcripts))
    if uncovered_transcripts:
        raise DataException(
            f"{len(uncovered_transcripts)} transcripts with RMC results aren't in the"
            f" covered transcript set: {uncovered_transcripts}. Pass them as"
            " `extra_transcripts` if this freeze covers non-canonical transcripts."
        )

    # Restrict every other set to the transcripts this freeze covers
    outlier_transcripts = constraint_sets["outlier"].intersection(all_transcripts)
    no_exp_outlier_transcripts = constraint_sets["no_exp_outlier"].intersection(
        all_transcripts
    )
    count_outlier_transcripts = constraint_sets["count_outlier"].intersection(
        all_transcripts
    )
    low_coverage_transcripts = constraint_sets["low_coverage"].intersection(
        all_transcripts
    )
    low_mappability_transcripts = constraint_sets["low_mappability"].intersection(
        all_transcripts
    )
    flagged_transcripts = low_coverage_transcripts.union(low_mappability_transcripts)
    qc_pass_transcripts = all_transcripts.difference(outlier_transcripts)

    ht = ht.select_globals()
    return ht.annotate_globals(
        transcripts=hl.struct(
            all_transcripts=qc_pass_transcripts,
            rmc_transcripts=rmc_transcripts.difference(outlier_transcripts),
            transcripts_no_rmc=qc_pass_transcripts.difference(rmc_transcripts),
        ),
        all_transcripts=hl.struct(
            all_transcripts=all_transcripts,
            rmc_transcripts=rmc_transcripts,
            transcripts_no_rmc=all_transcripts.difference(rmc_transcripts),
            all_outlier_transcripts=outlier_transcripts,
            no_exp_outlier_transcripts=no_exp_outlier_transcripts,
            count_outlier_transcripts=count_outlier_transcripts,
            transcripts_no_rmc_low_exome_coverage=low_coverage_transcripts.difference(
                rmc_transcripts
            ),
            transcripts_no_rmc_low_exome_mapping_quality=low_mappability_transcripts.difference(
                rmc_transcripts
            ),
            transcripts_no_rmc_with_flag=flagged_transcripts.difference(
                rmc_transcripts
            ),
        ),
    )


def annot_rmc_with_percentile(ht: hl.Table, oe_field: str) -> hl.Table:
    """
    Annotate input HT with missense OE depletion percentile using `mis_oe_percentiles` resource.

    This resource is a list of 100 missense OE values, sorted in ascending order, where the
    index corresponds to the missense OE percentile (index 0 = percentile 1, ...,
    index 99 = percentile 100).

    The annotated percentile is the smallest percentile (index + 1) whose missense OE value
    is larger than or equal to the provided OE. For example, a missense OE of 0.5469 is
    annotated as percentile 7.

    Any OE greater than the largest percentile value is annotated as percentile 100, and a
    warning is logged because this is not expected. Missing OE values are annotated as missing.

    :param ht: Input HT with RMC information.
    :param oe_field: Field name of OE to use for percentile annotation.
    :return: HT with missense OE depletion percentile annotated per RMC region.
    """
    mis_oe_pcts = hl.eval(mis_oe_percentiles.he())
    max_oe = mis_oe_pcts[-1]
    oe = ht[oe_field]

    # Warn if any OE is above the largest percentile value, since this is not expected
    n_above_max = ht.aggregate(hl.agg.count_where(hl.is_defined(oe) & (oe > max_oe)))
    if n_above_max > 0:
        logger.warning(
            "%i row(s) have a missense O/E (%s) > the largest percentile value (%f);"
            " these will be annotated as percentile 100.",
            n_above_max,
            oe_field,
            max_oe,
        )

    # Find the smallest index whose percentile value is larger than or equal to the provided
    # OE. The percentile is that index + 1 (percentiles start at 1).
    match = hl.enumerate(hl.literal(mis_oe_pcts)).find(lambda t: t[1] >= oe)
    return ht.annotate(mis_oe_percentile=hl.if_else(oe > max_oe, 100, match[0] + 1))


# TODO: Consider replacing with `get_exome_coverage_expr` once it has been merged to main
# in gnomad-constraint repo
def get_exomes_an_percent_expr(
    locus_expr: hl.expr.LocusExpression,
    an_expr: hl.expr.ArrayExpression,
    an_globals: hl.expr.StructExpression,
    adj_idx: int = 0,
) -> hl.expr.Int32Expression:
    """
    Get percent of gnomAD exomes samples with a defined genotype at a locus.

    Matches the `AN_percent` exome coverage metric used in the gene constraint
    pipeline.

    :param locus_expr: Locus expression.
    :param an_expr: Allele number array expression from the all sites AN Table.
    :param an_globals: Globals of the all sites AN Table. Must contain `strata_meta`
        and `strata_sample_count` annotations.
    :param adj_idx: Index of allele number array calculated on high quality (adj)
        genotypes across all samples. Default is 0.
    :return: Percent of samples with a defined genotype at the locus.
    """
    sample_count = an_globals.strata_sample_count
    strata_meta = an_globals.strata_meta
    xx_count = sample_count[strata_meta.index({"group": "adj", "sex": "XX"})]
    xy_count = sample_count[strata_meta.index({"group": "adj", "sex": "XY"})]
    # XX samples have two X chromosomes and no Y, and XY samples have one of each
    total_an = (
        hl.case()
        .when(locus_expr.in_x_nonpar(), (xx_count * 2) + xy_count)
        .when(locus_expr.in_y_nonpar(), xy_count)
        .default(sample_count[adj_idx] * 2)
    )
    return hl.int((an_expr[adj_idx] / total_an) * 100)


def create_rmc_coverage_stats(
    overwrite_temp: bool,
    freeze: int = CURRENT_FREEZE,
    overwrite: bool = True,
    an_data_type: str = "exomes",
) -> None:
    """
    Create Table of median gnomAD exome AN percent per RMC region.

    Output Table contains one row per RMC region, with a median calculated over CDS
    sites only. `format_rmc_browser_ht` applies `MIN_EXOMES_AN_PERCENT` to that median
    to flag low coverage regions.

    .. note::

        Transcripts without evidence of RMC are deliberately left out. They have no
        searched regions, and the public gene constraint Table already carries their
        coverage as the gene level `low_exome_coverage` flag, which
        `add_globals_rmc_browser` releases as `transcripts_no_rmc_low_exome_coverage`.

    .. note::

        Regions are keyed on the amino acid annotated coordinates that get released,
        not on the raw `rmc_results` intervals, so coverage describes the region the
        browser actually displays.

    Table is used to flag low coverage regions in `format_rmc_browser_ht`, so this
    function must run after `finalize` and before the browser release step.

    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
    :param freeze: RMC freeze number. Default is `CURRENT_FREEZE`.
    :param overwrite: Whether to overwrite output Table. Default is True.
    :param an_data_type: gnomAD data type used to get all sites AN Table.
        Default is "exomes".
    :return: None; writes Table to resource path.
    """
    logger.info("Getting RMC regions...")
    # NOTE: This adjusts region start and stop coordinates to exon boundaries, so
    # coverage is keyed on the coordinates the browser displays. The checkpoint is
    # freeze scoped, so `format_rmc_browser_ht` reuses it when run on the same freeze
    rmc_ht = get_rmc_regions_aa_ht(freeze, overwrite_temp).select_globals()
    rmc_ht = rmc_ht.key_by(
        interval=hl.interval(
            rmc_ht.start_coordinate,
            rmc_ht.stop_coordinate,
            includes_start=True,
            includes_end=True,
        ),
        transcript=rmc_ht.transcript,
    ).select()

    logger.info("Exploding CDS intervals to loci...")
    transcripts = rmc_ht.aggregate(hl.agg.collect_as_set(rmc_ht.transcript))
    cds_ht = transcript_cds.ht()
    cds_ht = cds_ht.filter(hl.literal(transcripts).contains(cds_ht.transcript))
    cds_ht = explode_intervals_to_loci(cds_ht, interval_field="interval")

    # Annotate each CDS locus with the region it falls in
    # NOTE: Regions are collected per transcript so that this is a key join on
    # transcript rather than an interval join
    regions_by_transcript = rmc_ht.group_by("transcript").aggregate(
        regions=hl.agg.collect(rmc_ht.interval)
    )
    cds_ht = cds_ht.annotate(
        interval=regions_by_transcript[cds_ht.transcript].regions.find(
            lambda region: region.contains(cds_ht.locus)
        )
    )
    cds_ht = cds_ht.filter(hl.is_defined(cds_ht.interval))
    cds_loci_path = f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_rmc_cds_loci.ht"
    cds_ht = cds_ht.checkpoint(
        cds_loci_path,
        _read_if_exists=not overwrite_temp,
        overwrite=overwrite_temp,
    )

    logger.info("Annotating CDS loci with exome AN percent...")
    # Co-partition the all sites AN Table with the CDS loci to make the join efficient
    an_ht = hl.read_table(
        all_sites_an(an_data_type).path,
        _intervals=repartition_for_join(cds_loci_path),
    )
    # NOTE: The all sites AN Table only spans the exome calling intervals, so CDS loci
    # outside them have no row (e.g. 508 chr21 CDS loci across 11 transcripts). Those
    # loci have no exome coverage and are counted as 0%; leaving them missing would
    # drop them from the median (`hl.median` ignores missing values) and overstate
    # coverage for partially covered regions.
    cds_ht = cds_ht.annotate(
        exomes_AN_percent=hl.or_else(
            get_exomes_an_percent_expr(
                cds_ht.locus, an_ht[cds_ht.locus].AN, an_ht.index_globals()
            ),
            0,
        )
    )

    logger.info("Calculating median AN percent per region...")
    cov_ht = cds_ht.group_by("interval", "transcript").aggregate(
        median_exomes_AN_percent=hl.median(hl.agg.collect(cds_ht.exomes_AN_percent))
    )
    # NOTE: Drop globals to keep freezes unionable. The amino acid annotation pulls in
    # `mane_select_version`, and older freezes have no globals
    cov_ht = cov_ht.select_globals()
    cov_ht.write(rmc_coverage_stats_ht.versions[freeze].path, overwrite=overwrite)


def union_freeze_resources(
    resource_names: List[str],
    freezes: List[int],
    output_freeze: int,
    overwrite: bool,
) -> None:
    """
    Union freeze-versioned resources across freezes and write to an output freeze.

    Resource names must be keys of `UNIONABLE_RESOURCES` or `NO_BREAKS_RESOURCE`.

    .. note::

        Transcripts must be disjoint across input freezes, otherwise results for the
        same transcript would be duplicated in the output.

    :param resource_names: Names of resources to union.
    :param freezes: Freeze numbers to union. Must contain at least two freezes.
    :param output_freeze: Freeze number to write unioned resources to.
    :param overwrite: Whether to overwrite output data.
    :return: None; writes resources to output freeze paths.
    """
    valid_names = set(UNIONABLE_RESOURCES) | {NO_BREAKS_RESOURCE}
    unknown_names = set(resource_names) - valid_names
    if unknown_names:
        raise DataException(
            f"Cannot union {unknown_names}! Resource names must be one of"
            f" {valid_names}."
        )
    invalid_freezes = (set(freezes) | {output_freeze}) - set(FREEZES)
    if invalid_freezes:
        raise DataException(
            f"Freeze(s) {invalid_freezes} are not in FREEZES ({FREEZES})!"
        )
    if len(freezes) < 2:
        raise DataException("At least two freezes are required to union!")
    if output_freeze in freezes:
        raise DataException(
            f"Output freeze ({output_freeze}) cannot be one of the freezes being"
            " unioned!"
        )

    def _check_transcripts_disjoint(
        transcript_sets: List[Set[str]], resource_name: str
    ) -> None:
        """
        Check that transcripts don't overlap across freezes.

        :param transcript_sets: Set of transcripts from each freeze.
        :param resource_name: Name of resource being checked.
        :return: None; raises DataException if any transcripts overlap.
        """
        n_transcripts = sum(len(t) for t in transcript_sets)
        n_unique = len(set().union(*transcript_sets))
        if n_unique != n_transcripts:
            raise DataException(
                f"Transcripts overlap across freezes {freezes} for {resource_name}"
                f" ({n_transcripts} transcripts, {n_unique} unique)!"
            )

    for name in resource_names:
        logger.info("Unioning %s across freezes %s...", name, freezes)
        if name == NO_BREAKS_RESOURCE:
            transcript_sets = [
                set(hl.eval(hl.experimental.read_expression(no_breaks_he_path(freeze))))
                for freeze in freezes
            ]
            _check_transcripts_disjoint(transcript_sets, name)
            hl.experimental.write_expression(
                hl.literal(set().union(*transcript_sets)),
                no_breaks_he_path(output_freeze),
                overwrite=overwrite,
            )
            continue

        resource = UNIONABLE_RESOURCES[name]
        hts = [resource.versions[freeze].ht() for freeze in freezes]
        # Globals are taken from the first Table in a union, so check they all match
        table_globals = [hl.eval(ht.index_globals()) for ht in hts]
        if any(g != table_globals[0] for g in table_globals[1:]):
            raise DataException(
                f"Globals don't match across freezes {freezes} for {name}:"
                f" {table_globals}!"
            )
        _check_transcripts_disjoint(
            [ht.aggregate(hl.agg.collect_as_set(ht.transcript)) for ht in hts], name
        )
        ht = hts[0].union(*hts[1:])
        ht.write(resource.versions[output_freeze].path, overwrite=overwrite)


def get_rmc_regions_aa_ht(freeze: int, overwrite_temp: bool) -> hl.Table:
    """
    Get RMC regions with the start and stop coordinates and amino acids that get released.

    `fix_region_start_stop_aas` shifts region starts and stops to exon boundaries, so
    these coordinates differ from the raw intervals in `rmc_results`. Deriving them
    requires the amino acid lookup over the VEP context Table, the most expensive step
    in the pipeline.

    `create_rmc_coverage_stats` needs these coordinates to key coverage on the regions
    the browser displays, and `format_rmc_browser_ht` needs them plus the amino acids,
    so both read this checkpoint rather than running the lookup once each.

    .. warning::

        The checkpoint is keyed on the freeze alone, so rerunning `finalize` leaves it
        holding regions from the superseded RMC results. Pass `overwrite_temp` to the
        steps that follow a rerun.

    :param freeze: RMC freeze number.
    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
    :return: RMC regions HT annotated with released start and stop coordinates and
        amino acids.
    """
    # NOTE: Existence is checked before deriving anything because the annotation runs
    # counts and aggregations eagerly. Passing this Table to `checkpoint` would skip
    # only the write, and its temporary data is deleted sooner than this Table, so the
    # lookup would rerun in full once that data expires
    path = f"{TEMP_PATH_WITH_SLOW_DEL}/freeze{freeze}_rmc_regions_aa.ht"
    if not overwrite_temp and file_exists(path):
        logger.info("Reading existing amino acid annotated RMC regions...")
        return hl.read_table(path)

    ht = rmc_results.versions[freeze].ht()
    ht = ht.annotate(
        start_coordinate=ht.interval.start,
        stop_coordinate=ht.interval.end,
    )
    ht = annot_rmc_with_start_stop_aas(ht, overwrite_temp, freeze=freeze)
    return ht.checkpoint(path, overwrite=True)


def union_rmc_browser_regions(freezes: List[int], output_freeze: int) -> hl.Table:
    """
    Union per region amino acid annotations from browser Tables of multiple freezes.

    Amino acid lookup dominates the browser release, and a freeze that unions others
    covers transcripts those freezes already annotated. This reuses that work.

    .. note::

        Only the amino acid annotations and the region statistics carry over.
        `format_rmc_browser_ht` recomputes everything derived from them, so changes to
        percentile, low coverage, or p-value cutoffs don't leave stale values behind.

    :param freezes: Freezes whose browser Tables to union. Transcripts must be disjoint.
    :param output_freeze: Freeze being released. Checked against `freezes` so a freeze
        can't union itself.
    :return: Table with one row per region, keyed by transcript.
    """
    invalid_freezes = (set(freezes) | {output_freeze}) - set(FREEZES)
    if invalid_freezes:
        raise DataException(
            f"Freeze(s) {invalid_freezes} are not in FREEZES ({FREEZES})!"
        )
    if len(freezes) < 2:
        raise DataException("At least two freezes are required to union!")
    if output_freeze in freezes:
        raise DataException(
            f"Output freeze ({output_freeze}) cannot be one of the freezes being"
            " unioned!"
        )

    hts = []
    for freeze in freezes:
        ht = rmc_browser.versions[freeze].ht().select_globals()
        ht = ht.explode("regions")
        hts.append(
            ht.select(
                start_coordinate=ht.regions.start_coordinate,
                stop_coordinate=ht.regions.stop_coordinate,
                start_aa=ht.regions.start_aa,
                stop_aa=ht.regions.stop_aa,
                section_obs=ht.regions.obs,
                section_exp=ht.regions.exp,
                section_chisq=ht.regions.chisq,
            )
        )
    transcript_sets = [ht.aggregate(hl.agg.collect_as_set(ht.transcript)) for ht in hts]
    n_transcripts = sum(len(t) for t in transcript_sets)
    if len(set().union(*transcript_sets)) != n_transcripts:
        raise DataException(
            f"Transcripts overlap across browser Tables for freezes {freezes}!"
        )
    union_ht = hts[0].union(*hts[1:])

    # Check that all expected transcripts made it into the unioned Table
    expected_transcripts = set().union(*transcript_sets)
    unioned_transcripts = union_ht.aggregate(hl.agg.collect_as_set(union_ht.transcript))
    missing_transcripts = expected_transcripts - unioned_transcripts

    if missing_transcripts:
        # Converting to a list and slicing to avoid blowing up the error message if there are many
        missing_sample = list(missing_transcripts)[:10]
        raise DataException(
            f"The unioned Table is missing {len(missing_transcripts)} transcripts! "
            f"Missing transcripts include: {missing_sample}"
        )

    return union_ht


def format_rmc_browser_ht(
    freeze: int,
    overwrite_temp: bool,
    extra_transcripts: Set[str] = None,
    union_freezes: List[int] = None,
) -> None:
    """
    Reformat annotations in input HT for release.

    This reformatting is necessary to load data into the gnomAD browser.

    Desired schema:
    ----------------------------------------
    Global fields:
        'transcripts': struct {
            'all_transcripts': set<str>
            'rmc_transcripts': set<str>
            'transcripts_no_rmc': set<str>
        }
        'all_transcripts': struct {
            'all_transcripts': set<str>
            'rmc_transcripts': set<str>
            'transcripts_no_rmc': set<str>
            'all_outlier_transcripts': set<str>
            'no_exp_outlier_transcripts': set<str>
            'count_outlier_transcripts': set<str>
            'transcripts_no_rmc_low_exome_coverage': set<str>
            'transcripts_no_rmc_low_exome_mapping_quality': set<str>
            'transcripts_no_rmc_with_flag': set<str>
        }
    ----------------------------------------
    Row fields:
        'transcript': str
        'regions': array<struct {
            start_coordinate: locus<GRCh38>,
            stop_coordinate: locus<GRCh38>,
            start_aa: str,
            stop_aa: str,
            obs: int64,
            exp: float64,
            oe: float64,
            chisq: float64,
            p: float64,
            low_coverage: bool,
            no_color: bool,
            percentile: int32,
        }>
    ----------------------------------------
    Key: ['transcript']
    ----------------------------------------

    :param freeze: RMC data freeze number.
    :param overwrite_temp: Whether to overwrite temporary data.
        If False, will read existing temp data rather than overwriting.
        If True, will overwrite temp data.
        Not applicable when `union_freezes` is True.
    :param extra_transcripts: Additional transcripts covered by this freeze on top of
        the canonical transcripts, e.g. the transcripts unique to the MANE Select plus
        clinical set. Used to annotate globals. Default is None.
    :param union_freezes: Freezes whose browser Tables hold the amino acid annotations
        for this freeze's transcripts. If set, function reuses those annotations instead
        of looking amino acids up again. Default is None.
    :return: None; writes Table with desired schema to resource path.
    """
    cov_ht = rmc_coverage_stats_ht.versions[freeze].ht()

    if union_freezes:
        ht = union_rmc_browser_regions(union_freezes, freeze)
    else:
        # Annotate adjusted start and stop coordinates and amino acids per region
        ht = get_rmc_regions_aa_ht(freeze, overwrite_temp)

    # Annotate low coverage flag per region using coverage stats
    # NOTE: Coverage HT is keyed on the amino acid annotated coordinates released in
    # the browser HT, not on raw RMC region intervals
    cov_ht = cov_ht.key_by("interval", "transcript")
    ht = ht.annotate(
        low_coverage=cov_ht[
            hl.interval(
                ht.start_coordinate,
                ht.stop_coordinate,
                includes_start=True,
                includes_end=True,
            ),
            ht.transcript,
        ].median_exomes_AN_percent
        < MIN_EXOMES_AN_PERCENT
    )
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/freeze{freeze}_rmc_aa_cov_annot.ht", overwrite=True
    )
    cov_def_check = ht.aggregate(hl.agg.count_where(hl.is_missing(ht.low_coverage)))
    if cov_def_check != 0:
        raise DataException(
            f"{cov_def_check} regions are missing coverage information after join!"
            " Please double check."
        )

    # Remove missense O/E cap of 1 and add percentile
    # (Missense O/E capped for RMC search, but
    # it shouldn't be capped when displayed in the browser)
    ht = ht.annotate(section_oe=ht.section_obs / ht.section_exp)
    ht = annot_rmc_with_percentile(ht, "section_oe")

    # Convert chi square to p-value
    ht = ht.annotate(section_p_value=hl.pchisqtail(ht.section_chisq, 1))

    # Add region struct
    ht = ht.annotate(
        region=hl.struct(
            start_coordinate=ht.start_coordinate,
            stop_coordinate=ht.stop_coordinate,
            start_aa=ht.start_aa,
            stop_aa=ht.stop_aa,
            obs=ht.section_obs,
            exp=ht.section_exp,
            oe=ht.section_oe,
            chisq=ht.section_chisq,
            p=ht.section_p_value,
            low_coverage=ht.low_coverage,
            percentile=ht.mis_oe_percentile,
        )
    )
    ht = ht.annotate(
        region=ht.region.annotate(
            no_color=(ht.region.p > P_VALUE) | ht.region.low_coverage
        )
    )

    # Group Table by transcript
    ht = ht.group_by("transcript").aggregate(regions=hl.agg.collect(ht.region))

    # Annotate globals and write
    ht = add_globals_rmc_browser(ht, extra_transcripts)
    ht.write(rmc_browser.versions[freeze].path, overwrite=True)


def create_rmc_release_downloads(
    freeze: int,
    overwrite: bool,
    gencode_version: str = GENCODE_VERSION,
    vep_version: str = VEP_VERSION,
) -> None:
    """
    Create downloadable files to be publicly released on the gnomAD browser.

    Function adds gene IDs to RMC HT and exports RMC results to TSVs for release.

    The two TSV types are:
    - TSV with region results for transcripts that had evidence of RMC
    - TSV listing all transcripts that were searched for but did not have evidence of RMC

    .. warning::

        No pipeline subcommand calls this function, and it does not run as written:
        `transcripts_no_rmc` is a field of the `transcripts` and `all_transcripts`
        global structs, not a top-level global, so reading it raises AttributeError.

        Reviving this step means choosing which set the public no-RMC TSV should list:
        `transcripts.transcripts_no_rmc` (QC pass only) or
        `all_transcripts.transcripts_no_rmc` (includes outliers). The
        `transcripts_no_rmc_low_exome_coverage` and `transcripts_no_rmc_with_flag`
        globals qualify that list further.

    .. note::

        - Function assumes the following fields exist in `regions` struct on `rmc_browser.ht()`:
            - start_coordinate
            - stop_coordinate
            - start_aa
            - stop_aa
            - obs
            - exp
            - oe
            - chisq
            - p
        - Function assumes the following fields exist on the gene constraint HT:
            - obs_mis
            - exp_mis
            - oe_mis
            - mis_z

    :param freeze: RMC data freeze number.
    :param overwrite: Whether to overwrite RMC download HT.
    :param gencode_version: Version of GENCODE used to annotate variants.
        Default is `GENCODE_VERSION`.
    :param vep_version: Version of VEP used to annotate variants.
        Default is `VEP_VERSION`.
    :return: None; writes TSVs to resource paths.
    """

    def _annotate_gene_ids(ht: hl.Table) -> hl.Table:
        """
        Annotate input HT with GENCODE gene information using `transcript_ref`.

        .. note::

            Assumes input HT is annotated with transcript information
            (assumes `ht.transcript` exists).

        :param ht: Input HT containing transcripts to be annotated.
        :return: HT with gene IDs and names annotated.
        """
        transcript_ref_ht = transcript_ref.ht()
        return ht.annotate(
            gene_name=transcript_ref_ht[ht.transcript].gencode_symbol,
            gene_id=transcript_ref_ht[ht.transcript].gene_id,
        )

    logger.info("Preparing browser-reformatted HT for release...")
    ht = rmc_browser.versions[freeze].ht()
    # Add gene IDs from `transcript_ref` resource
    ht = _annotate_gene_ids(ht)
    # Add GENCODE and VEP versions to globals
    ht = ht.annotate_globals(gencode_version=gencode_version, vep_version=vep_version)
    ht = ht.checkpoint(
        rmc_downloads_resource_paths(get_ht_path=True, freeze=freeze),
        overwrite=overwrite,
        _read_if_exists=not overwrite,
    )

    # Get transcripts that were searched for but had no evidence of RMC
    transcripts_no_rmc = hl.eval(ht.transcripts_no_rmc)
    # Filter gene constraint results to keep only transcripts without evidence of RMC
    gene_constraint_ht = constraint_ht.ht().select_globals().key_by("transcript")
    gene_constraint_ht = gene_constraint_ht.filter(
        hl.literal(transcripts_no_rmc).contains(gene_constraint_ht.transcript)
    )
    gene_constraint_ht = _annotate_gene_ids(gene_constraint_ht)
    gene_constraint_ht = gene_constraint_ht.select(
        "gene_name",
        "gene_id",
        obs=gene_constraint_ht.obs_mis,
        exp=gene_constraint_ht.exp_mis,
        oe=gene_constraint_ht.oe_mis,
        z_score=gene_constraint_ht.mis_z,
    )
    # Export to TSV
    gene_constraint_ht.export(
        rmc_downloads_resource_paths(get_ht_path=False, has_rmc=False, freeze=freeze)
    )

    # Drop globals and explode nested struct to flatten results for TSV export
    ht = ht.select_globals()
    ht = ht.explode("regions")
    # Unnest annotations from region struct to make TSV header more pleasant
    # (Avoid column headers like `regions.start_coordinate`)
    ht = ht.transmute(**ht.regions)
    # Also rename `p` to `p_value` since there are no name conflicts in the TSV
    # (HT has conflict between row and global annotations)
    ht = ht.transmute(p_value=ht.p)
    # Export to TSV
    ht.export(
        rmc_downloads_resource_paths(get_ht_path=False, has_rmc=True, freeze=freeze)
    )


def check_for_overlapping_intervals(interval_ht: hl.Table, coord_ht: hl.Table) -> None:
    """
    Check for overlapping regions/intervals within the same transcript.

    :param interval_ht: RMC HT keyed by RMC interval.
    :param coord_ht: RMC HT keyed by either RMC interval start or end coordinate.
    :return: None
    """
    coord_ht = coord_ht.annotate(
        interval_matches=interval_ht.index(coord_ht.locus, all_matches=True),
    )
    coord_ht = coord_ht.filter(hl.len(coord_ht.interval_matches) > 1)
    coord_ht = coord_ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/rmc_coord_check.ht", overwrite=True
    )

    # Keep only rows where start coordinate was found in two intervals **in the same transcript**
    coord_ht = coord_ht.annotate(
        interval_matches=coord_ht.interval_matches.filter(
            lambda x: x.transcript == coord_ht.transcript
        )
    )
    coord_ht = coord_ht.filter(hl.len(coord_ht.interval_matches) > 1)
    n_overlap = coord_ht.count()
    if n_overlap > 0:
        coord_ht.show()
        impacted_transcripts = coord_ht.aggregate(
            hl.agg.collect_as_set(coord_ht.transcript)
        )
        logger.warning(
            "Number of transcripts with overlapping regions: %i",
            len(impacted_transcripts),
        )
        logger.warning("Transcripts with overlapping regions: %s", impacted_transcripts)


def import_tsv_and_agg_transcripts(tsv_path: str) -> Set[str]:
    """
    Import TSV from specified path and aggregate transcripts present in TSV.

    .. note ::

        Function assumes TSV has a header and that the header contains the field 'transcript'.

    :param tsv_path: Path from which to import TSV.
    :return: Set of transcripts present in TSV.
    """
    ht = hl.import_table(tsv_path)
    return ht.aggregate(hl.agg.collect_as_set(ht.transcript))


def validate_rmc_release_downloads(freeze: int) -> None:
    """
    Run validity checks on RMC downloadable files.

    Function checks that:
        - There are no overlapping intervals within transcripts
        - Transcript set in RMC TSV matches transcript set in RMC HT
        - Transcript set in no-RMC TSV has no matches with transcript set in RMC HT

    .. note ::

        - Function assumes RMC HT is annotated with an array of struct called `regions`
        - Function assumes RMC HT is keyed by `transcript`

    :param freeze: RMC data freeze number.
    :return: None.
    """
    logger.info("Checking RMC HT...")
    ht = hl.read_table(rmc_downloads_resource_paths(get_ht_path=True, freeze=freeze))

    # Drop unnecessary fields from public RMC release
    ht = ht.select("regions").explode("regions")
    ht = ht.select(
        interval=hl.interval(
            ht.regions.start_coordinate, ht.regions.stop_coordinate, includes_end=True
        ),
        start_coordinate=ht.regions.start_coordinate,
        stop_coordinate=ht.regions.stop_coordinate,
    )

    # Key one HT by interval, one by start coordinate, and one by end coordinate
    ht = ht.key_by("interval")
    start_ht = ht.key_by(locus=ht.start_coordinate)
    end_ht = ht.key_by(locus=ht.stop_coordinate)

    logger.info("Checking for overlapping intervals...")
    logger.info("Checking if any start coordinates overlap more than 1 interval...")
    check_for_overlapping_intervals(ht, start_ht)
    logger.info("Checking if any end coordinates overlap more than 1 interval...")
    check_for_overlapping_intervals(ht, end_ht)

    logger.info("Checking transcript sets between TSVs and HT...")
    rmc_ht_transcripts = ht.aggregate(hl.agg.collect_as_set(ht.transcript))
    rmc_tsv_transcripts = import_tsv_and_agg_transcripts(
        rmc_downloads_resource_paths(get_ht_path=False, has_rmc=True, freeze=freeze)
    )
    rmc_transcripts_diff = rmc_tsv_transcripts.difference(rmc_ht_transcripts).union(
        rmc_ht_transcripts.difference(rmc_tsv_transcripts)
    )
    if len(rmc_transcripts_diff) != 0:
        logger.warning(
            "%i transcripts are different between the RMC HT and TSV!",
            len(rmc_transcripts_diff),
        )
        logger.warning("Transcripts with differences: %s", rmc_transcripts_diff)

    no_rmc_transcripts = import_tsv_and_agg_transcripts(
        rmc_downloads_resource_paths(get_ht_path=False, has_rmc=False, freeze=freeze)
    )
    no_rmc_overlap = no_rmc_transcripts.intersection(rmc_ht_transcripts)
    if len(no_rmc_overlap) != 0:
        logger.warning(
            "%i transcripts are present in both RMC HT and no RMC TSV!", no_rmc_overlap
        )

    logger.info("Validity checks complete -- please assess output above!")


def check_loci_existence(ht1: hl.Table, ht2: hl.Table, annot_str: str) -> hl.Table:
    """
    Check if loci from `ht1` are present in `ht2`.

    Annotate `ht1` with int showing whether locus is present in `ht2`.
    Annotation will be "0" if locus isn't present in `ht2` and "1" if locus is present.

    :param ht1: Table to be annotated.
    :para ht2: Table to check for loci from `ht1`.
    :param str annot_str: Name of annotation to be added to `ht1` designating whether locus is present in `ht2`.
    :return: Annotated version of `ht1`.
    """
    return ht1.annotate(**{f"{annot_str}": hl.int(hl.is_defined(ht2[ht1.locus]))})


def get_oe_bins(ht: hl.Table) -> None:
    """
    Group RMC results HT by obs/exp (OE) bin and annotate.

    Add the following annotations:
        - Proportion coding base pairs
        - Proportion de novo missense from controls/cases
        - Proportion ClinVar pathogenic/likely pathogenic missense variants in haploinsufficient genes.

    Assumes input Table is annotated with the following annotations:
        - `section_start`: Start position for transcript subsection
        - `section_end`: End position for transcript subsection
        - `section_obs`: Number of observed missense variants within transcript subsection
        - `section_exp`: Proportion of expected missense variants within transcript subsection
        - `section_oe`: Observed/expected missense variation ratio within transcript subsection

    :param hl.Table ht: Input Table containing all breaks results.
    :return: None; writes TSV with OE bins + annotations to `oe_bin_counts_tsv` resource path.
    """
    logger.info("Reading in ClinVar, de novo missense, and transcript HTs...")
    if not file_exists(clinvar_plp_mis_haplo.path):
        import_clinvar(overwrite=True)
    if not file_exists(ndd_de_novo.path):
        import_de_novo_variants(overwrite=True)

    clinvar_ht = clinvar_plp_mis_haplo.ht()
    dn_ht = ndd_de_novo.ht()
    transcript_ht = transcript_ref.ht()

    # Split de novo HT into two HTs -- one for controls and one for cases
    dn_controls_ht = dn_ht.filter(dn_ht.case_control == "control")
    dn_case_ht = dn_ht.filter(dn_ht.case_control != "control")

    # Get total number of coding base pairs, also ClinVar and DNM variants
    # TODO: use exon field in gene model HT to get only coding bases (rather than using transcript end - start)
    transcript_ht = transcript_ht.annotate(
        bp=transcript_ht.cds_end - transcript_ht.cds_start
    )
    total_bp = transcript_ht.aggregate(hl.agg.sum(transcript_ht.bp))
    total_clinvar = clinvar_ht.count()
    total_control = dn_controls_ht.count()
    total_case = dn_case_ht.count()

    # Annotate with control and case DNM, ClinVar P/LP variants,
    ht = check_loci_existence(ht, dn_controls_ht, "dnm_controls")
    ht = check_loci_existence(ht, dn_case_ht, "dnm_cases")
    ht = check_loci_existence(ht, clinvar_ht, "clinvar_path")
    ht = ht.annotate(
        oe_bin=hl.case()
        .when(ht.section_oe <= 0.2, "0-0.2")
        .when((ht.section_oe > 0.2) & (ht.section_oe <= 0.4), "0.2-0.4")
        .when((ht.section_oe > 0.4) & (ht.section_oe <= 0.6), "0.4-0.6")
        .when((ht.section_oe > 0.6) & (ht.section_oe <= 0.8), "0.6-0.8")
        .default("0.8-1.0")
    )
    # Checkpoint HT here because it becomes a couple tables below
    ht = ht.checkpoint(f"{TEMP_PATH}/breaks_oe_bin.ht", overwrite=True)

    # Group HT by section to get number of base pairs per section
    # Need to group by to avoid overcounting
    group_ht = ht.group_by("section").aggregate(
        start=hl.agg.take(ht.section_start, 1)[0],
        end=hl.agg.take(ht.section_end, 1)[0],
        obs=hl.agg.take(ht.section_obs, 1)[0],
        exp=hl.agg.take(ht.section_exp, 1)[0],
        chisq=hl.agg.take(ht.section_chisq, 1)[0],
        oe=hl.agg.take(ht.section_oe, 1)[0],
        oe_bin=hl.agg.take(ht.oe_bin, 1)[0],
    )
    group_ht = group_ht.checkpoint(f"{TEMP_PATH}/sections.ht", overwrite=True)
    group_ht = group_ht.annotate(bp=group_ht.end - group_ht.start)
    group_ht = group_ht.group_by("oe_bin").aggregate(bp_sum=hl.agg.sum(group_ht.bp))

    # Group HT
    assess_ht = ht.group_by("oe_bin").aggregate(
        dnm_controls=hl.agg.sum(ht.dnm_controls),
        dnm_case=hl.agg.sum(ht.dnm_cases),
        clinvar=hl.agg.sum(ht.clinvar_path),
    )
    assess_ht_count = assess_ht.count()
    if assess_ht_count != 5:
        raise DataException(
            f"Expected 5 OE bins but found {assess_ht_count}. Please double check and"
            " rerun!"
        )

    logger.info("Reformatting annotations on assessment HT to be proportions...")
    assess_ht = assess_ht.annotate(bp=group_ht[assess_ht.key])
    assess_ht = assess_ht.transmute(
        bp=assess_ht.bp / total_bp,
        controls=assess_ht.dnm_controls / total_control,
        case=assess_ht.dnm_case / total_case,
        clinvar=assess_ht.clinvar / total_clinvar,
    )
    # Add a show to double check HT
    assess_ht.show()

    logger.info("Exporting assessment HT (in preparation for plotting)...")
    assess_ht.export(oe_bin_counts_tsv)


def constraint_flag_expr(
    obs_syn_expr: hl.expr.Int64Expression,
    obs_mis_expr: hl.expr.Int64Expression,
    obs_lof_expr: hl.expr.Int64Expression,
    exp_syn_expr: hl.expr.Float64Expression,
    exp_mis_expr: hl.expr.Float64Expression,
    exp_lof_expr: hl.expr.Float64Expression,
    raw_syn_z_expr: hl.expr.Float64Expression,
    raw_mis_z_expr: hl.expr.Float64Expression,
    raw_lof_z_expr: hl.expr.Float64Expression,
) -> hl.expr.StructExpression:
    """
    Return struct with constraint flags.

    Flags are designed to mark outlier transcripts, and explanation of constraint flags is in the gnomAD browser FAQ:
    https://gnomad.broadinstitute.org/faq#why-are-constraint-metrics-missing-for-this-gene-or-annotated-with-a-note

    :param obs_syn_expr: Expression containing number of observed synonymous variants in gnomAD.
    :param obs_mis_expr: Expression containing number of observed missense variants in gnomAD.
    :param obs_lof_expr: Expression containing number of observed loss-of-function (LoF) variants in gnomAD.
    :param exp_syn_expr: Expression containing number of expected synonymous variants.
    :param exp_mis_expr: Expression containing number of expected missense variants.
    :param exp_lof_expr: Expression containing number of expected LoF variants.
    :param raw_syn_z_expr: Expression containing number of Z score for synonymous variants.
    :param raw_mis_z_expr: Expression containing number of Z score for missense variants.
    :param raw_lof_z_expr: Expression containing number of Z score for LoF variants.
    :return: StructExpression containing constraint flags.
    """
    return hl.struct(
        no_variants=(
            hl.or_else(obs_syn_expr, 0)
            + hl.or_else(obs_mis_expr, 0)
            + hl.or_else(obs_lof_expr, 0)
        )
        == 0,
        no_exp_syn=exp_syn_expr == 0,
        no_exp_mis=exp_mis_expr == 0,
        no_exp_lof=exp_lof_expr == 0,
        syn_outlier=hl.abs(raw_syn_z_expr) > 5,
        mis_too_many=raw_mis_z_expr < -5,
        lof_too_many=raw_lof_z_expr < -5,
    )
