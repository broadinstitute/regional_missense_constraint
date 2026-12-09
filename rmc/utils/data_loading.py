"""Utilities for loading resource data."""

import gzip
import io
import logging
import re
from typing import Dict, List, Set

import hail as hl
import hailtop.fs as hfs
from gnomad.resources.resource_utils import DataException
from gnomad.utils.file_utils import check_file_exists_raise_error, file_exists
from gnomad.utils.filtering import filter_to_clinvar_pathogenic
from gnomad.utils.liftover import default_lift_data

from rmc.resources.basics import TEMP_PATH_WITH_FAST_DEL
from rmc.resources.reference_data import (
    GENCODE_GTF_PATH,
    autism_de_novo_2022_tsv_path,
    clinvar,
    clinvar_plp_mis_haplo,
    clinvar_plp_mis_triplo,
    dosage_ht,
    dosage_tsv_path,
    gene_model,
    haplo_genes_path,
    mane_plus_clinical_transcripts_path,
    ndd_de_novo,
    ndd_de_novo_2020_tsv_path,
    transcript_cds,
    transcript_ref,
    triplo_genes_path,
)
from rmc.resources.resource_utils import CURRENT_BUILD, MISSENSE

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("data_loading_utils")
logger.setLevel(logging.INFO)

####################################################################################
## Transcript utils
####################################################################################
TRANSCRIPT_ID_REGEX = re.compile(r'transcript_id "([^".]+)')
"""
Regex capturing the unversioned transcript ID from a GENCODE GTF attribute string.
"""


def get_gencode_transcript_tags(
    gtf_path: str = GENCODE_GTF_PATH,
    protein_coding_only: bool = True,
) -> Dict[str, Dict[str, bool]]:
    """
    Get MANE and canonical tags per transcript from GENCODE GTF.

    .. note::

        - `hl.experimental.import_gtf` parses the attribute column into a dict, which
            keeps only the last of GENCODE's repeated `tag` attributes, so the
            attribute string is parsed directly here.
        - Transcript IDs are unversioned, and chrY PAR copies (IDs ending in
            '_PAR_Y') are skipped, to match transcript IDs used elsewhere in the
            pipeline.
        - The VEP context HT also has `mane_select` and `mane_plus_clinical` fields
            on `transcript_consequences`, but GENCODE is used here so that the
            transcript set doesn't depend on the VEP annotation.

    :param gtf_path: Path to GENCODE GTF. Default is `GENCODE_GTF_PATH`.
    :param protein_coding_only: Whether to keep only protein-coding transcripts.
        Default is True.
    :return: Dict of transcript ID to MANE Select, MANE Plus Clinical, and Ensembl
        canonical tag status.
    """
    logger.info("Reading GENCODE GTF from %s...", gtf_path)
    transcripts = {}
    # `hfs.open` reads the remote file but doesn't decompress (transparent
    # decompression in `hl.hadoop_open` is deprecated as of hail 0.2.137), so the
    # gzip stream is decoded here. Avoiding `hl.hadoop_open` also keeps this parse
    # pure Python, i.e. runnable without a JVM.
    # NOTE: The compressed bytes are buffered because the GTF is bgzipped (a series of
    # gzip members), and decompressing straight from the remote stream makes gzip probe
    # for another member at every member boundary, logging an aiohttp EOF warning per
    # probe. Only the compressed file is held in memory; lines are still streamed.
    with hfs.open(gtf_path, "rb") as f:
        raw = io.BytesIO(f.read())
    with gzip.GzipFile(fileobj=raw) as g:
        for raw_line in g:
            line = raw_line.decode("utf-8")
            if line.startswith("#"):
                continue
            # GTF fields: seqname, source, feature, start, end, score, strand,
            # frame, attribute
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "transcript":
                continue
            attributes = fields[8]
            if protein_coding_only and (
                'transcript_type "protein_coding"' not in attributes
            ):
                continue
            if "_PAR_Y" in attributes:
                continue
            transcripts[TRANSCRIPT_ID_REGEX.search(attributes).group(1)] = {
                "mane_select": 'tag "MANE_Select"' in attributes,
                "mane_plus_clinical": 'tag "MANE_Plus_Clinical"' in attributes,
                "canonical": 'tag "Ensembl_canonical"' in attributes,
            }
    logger.info("Parsed %i transcripts from GTF", len(transcripts))
    return transcripts


def get_mane_plus_clinical_transcripts(
    gtf_path: str = GENCODE_GTF_PATH,
    unique_only: bool = True,
) -> Set[str]:
    """
    Get MANE Plus Clinical transcripts from GENCODE GTF.

    :param gtf_path: Path to GENCODE GTF. Default is `GENCODE_GTF_PATH`.
    :param unique_only: Whether to keep only transcripts not searched in the freeze 2
        run, i.e. transcripts that aren't Ensembl canonical. Default is True.
    :return: Set of unversioned Ensembl transcript IDs.
    """
    transcripts = get_gencode_transcript_tags(gtf_path)

    # NOTE: repo assumes all MANE Select transcripts are canonical in GENCODE v39
    mane_not_canonical = {
        t for t, v in transcripts.items() if v["mane_select"] and not v["canonical"]
    }
    if mane_not_canonical:
        logger.warning(
            "%i MANE Select transcripts aren't Ensembl canonical -- please double"
            " check!",
            len(mane_not_canonical),
        )

    keep = {t for t, v in transcripts.items() if v["mane_plus_clinical"]}
    logger.info("Found %i MANE Plus Clinical transcripts", len(keep))
    if unique_only:
        # NOTE: `create_constraint_prep_ht` gates the freeze 2 run on `canonical` only
        keep = {t for t in keep if not transcripts[t]["canonical"]}
        logger.info("Kept %i transcripts that aren't Ensembl canonical", len(keep))
    return keep


def create_mane_plus_clinical_he(
    overwrite: bool,
    gtf_path: str = GENCODE_GTF_PATH,
) -> None:
    """
    Write HailExpression of transcripts unique to the MANE Select plus clinical set.

    :param overwrite: Whether to overwrite output HailExpression if it exists.
    :param gtf_path: Path to GENCODE GTF. Default is `GENCODE_GTF_PATH`.
    :return: None; writes HailExpression to resource path.
    """
    transcripts = get_mane_plus_clinical_transcripts(gtf_path)
    hl.experimental.write_expression(
        hl.literal(transcripts),
        mane_plus_clinical_transcripts_path,
        overwrite=overwrite,
    )


def create_transcript_cds(
    ht: hl.Table,
    build: str = CURRENT_BUILD,
    keep_canonical_annotation: bool = False,
) -> None:
    """
    Create transcript reference Table with CDS annotations.

    .. note ::

        - This function was written to create the GRCh38 Table only;
            the GRCh37 HT was created using code in a notebook.
        - Assumes `preferred_transcript_id` is present in input HT
            if `keep_canonical_annotation` is True.

    :param ht: Filtered gene model Table.
    :param build: Reference genome build. Default is CURRENT_BUILD.
    :return: None; writes Table to resource path.
    """
    ht = ht.transmute(
        interval=hl.parse_locus_interval(
            hl.format(
                "[%s:%s-%s]",
                ht.chrom,
                ht.exons.start,
                ht.exons.stop,
            ),
            reference_genome=build,
        )
    )
    keep_annotations = ["preferred_transcript_id"] if keep_canonical_annotation else []
    ht = ht.key_by("interval", "transcript").select(*keep_annotations)
    ht.write(transcript_cds.versions[build].path, overwrite=True)


def get_start_end_coords(ht: hl.Table, overwrite: bool = True) -> hl.Table:
    """
    Get overall and CDS start/end coordinates for each transcript.

    Function also gets coordinates of each CDS interval and optionally creates
    `transcript_cds` resource.

    :param ht: Filtered gene model Table.
    :param overwrite: Whether to overwrite `transcript_cds` resource.
    :return: Table with transcript and CDS start/end coordinates.
    """
    # Drop unnecessary annotations
    ht = ht.select("chrom", "start", "stop", "exons")

    # Explode exon annotation to get CDS intervals
    ht = ht.explode("exons")
    ht = ht.filter(ht.exons.feature_type == "CDS")

    if not file_exists(transcript_cds.versions[CURRENT_BUILD].path) or overwrite:
        # Create `transcript_cds` resource with filtered table
        create_transcript_cds(ht)

    if not overwrite:
        logger.warning("Overwrite is False; skipping CDS interval creation...")

    # Group by transcript and aggregate start/end coordinates
    ht = ht.group_by("transcript").aggregate(
        transcript_start=hl.agg.take(ht.start, 1)[0],
        transcript_end=hl.agg.take(ht.stop, 1)[0],
        cds_start=hl.agg.min(ht.exons.start),
        cds_end=hl.agg.max(ht.exons.stop),
    )
    ht = ht.checkpoint(
        f"{TEMP_PATH_WITH_FAST_DEL}/transcript_coords.ht", overwrite=True
    )
    return ht


def create_transcript_ref(
    build: str = CURRENT_BUILD,
    start_annotations: List[str] = [
        "chrom",
        "start",
        "stop",
        "strand",
        "exons",
        "gene_id",
        "gencode_symbol",
        "hgnc_symbol",
        "transcript_version",
    ],
    final_annotations: List[str] = [
        "chrom",
        "transcript_start",
        "transcript_end",
        "cds_start",
        "cds_end",
        "strand",
        "gene_id",
        "gencode_symbol",
        "hgnc_symbol",
        "transcript_version",
    ],
    overwrite: bool = True,
    filter_to_canonical: bool = False,
) -> None:
    """
    Create transcript reference Table.

    Function also optionally creates `transcript_cds` resource.

    .. note ::

        - This function was written to create the GRCh38 Table only;
            the GRCh37 HT was created using code in a notebook.
        - Assumes all `annotations` (except `hgnc_symbol` and `transcript_version`)
            are present in gene model HT.
        - If `filter_to_canonical` is False, `transcript_ref` will contain all transcripts
            and will have an additional annotation (`is_preferred_transcript`) to track
            whether transcript ID is browser preferred ID (MANE select transcript ID
            where that exists, otherwise canonical transcript ID).

    :param build: Reference genome build. Default is CURRENT_BUILD.
    :param start_annotations: List of non-keyed annotations to select from gene model Table.
        Default is ["chrom", "start", "stop", "strand", "exons", "gencode_symbol", "hgnc_symbol", "transcript_version"].
    :param final_annotations: List of non-keyed annotations to keep in final Table.
        Default is ["chrom", "transcript_start", "transcript_end", "cds_start", "cds_end", "strand", "gene_id", "gencode_symbol", "hgnc_symbol", "transcript_version"].
    :param overwrite: Whether to overwrite `transcript_cds` resource. Default is True.
    :param filter_to_canonical: Whether to filter to canonical transcripts only.
        Applies to both `transcript_ref` and `transcript_cds` resources. Default is False.
    :return: None; writes Table to resource path.
    """
    ht = gene_model.versions[build].ht()

    # Remove chrM and transcripts without preferred transcript ID
    # (transcript field displayed on the browser)
    # There are 111 transcripts without defined preferred transcript ID,
    # 37 of which are on chrM
    ht = ht.filter(~ht.chrom.contains("M") & hl.is_defined(ht.preferred_transcript_id))

    if filter_to_canonical:
        # Key by preferred transcript ID (MANE select or canonical)
        # NOTE: All MANE select transcripts in VEP105/GENCODE39 are canonical
        # (but not all canonical are MANE select)
        ht = ht.key_by(transcript=ht.preferred_transcript_id)

        ht = ht.transmute(
            transcripts=ht.transcripts.filter(
                lambda x: x.transcript_id == ht.transcript
            ),
        )
        transcript_len_check = ht.aggregate(
            hl.agg.count_where(hl.len(ht.transcripts) != 1)
        )
        if transcript_len_check > 0:
            raise DataException(
                "Transcript array length is not equal to 1 for"
                f" {transcript_len_check} rows. Please double check!",
            )

        # Filter transcript row annotation to canonical transcripts
        ht = ht.annotate(
            exons=ht.transcripts[0].exons,
            transcript_version=ht.transcripts[0].transcript_version,
            chrom=ht.transcripts[0].chrom,
        )
    else:
        # Add additional boolean to track whether transcript ID is preferred ID
        # NOTE: This annotation is added for convenience but is not
        # currently referenced anywhere in the repo
        # TODO: add code to filter based on `is_preferred_transcript`
        # if desired in the future
        extra_annotation = "is_preferred_transcript"
        start_annotations.append(extra_annotation)
        final_annotations.append(extra_annotation)

        # Key by transcript ID
        ht = ht.explode("transcripts")
        ht = ht.key_by(transcript=ht.transcripts.transcript_id)
        ht = ht.annotate(
            exons=ht.transcripts.exons,
            transcript_version=ht.transcripts.transcript_version,
            chrom=ht.transcripts.chrom,
            is_preferred_transcript=(ht.transcript == ht.preferred_transcript_id),
        )

    # Rename symbol to hgnc_symbol and add
    # 'chr' prefix to chrom if it doesn't exist
    ht = ht.annotate(
        hgnc_symbol=ht.symbol,
        chrom=hl.if_else(
            ht.chrom.startswith("chr"), ht.chrom, hl.format("%s%s", "chr", ht.chrom)
        ),
    )
    ht = ht.select(*start_annotations)
    ht = ht.checkpoint(f"{TEMP_PATH_WITH_FAST_DEL}/gene_model_filt.ht", overwrite=True)

    # Remove non-standard contigs
    contigs = hl.literal(set(hl.get_reference(build).contigs[:24]))
    ht = ht.filter(contigs.contains(ht.chrom))

    coords_ht = get_start_end_coords(ht, overwrite)
    ht = ht.annotate(**coords_ht[ht.transcript])
    ht = ht.select(*final_annotations)
    ht.write(transcript_ref.versions[build].path, overwrite=True)


####################################################################################
## Assessment utils
####################################################################################


def import_dosage(
    overwrite: bool,
    haplo_threshold: float = 0.86,
    triplo_threshold: float = 0.94,
) -> None:
    """
    Import gene dosage sensitivity information.

    Also create HailExpressions with haploinsufficient
    and triplosensitive genes.

    :param overwrite: Whether to overwrite output data.
    :param haplo_threshold: pHaplo score threshold for determining whether a gene is predicted haploinsufficient.
        Default is 0.86 (from Collins et al. paper).
    :param triplo_threshold: pTriplo score threshold for determining whether a gene is predicted triplosensitive.
        Default is 0.94 (from Collins et al. paper).
    :return: None; function writes data to resource paths.
    """
    ht = hl.import_table(dosage_tsv_path, impute=True, force=True)
    ht = ht.transmute(gene=ht["#gene"])
    ht = ht.key_by("gene")
    ht = ht.annotate_globals(
        haplo_cutoff=haplo_threshold,
        triplo_cutoff=triplo_threshold,
    )
    ht = ht.checkpoint(
        dosage_ht.path, _read_if_exists=not overwrite, overwrite=overwrite
    )

    haplo_genes = ht.filter(ht.pHaplo >= haplo_threshold)
    haplo_genes = haplo_genes.aggregate(hl.agg.collect_as_set(haplo_genes.gene))
    hl.experimental.write_expression(
        haplo_genes,
        haplo_genes_path,
        overwrite=overwrite,
    )
    triplo_genes = ht.filter(ht.pTriplo >= triplo_threshold)
    triplo_genes = triplo_genes.aggregate(hl.agg.collect_as_set(triplo_genes.gene))
    hl.experimental.write_expression(
        triplo_genes,
        triplo_genes_path,
        overwrite=overwrite,
    )


def import_clinvar(
    overwrite: bool,
    missense_str: str = MISSENSE,
    build: str = CURRENT_BUILD,
    min_partitions: int = 1000,
) -> None:
    """
    Import ClinVar HT and pathogenic/likely pathogenic missense variants.

    Also filter P/LP missense variants to variants in haploinsufficient
    and triplosensitive genes.

    .. note::

        This function assumes that the ClinVar VCF has been added to the path
        f"{TEMP_PATH_WITH_FAST_DEL}/clinvar.tsv.gz".

    :param bool overwrite: Whether to overwrite output data.
    :param missense_str: String that corresponds to missense variant consequence.
        Default is MISSENSE.
    :param build: Reference genome build. Default is CURRENT_BUILD.
    :param min_partitions: Number of minimum partitions desired for ClinVar HT. Only used if importing ClinVar data from VCF.
        Default is 1000.
    :return: None; writes HTs and HEs to resource paths.
    """
    if (
        not file_exists(clinvar_plp_mis_haplo.path)
        or not file_exists(clinvar_plp_mis_triplo.path)
        or overwrite
    ):
        logger.info("Importing ClinVar VCF and filtering to P/LP missense...")
        clinvar_vcf_path = f"{TEMP_PATH_WITH_FAST_DEL}/clinvar.tsv.gz"
        check_file_exists_raise_error(
            clinvar_vcf_path,
            error_if_not_exists=True,
            error_if_not_exists_msg=(
                f"ClinVar VCF not found at {clinvar_vcf_path}. Please import and try"
                " again!"
            ),
        )
        ht = hl.import_vcf(
            clinvar_vcf_path,
            min_partitions=min_partitions,
            drop_samples=True,
            force_bgz=True,
            reference_genome=build,
            skip_invalid_loci=True,
        )
        ht = ht.checkpoint(clinvar.versions[build].path, overwrite=True)
        ht = filter_to_clinvar_pathogenic(ht)
        ht = ht.annotate(mc=ht.info.MC)
        ht = ht.filter(ht.mc.any(lambda x: x.contains(missense_str)))

        logger.info("Getting gene information from ClinVar HT...")
        ht = ht.annotate(gene=ht.info.GENEINFO.split(":")[0])
        ht = ht.checkpoint(f"{TEMP_PATH_WITH_FAST_DEL}/clinvar.ht", overwrite=True)
        logger.info(
            "Number of variants after filtering to P/LP missense: %i", ht.count()
        )

        logger.info("Filtering to variants in haploinsufficient genes...")
        if not file_exists(haplo_genes_path):
            import_dosage(overwrite)
        hi_genes = hl.experimental.read_expression(haplo_genes_path)
        haplo_ht = ht.filter(hi_genes.contains(ht.gene))
        haplo_ht = haplo_ht.checkpoint(
            clinvar_plp_mis_haplo.path,
            _read_if_exists=not overwrite,
            overwrite=overwrite,
        )
        logger.info(
            "Number of variants after filtering to HI genes: %i", haplo_ht.count()
        )

        logger.info("Filtering to variants in triplosensitive genes...")
        triplo_genes = hl.experimental.read_expression(triplo_genes_path)
        triplo_ht = ht.filter(triplo_genes.contains(ht.gene))
        triplo_ht = triplo_ht.checkpoint(
            clinvar_plp_mis_triplo.path,
            _read_if_exists=not overwrite,
            overwrite=overwrite,
        )
        logger.info(
            "Number of variants after filtering to TS genes: %i",
            triplo_ht.count(),
        )


def import_fu_data(overwrite: bool, liftover: bool = False) -> None:
    """
    Import de novo variants from Fu et al. (2022) paper.

    Function imports variants from TSV into HT, removes malformed rows,
    and optionally lifts data from GRCh38 to GRCh37.

    :param overwrite: Whether to overwrite Table if it exists.
    :param liftover: Whether to lift data from GRCh38 to GRCh37. Default is False.
    :return: None; Function writes Table to temporary path.
    """
    fu_ht = hl.import_table(
        autism_de_novo_2022_tsv_path,
        impute=True,
        # Skip blank lines at the bottom of this TSV
        missing="",
        skip_blank_lines=True,
    )
    # Remove lines from bottom of TSV that are parsed incorrectly upon import
    # These lines contain metadata about the TSV, e.g.:
    # "Supplementary Table 20. The de novo SNV/indel variants used in TADA
    # association analyses from assembled ASD cohorts"
    fu_ht = fu_ht.filter(~hl.is_missing(fu_ht.Role))
    fu_ht = fu_ht.annotate(
        locus=hl.parse_locus(
            hl.format(
                "chr%s:%s",
                fu_ht.Variant.split(":")[0],
                fu_ht.Variant.split(":")[1],
            ),
            reference_genome="GRCh38",
        ),
        alleles=[fu_ht.Variant.split(":")[2], fu_ht.Variant.split(":")[3]],
    )

    if liftover:
        logger.info("Lifting data from b38 to b37...")
        fu_ht = default_lift_data(fu_ht)

    # Rename 'Proband' > 'ASD' and 'Sibling' > 'control'
    fu_ht = fu_ht.transmute(role=hl.if_else(fu_ht.Role == "Proband", "ASD", "control"))
    fu_ht = fu_ht.group_by("locus", "alleles").aggregate(
        role=hl.agg.collect(fu_ht.role),
    )
    fu_ht.write(f"{TEMP_PATH_WITH_FAST_DEL}/fu_dn.ht", overwrite=overwrite)


def import_kaplanis_data(overwrite: bool, liftover: bool = True) -> None:
    """
    Import de novo variants from Kaplanis et al. (2020) paper.

    Function imports variants from TSV into HT, and filters to cases ascertained for
    developmental delay/intellectual disability only.
    Input TSV also contains autistic individuals, but these individuals overlap with
    data from Fu et al. paper and are therefore not retained.

    :param overwrite: Whether to overwrite Table if it exists.
    :param liftover: Whether to liftover data from GRCh37 to GRCh38. Default is True.
    :return: None; Function writes Table to temporary path.
    """
    kap_ht = hl.import_table(ndd_de_novo_2020_tsv_path, impute=True)
    kap_ht = kap_ht.transmute(
        locus=hl.locus(kap_ht.chrom, kap_ht.pos),
        alleles=[kap_ht.ref, kap_ht.alt],
    )
    kap_ht = kap_ht.filter(hl.is_snp(kap_ht.alleles[0], kap_ht.alleles[1]))
    kap_ht = kap_ht.filter(kap_ht.case_control == "DD")
    kap_ht = kap_ht.group_by("locus", "alleles").aggregate(
        case_control=hl.agg.collect(kap_ht.case_control)
    )
    if liftover:
        logger.info("Lifting data from b37 to b38...")
        kap_ht = default_lift_data(kap_ht)
    kap_ht.write(f"{TEMP_PATH_WITH_FAST_DEL}/kaplanis_dn.ht", overwrite=overwrite)


def import_de_novo_variants(
    overwrite: bool, n_partitions: int = 5000, liftover_b38: bool = True
) -> None:
    """
    Import de novo missense variants.

    .. note::

        These files currently only exist for build GRCh37.

    :param bool overwrite: Whether to overwrite de novo Table.
    :paran n_partitions: Number of partitions for input Tables.
        Used to repartition Tables on read.
        Will also help determine number of partitions in final Table.
    :param liftover_b38: Whether to lift data from GRCh37 to GRCh38. Default is True.
    :return: None; writes HT to resource path.
    """
    fu_ht_path = f"{TEMP_PATH_WITH_FAST_DEL}/fu_dn.ht"
    kaplanis_ht_path = f"{TEMP_PATH_WITH_FAST_DEL}/kaplanis_dn.ht"
    if not file_exists(fu_ht_path) or overwrite:
        # NOTE: Fu data is in GRCh38
        import_fu_data(overwrite=overwrite, liftover=not liftover_b38)
    if not file_exists(kaplanis_ht_path) or overwrite:
        # NOTE: Kaplanis data is in GRCh37
        import_kaplanis_data(overwrite=overwrite, liftover=liftover_b38)

    fu_ht = hl.read_table(fu_ht_path, _n_partitions=n_partitions)
    kap_ht = hl.read_table(kaplanis_ht_path, _n_partitions=n_partitions)
    ht = kap_ht.join(fu_ht, how="outer")

    # Union sample types (DD, ASD, control)
    ht = ht.transmute(
        sample_set=hl.case()
        .when(
            hl.is_defined(ht.case_control) & hl.is_defined(ht.role),
            ht.case_control.extend(ht.role),
        )
        .when(hl.is_defined(ht.case_control), ht.case_control)
        .when(hl.is_defined(ht.role), ht.role)
        .or_missing()
    )
    ht.write(ndd_de_novo.path, overwrite=overwrite)
