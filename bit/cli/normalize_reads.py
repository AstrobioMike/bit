import sys
import argparse
from bit.cli.common import (CustomRichHelpFormatter,
                            ParagraphRichHelpFormatter,
                            add_help,
                            add_force,
                            add_version_arg,
                            reconstruct_invocation)
from bit.modules.normalize_reads import (TARGET_DEPTH,
                                   KMER_SIZE,
                                   DENSITY,
                                   NOVEL_FRACTION,
                                   RARE_VARIANT_NOVEL_FRACTION,
                                   MIN_READS,
                                   ERROR_SHARE)


def build_parser(parent_subparsers=None, show_fine=False):

    desc = """
        This program normalizes read depth (e.g., prior to assembly) and is, with default settings,
        geared towards retaining low-abundance sequence while also handling recurrent errors when thinning out high-abundance
        sequence. Run with `-H` to see the detailed help menu, including how the program works and fine-tuning parameters.
        """

    detailed_desc = desc + """

        PURPOSE: One of my favorites, bbnorm, keeps or drops a read roughly based on its median
        k-mer depth. This means, by design, a read that holds some sequence from a rare genome/minority
        variant and also holds a larger stretch of sequence that is shared with a more abundant
        genome will likely be dropped (losing that rare sequence component). bbnorm mindepth=1 can help with that,
        but run that way it also keeps many more of the error-carrying reads from high-abundance genomes than its
        default mode does, which can lead to more errors in the assemblies and possible fragmentation of high-abundance
        buggers. This program tries to cover both of those scenarios in one default mode, while being 6-10x faster.

        HOW IT WORKS: The reads are read twice, with standard Illumina adapters, adapter read-through (if paired-end),
        and poly-G tails trimmed off in both passes (--no-adapter-trimming turns this off). The first
        pass counts how many reads hold each k-mer (counting exact duplicates only once, so the errors
        they share don't pass for sequence seen in two reads). The second pass judges and writes: k-mers in
        fewer than --min-reads reads, or k-mers far less abundant than the k-mers around them, or k-mers that are well-covered
        but seen almost entirely only on one strand and well under the depth around them (which are likely systematic errors,
        like Illumina GGC) are considered error k-mers and therefore don't contribute to the read's k-mer-based depth.

        A k-mer seen in too few reads but with every base at Q20 or above is taken for rare sequence
        rather than an error, so the read is kept for it (it still counts as an error for holding back reads
        with errors, mentioned below). This is only done when the quality scores actually tell errors from the rest: if suspected error
        k-mers are above Q20 nearly as often as the other k-mers, quality scores aren't used at all.

        A read's depth is the read count of the k-mer at the 25th percentile (--novel-fraction) of its k-mers' counts.
        A read with its depth at or under --target-depth is kept. (The --target-depth parameter is read depth, normal coverage of the sequence,
        not k-mer depth. The k-mer depth used under the hood comes from --kmer-size and the reads' length.) Reads over --target-depth
        are thinned to about the target. Each read is kept with a probability of about target / its depth, and reads holding a k-mer judged
        to be a likely error are kept at a tenth of the rate of those without one.

        OUTPUTS: normalized_{R1,R2}.fastq.gz (or just normalized.fastq.gz, if single-end); a summary.tsv; if --depth-table
        if provided, you also get a depths.tsv.gz which lists each kept read's typical k-mer depth in the whole input.
        """

    description = detailed_desc if show_fine else desc
    formatter = ParagraphRichHelpFormatter if show_fine else CustomRichHelpFormatter
    epilog = "Ex. usage: `bit normalize-reads -i R1.fastq.gz -I R2.fastq.gz -o normalized`"

    if parent_subparsers is not None:
        parser = parent_subparsers.add_parser(
            "normalize-reads",
            description=description,
            formatter_class=formatter,
            add_help=False,
        )
    else:
        parser = argparse.ArgumentParser(
            description=description,
            epilog=epilog,
            formatter_class=formatter,
            add_help=False
        )

    required = parser.add_argument_group("Required Parameters")
    general = parser.add_argument_group("General Parameters")

    required.add_argument(
        "-i",
        "--input-reads",
        metavar="<FILE>",
        required=True,
        help="Input reads (read 1 if paired), fastq or fasta, gzipped or not",
    )

    general.add_argument(
        "-I",
        "--input-reads-2",
        metavar="<FILE>",
        help="Input read 2 file if paired, fastq or fasta, gzipped or not",
    )

    general.add_argument(
        "-d",
        "--target-depth",
        metavar="<INT>",
        type=int,
        default=TARGET_DEPTH,
        help=f"Read depth to normalize to (default: {TARGET_DEPTH})",
    )

    general.add_argument(
        "-o",
        "--output-dir",
        metavar="<DIR>",
        default="normalize-reads",
        help='Directory for output files (default: "normalize-reads")',
    )

    general.add_argument(
        "-O",
        "--output-prefix",
        metavar="<STR>",
        default="",
        help=("Name to prepend to output files (default: '')"),
    )

    general.add_argument(
        "-j",
        "--jobs",
        metavar="<INT>",
        type=int,
        default=5,
        help="Number of threads to use (default: 5)",
    )

    add_force(general)

    add_help(general, detailed="Show detailed help, including fine-tuning parameters and how the program works")

    add_version_arg(general)

    if show_fine:
        fine = parser.add_argument_group("Fine-tuning Parameters")
        _add_fine_tuning_arguments(fine, hidden=False)
    else:
        _add_fine_tuning_arguments(parser, hidden=True)

    return parser


def _add_fine_tuning_arguments(target, hidden=False):

    def h(text):
        return argparse.SUPPRESS if hidden else text

    target.add_argument(
        "-m",
        "--memory",
        metavar="<FLOAT>",
        type=float,
        default=None,
        help=h("Memory (in GB) to be used for the run (default: sized from the input during counting, up to 90%% "
              "of the machine's free memory, or whatever --max-memory is set to)"),
    )

    target.add_argument(
        "-M",
        "--max-memory",
        metavar="<FLOAT>",
        type=float,
        default=None,
        help=h("The maximum amount of memory (in GB) that will be used for the run (still sized from the input "
              "during counting, but won't go higher than this; cannot be combined with --memory)"),
    )

    target.add_argument(
        "--depth-table",
        action="store_true",
        help=h("Also write each kept read's k-mer depth (depths.tsv.gz)"),
    )

    target.add_argument(
        "-k",
        "--kmer-size",
        metavar="<INT>",
        type=int,
        default=KMER_SIZE,
        help=h(f"K-mer size, odd, 15-31 (default: {KMER_SIZE})"),
    )

    target.add_argument(
        "--density",
        metavar="<INT>",
        type=int,
        default=DENSITY,
        help=h(f"About 1 in this many k-mers are used (default: {DENSITY}; 1 uses every k-mer)"),
    )

    target.add_argument(
        "--novel-fraction",
        metavar="<FLOAT>",
        type=float,
        default=None,
        help=h(f"Share of a read's (or pair's) least-covered k-mers its depth is judged by "
               f"(default: {NOVEL_FRACTION}, or {RARE_VARIANT_NOVEL_FRACTION} with --retain-more-rare-variants)"),
    )

    target.add_argument(
        "--min-reads",
        metavar="<INT>",
        type=int,
        default=MIN_READS,
        help=h(f"Reads a k-mer needs to be in to be potentially trusted rather than assumed to be an error "
               f"(default: {MIN_READS}; 'potentially' because --error-share is at play also)"),
    )

    target.add_argument(
        "--error-share",
        metavar="<FLOAT>",
        type=float,
        default=ERROR_SHARE,
        help=h(f"A k-mer seen under this proportion as often as its neighboring k-mers is judged an error "
               f"(0-1; default: {ERROR_SHARE:g}). Raising it can help drop recurrent errors at "
               f"very high depth, at the cost of potentially losing low-abundance variants"),
    )

    target.add_argument(
        "--retain-more-rare-variants",
        action="store_true",
        help=h(f"Keep more reads carrying minority variants: reads are judged by their {100 * RARE_VARIANT_NOVEL_FRACTION:g}%% least-covered k-mers "
               f"(unless --novel-fraction is given). Closely related "
               f"strains may assemble as blended contigs"),
    )

    target.add_argument(
        "--no-adapter-trimming",
        action="store_true",
        help=h("Add this flag to skip trimming adapters (built-in Illumina adapters, any other the read pairs "
               "show where mates overlap past a short insert) and poly-G tails. Trimming is fast and probably best just left on: untrimmed adapters can "
               "wreak havoc on the assembly"),
    )


def main():

    argv = sys.argv[1:]
    if "-H" in argv or "--detailed-help" in argv:
        build_parser(show_fine=True).print_help(sys.stderr)
        sys.exit(0)

    parser = build_parser()

    if len(sys.argv) == 1:  # pragma: no cover
        parser.print_help(sys.stderr)
        sys.exit(0)

    args = parser.parse_args()

    if args.jobs < 1:
        parser.error("--jobs must be 1 or greater")
    if args.target_depth < 1:
        parser.error("--target-depth must be 1 or greater")
    if not (15 <= args.kmer_size <= 31 and args.kmer_size % 2 == 1):
        parser.error("--kmer-size must be odd and between 15 and 31")
    if args.density < 1:
        parser.error("--density must be 1 or greater")
    if args.novel_fraction is not None and not 0 < args.novel_fraction <= 1:
        parser.error("--novel-fraction must be greater than 0 and at most 1")
    if args.min_reads < 1:
        parser.error("--min-reads must be 1 or greater")
    if not 0 < args.error_share < 1:
        parser.error("--error-share must be between 0 and 1")

    if args.memory is not None and args.memory <= 0:
        parser.error("--memory must be greater than 0")
    if args.max_memory is not None and args.max_memory <= 0:
        parser.error("--max-memory must be greater than 0")
    if args.memory is not None and args.max_memory is not None:
        parser.error("--memory explicitly sets the memory to be used, while --max-memory caps the size estimated from the input; "
                     "they can't both be specified")

    from bit.modules.general import check_read_files
    from bit.modules.normalize_reads import normalize, setup_output_dir
    from bit._native import set_threads

    inputs = [args.input_reads] + ([args.input_reads_2] if args.input_reads_2 else [])
    check_read_files(args.input_reads, args.input_reads_2)
    setup_output_dir(args.output_dir, args.output_prefix, args.force_overwrite,
                     reconstruct_invocation(parser, args), inputs)
    set_threads(args.jobs)

    counts, paths = normalize(
        read_1=args.input_reads,
        read_2=args.input_reads_2,
        output_dir=args.output_dir,
        output_prefix=args.output_prefix,
        target_depth=args.target_depth,
        k=args.kmer_size,
        density=args.density,
        novel_fraction=args.novel_fraction,
        retain_rare_variants=args.retain_more_rare_variants,
        min_reads=args.min_reads,
        memory=None if args.memory is None else int(args.memory * 2**30),
        max_memory=None if args.max_memory is None else int(args.max_memory * 2**30),
        error_share=args.error_share,
        trim_adapters=not args.no_adapter_trimming,
        depth_table=args.depth_table,
    )

    print_summary(counts, paths, paired=args.input_reads_2 is not None, sized_from_input=args.memory is None,
                  max_memory_given=args.max_memory is not None)


def print_summary(counts, paths, paired, sized_from_input=True, max_memory_given=False):

    unit = "pairs" if paired else "reads"
    n = max(counts.reads_or_pairs_in, 1)
    b = max(counts.bases_in, 1)
    print()
    print(f"        {counts.reads_or_pairs_in:,} {unit} in ({counts.bases_in:,} bases)")
    print(f"        {counts.reads_or_pairs_out:,} {unit} kept ({100 * counts.reads_or_pairs_out / n:.2f}%; "
          f"{100 * counts.bases_out / b:.2f}% of bases)")
    if counts.reads_adapter_trimmed or counts.reads_poly_g_trimmed:
        print(f"        {counts.reads_adapter_trimmed:,} reads trimmed of adapter read-through, "
              f"{counts.reads_poly_g_trimmed:,} of poly-G tails ({counts.bases_trimmed:,} bases; "
              f"--no-adapter-trimming skips this)")
    for name, seq in counts.adapters_found.items():
        print(f"        adapter found in the reads and trimmed too ({name.rsplit('_', 2)[-2]} {name[-1]}): {seq}")
    if counts.too_short_after_trimming:
        print(f"        {counts.too_short_after_trimming:,} {unit} too short after trimming dropped")
    if counts.normalized_again_over_count_ceiling:
        print(f"        {counts.normalized_again_over_count_ceiling:,} {unit} from sequence over 65,535-fold deep were normalized a second time for accuracy's sake")
    if counts.reads_footprint_capped:
        print(f"        {counts.reads_footprint_capped:,} {unit} with scattered low k-mers (a close strain's) kept at a lower rate")
    if counts.no_anchors:
        print(f"        {counts.no_anchors:,} {unit} with no usable k-mers (too short, or Ns) dropped")
    print(f"        median k-mer depth {counts.median_depth_in:,} in the input, about "
          f"{counts.median_depth_out:,} in what was kept")
    print(f"        {100 * counts.error_share:.2f}% of k-mers judged sequencing errors")
    if counts.quality_rule_on == 0:
        print(f"        the reads' quality scores don't tell errors from the rest ({100 * counts.quality_check_error_kmers_above_q20:.0f}% of "
              f"error k-mers are above Q20, {100 * counts.quality_check_solid_kmers_above_q20:.0f}% of the others), so they weren't used")
    print()
    if paired:
        print(f"    Normalized pairs written to: '{paths['r1']}' and '{paths['r2']}'")
    else:
        print(f"    Normalized reads written to: '{paths['reads']}'")
    if "depth_table" in paths:
        print(f"    Depths of kept reads written to: '{paths['depth_table']}'")
    if "trimming" in paths:
        print(f"    What was trimmed written to: '{paths['trimming']}'")
    print(f"    Summary written to: '{paths['summary']}'")
    if counts.sketch_too_full:
        from bit.modules.general import report_message
        from bit.modules.normalize_reads import less_accurate, memory_advice
        gb = counts.sketch_bytes / 2**30
        if not sized_from_input:
            why = "as set by --memory"
        elif counts.sketch_capped:
            why = "limited by --max-memory" if max_memory_given else "limited to 90% of the memory free"
        else:
            why = "as sized from the input"
        report_message(f"The k-mer count table ended up too small for this input ({gb:.2f} GB, {why}), so the "
                       f"normalized output is {less_accurate(counts.sketch_fill)} than it otherwise would have been. "
                       + memory_advice(counts.sketch_bytes, counts.sketch_fill, counts.duplicate_set_bytes or 0),
                       color="yellow", initial_indent="    ", subsequent_indent="    ")
    print()
