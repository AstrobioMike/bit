import sys
import argparse
from bit.cli.common import (CustomRichHelpFormatter,
                            ParagraphRichHelpFormatter,
                            add_help,
                            add_force,
                            add_version_arg,
                            reconstruct_invocation)
from bit.modules.find_overrep import (DEFAULT_K,
                                      MIN_END_OVERLAP,
                                      DEFAULT_MIN_PERC,
                                      DEFAULT_MIN_FOLD,
                                      DEFAULT_MAX_DIFF,
                                      DEFAULT_MAX_LEN,
                                      DEFAULT_MAX_READS_FOR_DISCOVERY)


def build_parser(parent_subparsers=None, show_fine=False):

    desc = """
        This program finds and counts overrepresented sequences in reads while allowing for variation or errors.
        It's designed for short reads (up to a few hundred bases) and currently isn't suitable for longer reads.
        Run with `-H` to see the detailed help menu, including how the program works and fine-tuning parameters.
        """

    detailed_desc = desc + """

        HOW IT WORKS: Reads are read through four times. (1) All k-mers (default k=11) are counted. (2) K-mers are counted
        again with adapters trimmed off, and those in at least --min-perc percent of reads and at least
        --min-fold times what the reads' composition predicts, as well as any that are in at least 1% of reads,
        become seed k-mers. (3) These seed K-mers are extended into full sequences, first from
        the k-mer counts, and then using the reads that hold them. (4) These full sequences (allowing up to --max-diff
        edits per base) are counted across all reads, along with where they start in the reads, how often
        they're reverse-complemented, and which searched sequences may hold other sequences (e.g., primer dimers).
        Each is reported in the orientation it's most often in, in the read file it's most common in (its
        reverse complement is in the last column of the output table).
        Any sequences given with --seqs-to-count are counted in pass 4 too, and always reported (in the
        orientation given), with found sequences that are just variants of them left out of the outputs to avoid
        the redundancy. Passes 1-3 use up to --max-reads-for-discovery reads per file, while pass 4 always uses all reads.
        With --no-discovery, passes 1-3 are skipped and only the sequences given with --seqs-to-count are counted.
        """

    description = detailed_desc if show_fine else desc
    formatter = ParagraphRichHelpFormatter if show_fine else CustomRichHelpFormatter

    if parent_subparsers is not None:
        parser = parent_subparsers.add_parser(
            "find-overrep-seqs",
            description=description,
            formatter_class=formatter,
            add_help=False,
        )
    else:
        parser = argparse.ArgumentParser(
            description=description,
            epilog="Ex. usage: `bit find-overrep-seqs -i R1.fastq.gz -I R2.fastq.gz`",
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
        "-s",
        "--seqs-to-count",
        metavar="<FILE>",
        help=("Fasta file containing known sequences you want to count in the reads (IUPAC degenerate "
              "bases allowed); these are always reported, along with any overrepresented sequences found"),
    )

    general.add_argument(
        "--no-discovery",
        action="store_true",
        help=("Add this flag to only count the sequences given with --seqs-to-count, without searching "
              "for overrepresented sequences in a de novo fashion"),
    )

    general.add_argument(
        "-o",
        "--output-dir",
        metavar="<DIR>",
        default="overrep-seqs",
        help='Directory for output files (default: "overrep-seqs")',
    )

    general.add_argument(
        "-O",
        "--output-prefix",
        metavar="<STR>",
        default="",
        help=("String to be prepended to output files (a '-' is automatically added unless it ends in '-' or '_'; "
              "default: '')"),
    )

    general.add_argument(
        "-t",
        "--threads",
        metavar="<INT>",
        type=int,
        default=10,
        help="Number of threads to use (default: 10)",
    )

    add_force(general)

    add_help(general, detailed="Show detailed help, including fine-tuning parameters and how the program works")

    add_version_arg(general)

    if show_fine:
        # visible fine-tuning group, with real help strings, for the detailed menu
        fine = parser.add_argument_group("Fine-tuning Parameters")
        _add_fine_tuning_arguments(fine, hidden=False)
    else:
        # standard menu: leave the group out of the help entirely, but still register the same
        # arguments (hidden) so they parse and get their defaults
        _add_fine_tuning_arguments(parser, hidden=True)

    return parser


def _add_fine_tuning_arguments(target, hidden=False):

    def h(text):
        return argparse.SUPPRESS if hidden else text

    target.add_argument(
        "-m",
        "--min-perc",
        metavar="<FLOAT>",
        type=float,
        default=DEFAULT_MIN_PERC,
        help=h(f"Minimum percent of reads a sequence must be in to be reported (default: {DEFAULT_MIN_PERC})"),
    )

    target.add_argument(
        "-f",
        "--min-fold",
        metavar="<FLOAT>",
        type=float,
        default=DEFAULT_MIN_FOLD,
        help=h("Minimum fold over the count expected from the reads' composition for a k-mer to seed "
               f"a sequence (default: {DEFAULT_MIN_FOLD})"),
    )

    target.add_argument(
        "-d",
        "--max-diff",
        metavar="<FLOAT>",
        type=float,
        default=DEFAULT_MAX_DIFF,
        help=h("Maximum edits (substitutions + indels) allowed when counting sequences in reads, as a "
               f"fraction of the sequence's length (default: {DEFAULT_MAX_DIFF})"),
    )

    target.add_argument(
        "-k",
        "--kmer-size",
        metavar="<INT>",
        type=int,
        default=DEFAULT_K,
        help=h(f"K-mer size for finding overrepresented sequences, 7-12 (default: {DEFAULT_K}; "
               "smaller finds shorter sequences but with more chance matches)"),
    )

    target.add_argument(
        "-l",
        "--max-len",
        metavar="<INT>",
        type=int,
        default=DEFAULT_MAX_LEN,
        help=h(f"Maximum length a found sequence is extended to (default: {DEFAULT_MAX_LEN})"),
    )

    target.add_argument(
        "-a",
        "--adapters",
        metavar="<FILE>",
        help=h("Fasta of adapter sequences to trim off before searching for overrepresented sequences, in addition to the built-in Illumina ones"),
    )

    target.add_argument(
        "--no-end-overlaps",
        action="store_true",
        help=h("Add this flag to only count reads that are holding a sequence in full or are fully lying within the searched sequence. " \
               f"Without adding this flag, a read whose end overlaps an end of a searched sequence by at least {MIN_END_OVERLAP} bases counts "
               "too (e.g, a read holding just the start or end of a long sequence)"),
    )

    target.add_argument(
        "-n",
        "--no-builtin-adapter-trim",
        action="store_true",
        help=h("Don't trim standard Illumina adapters before searching for overrepresented sequences "
               "(any given with --adapters are still used)"),
    )

    target.add_argument(
        "-M",
        "--max-reads-for-discovery",
        metavar="<INT>",
        type=int,
        default=DEFAULT_MAX_READS_FOR_DISCOVERY,
        help=h("Number of reads (per file) used for finding the overrepresented sequences; counting them "
               f"is always done across all reads (default: {DEFAULT_MAX_READS_FOR_DISCOVERY:,}; set 0 to use all)"),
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

    if not 0 < args.min_perc <= 100:
        parser.error("--min-perc must be greater than 0 and at most 100")
    if args.min_fold < 1:
        parser.error("--min-fold must be 1 or greater")
    if not 0 <= args.max_diff < 0.5:
        parser.error("--max-diff must be at least 0 and less than 0.5")
    if not 7 <= args.kmer_size <= 12:
        parser.error("--kmer-size must be between 7 and 12")
    if args.max_len < args.kmer_size:
        parser.error("--max-len must be at least the k-mer size")
    if args.threads < 1:
        parser.error("--threads must be 1 or greater")
    if args.max_reads_for_discovery < 0:
        parser.error("--max-reads-for-discovery must be 0 or greater")
    if args.no_discovery and not args.seqs_to_count:
        parser.error("--no-discovery mode needs sequences to count (passed to --seqs-to-count)")

    from bit.modules.general import check_files_are_found, check_read_files, notify_premature_exit, read_file_problem
    from bit.modules.find_overrep import setup_output_dir, write_outputs, summary_lines

    read_paths = [args.input_reads] + ([args.input_reads_2] if args.input_reads_2 else [])
    input_paths = read_paths + [p for p in (args.adapters, args.seqs_to_count) if p]
    check_files_are_found(input_paths)
    check_read_files(*read_paths)
    setup_output_dir(args.output_dir, args.output_prefix, args.force_overwrite,
                     reconstruct_invocation(parser, args), inputs=input_paths)

    try:
        result = run(args, read_paths)
    except (ValueError, OSError) as e:
        print(f"\n    {read_file_problem(e)}")
        notify_premature_exit()

    paths = write_outputs(result, args.output_dir, args.output_prefix)

    print()
    for line in summary_lines(result):
        print(f"    {line}".rstrip())
    print("\n")
    print(f"    {'Overrepresented' if result['discover'] else 'Counted'} sequences written to:")
    print(f"      {paths['seqs']}")
    print(f"      {paths['fasta']}")
    print()


def run(args, read_paths):

    from bit.modules.find_overrep import find_overrep, load_adapters, load_seqs_to_count

    return find_overrep(
        read_paths,
        k=args.kmer_size,
        min_perc=args.min_perc,
        min_fold=args.min_fold,
        max_diff=args.max_diff,
        max_len=args.max_len,
        adapters=load_adapters(args.adapters, use_builtin=not args.no_builtin_adapter_trim),
        threads=args.threads,
        max_reads_for_discovery=args.max_reads_for_discovery,
        seqs_to_count=load_seqs_to_count(args.seqs_to_count) if args.seqs_to_count else None,
        end_overlaps=not args.no_end_overlaps,
        discover=not args.no_discovery,
        verbose=True,
    )
