"""The command ``phaseshifts``."""

import argparse
import runpy
import sys
from phaseshifts import phsh


def main():
    """Run the command. Without a subcommand it is the same as ``phsh``."""
    parser = argparse.ArgumentParser(
        prog="phaseshifts",
        description="Phase shifts and atomic orbital library generator CLI.",
    )
    subparsers = parser.add_subparsers(dest="command", required=False)

    # phsh subcommand (default)
    phsh_parser = subparsers.add_parser(
        "phsh",
        help="Generate phase shifts (default)",
        add_help=False,  # We'll let phsh.py handle its own help
    )
    phsh_parser.add_argument("phsh_args", nargs=argparse.REMAINDER)

    order = subparsers.add_parser(
        "check-order",
        help="Check the order of ViPErLEED blocks without writing files",
        description="Give the expected block order and the source for each site and element, in any source order.",
        epilog="Exit 0 for a complete match, 1 for a discrepancy or uncertainty, 2 for invalid input.",
    )
    order.add_argument("file", help="Combined PHASESHIFTS file")
    order.add_argument("--expect", nargs="+", action="extend", default=[], metavar="SITE:ELEMENT", help="Block order")
    order.add_argument(
        "--source", nargs="+", action="extend", default=[], metavar="SITE:ELEMENT=FILE", help="One file per occupant"
    )

    density = subparsers.add_parser(
        "check-density",
        help="Name what is missing before a free-atom density can be used",
        description="Check a RadialV1 record, or the arguments of read_dftatom, in a JSON file. Nothing is written.",
        epilog="Exit 0 for accepted, 1 for incomplete or refused, 2 for a file which cannot be read.",
    )
    density.add_argument("file", help="JSON file")

    # atorb subcommand
    atorb_parser = subparsers.add_parser("atorb", help="Generate atomic orbital input files for all known elements")
    atorb_parser.add_argument(
        "--output-dir",
        type=str,
        default="./atorb_lib",
        help="Directory to write all generated atorb input files",
    )
    atorb_parser.add_argument(
        "--rel",
        action="store_true",
        default=False,
        help="Use relativistic calculation (default: False)",
    )
    atorb_parser.add_argument("--ngrid", type=int, default=1000, help="Number of grid points (default: 1000)")
    atorb_parser.add_argument(
        "--method",
        type=str,
        default="HF",
        help="Exchange-correlation method (default: HF)",
    )

    # fetch-bvh subcommand, its options are those of "python -m phaseshifts.bvh fetch"
    subparsers.add_parser(
        "fetch-bvh",
        help="Fetch and compile the programs of Barbieri and Van Hove, for phsh --backend bvh. "
        "It shows their terms and asks first",
        add_help=False,
    )

    # fetch-eeasisss subcommand, its options are those of "python -m phaseshifts.eeasisss fetch"
    subparsers.add_parser(
        "fetch-eeasisss",
        help="Say how to get EEASiSSS of 2021, and compile it with --from FILE. It shows the terms and asks first",
        add_help=False,
    )

    # Default to phsh if no subcommand is given. Forward its arguments unchanged,
    # because argparse moves a leading option such as "-b" behind the other arguments.
    argv = sys.argv[1:]
    if not argv or argv[0] == "phsh" or (argv[0].startswith("-") and argv[0] not in ("-h", "--help")):
        sys.argv = ["phsh.py"] + (argv[1:] if argv[:1] == ["phsh"] else argv)
        return phsh.main()

    programs = {"fetch-bvh": "phaseshifts.bvh", "fetch-eeasisss": "phaseshifts.eeasisss"}
    if argv[0] in programs:
        sys.argv = ["phaseshifts", "fetch"] + argv[1:]
        runpy.run_module(programs[argv[0]], run_name="__main__", alter_sys=False)
        return 0

    args = parser.parse_args()

    if args.command == "check-order":
        from phaseshifts.cli.order import check_order

        try:
            return check_order(args.file, args.expect, args.source)
        except (OSError, ValueError, OverflowError) as error:
            order.error(str(error))

    if args.command == "check-density":
        from phaseshifts.density_checklist import check_density

        try:
            return check_density(args.file)
        except (OSError, ValueError, RecursionError) as error:
            density.error(str(error))

    if args.command == "atorb":
        import os

        os.makedirs(args.output_dir, exist_ok=True)
        from phaseshifts.atorb import elements_dict, Atorb

        generated = []
        for symbol in elements_dict:
            try:
                filename = Atorb.gen_input(
                    symbol,
                    rel=args.rel,
                    ngrid=args.ngrid,
                    method=args.method,
                    filename=os.path.join(args.output_dir, f"atorb_{symbol}.txt"),
                    output=os.path.join(args.output_dir, f"at_{symbol}.i"),
                )
                print(f"Generated: {filename}")
                generated.append(filename)
            except Exception as e:
                print(f"Failed to generate for {symbol}: {e}", file=sys.stderr)
        print(f"\nGenerated {len(generated)} atorb input files in {args.output_dir}")
        return 0


if __name__ == "__main__":
    sys.exit(main())
