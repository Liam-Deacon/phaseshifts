"""The command ``python -m phaseshifts.bvh``."""

import argparse
import sys

from . import programs


def _show_status(kind):
    record = programs.installed(kind)
    if record is None:
        print(kind.NOT_INSTALLED.format(folder=programs.programs_folder(kind), command=kind.FETCH_COMMAND))
        return 1
    print("%s: installed." % kind.TITLE)
    print("  folder:    %s" % record["folder"])
    print("  archive:   %s\n             SHA-256 %s" % (record.get("archive"), record.get("archive_sha256")))
    print("  built:     %s on %s" % (record.get("date"), record.get("system")))
    print("  compiler:  %s" % record.get("compiler_version"))
    print("  test:      %s" % record.get("test"))
    print("Corrections:")
    print(programs.describe(record["corrections"], kind))
    if programs.mark(record, kind):
        print("These results are only for comparisons: %s" % programs.mark(record, kind))
    try:
        programs.require(kind)
    except programs.ProgramsNotInstalled as error:
        print(error)
        return 1
    print("To remove them, type: python -m %s remove" % kind.MODULE)
    return 0


def main(arguments=None, kind=programs):
    """Run the command. ``kind`` is the module with the names and the texts of the programs."""
    parser = argparse.ArgumentParser(
        prog="python -m " + kind.MODULE, description=kind.TITLE + ": fetch and compile them on this computer."
    )
    commands = parser.add_subparsers(dest="command", metavar="COMMAND")
    fetch = commands.add_parser("fetch", help="show the terms and the corrections, ask, fetch, compile and test")
    fetch.add_argument("--from", dest="source", metavar="FILE", help="use this official archive, without a download")
    fetch.add_argument("--yes", action="store_true", help="you agree to the terms, so there is no question")
    fetch.add_argument("--without", action="append", default=[], metavar="NAME", help="leave out a correction")
    fetch.add_argument("--with", dest="extra", action="append", default=[], metavar="NAME", help="add a correction")
    fetch.add_argument("--uncorrected", action="store_true", help="the untouched programs, only to compare results")
    fetch.add_argument("--force", action="store_true", help="build again, also if the same build is there")
    commands.add_parser("status", help="show what is installed")
    commands.add_parser("corrections", help="show the list of corrections")
    commands.add_parser("remove", help="delete the programs and the archive")
    options = parser.parse_args(arguments)
    try:
        if options.command == "fetch":
            arguments = options.source, options.yes, options.uncorrected, options.without, options.force
            return 0 if kind.fetch(*arguments, extra=options.extra) else 1
        elif options.command == "status":
            return _show_status(kind)
        elif options.command == "corrections":
            print(programs.describe(programs.choose(kind=kind), kind))
        elif options.command == "remove":
            kind.remove()
        else:
            parser.print_help()
            return 2
    except programs.FetchError as error:
        print(error, file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nStopped. What was there before is unchanged.", file=sys.stderr)
        return 130
    return 0


if __name__ == "__main__":
    sys.exit(main())
