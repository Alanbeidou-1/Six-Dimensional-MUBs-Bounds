"""Replay the global verifier and write its per-box interval audit to CSV."""

from argparse import ArgumentParser
from csv import writer
from pathlib import Path
from tempfile import NamedTemporaryFile

from edge_refinement import BOX_COORDINATES, verify


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="destination CSV path")
    output = parser.parse_args().output
    bound_columns = [f"{coordinate}_{side}" for coordinate in BOX_COORDINATES
                     for side in ("lo", "hi")]
    temporary_file = NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                       dir=output.parent, delete=False)
    temporary_path = Path(temporary_file.name)
    try:
        with temporary_file as stream:
            rows = writer(stream, lineterminator="\n")
            rows.writerow(("box_id", "parent_id", "depth", *bound_columns,
                           "outcome", "rule", "split_axis", "split_at"))
            count = verify(log_row=rows.writerow)
        temporary_path.replace(output)
    finally:
        temporary_path.unlink(missing_ok=True)
    print(f"Wrote {count:,} visited boxes to {output}")


if __name__ == "__main__":
    main()
