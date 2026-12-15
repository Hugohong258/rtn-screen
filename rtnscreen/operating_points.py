"""Compare review load and cross-capture replication under two cutoffs."""

from argparse import ArgumentParser
from pathlib import Path

from .benchmark import save_rows
from .dataset import records
from .robustness import complete, summarize
from .screen import measure, thresholds
from .strict import cutoff


def run(dest):
    limits = {"primary": thresholds()["score"], "strict": cutoff()}
    screens = {k: [] for k in limits}
    for row, x in records():
        if x is None:
            continue
        a = measure(x)
        if a.status != "ok":
            continue
        group, osc, cap = row["key"].rsplit("_", 2)
        for name, threshold in limits.items():
            tag = a.decision(threshold)
            gap = (
                round(2 * a.amplitude / (a.high + a.low), 10) if tag == "review" else ""
            )
            screens[name].append(
                {
                    "group": group,
                    "oscillator": osc,
                    "capture": cap,
                    "status": "ok",
                    "decision": tag,
                    "relative_gap": gap,
                }
            )
    rows = []
    for name, table in screens.items():
        data, _ = complete(table)
        n = sum(s["decision"] == "review" for s in table)
        rows.append(
            dict(
                mode=name,
                threshold=limits[name],
                eligible=len(table),
                review=n,
                **summarize(data, "all"),
            )
        )
    dest.mkdir(exist_ok=True, parents=True)
    save_rows(dest / "operating_points.csv", rows)
    for row in rows:
        print(row)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    run(cli.parse_args().out)
