"""Recreate the figures from the public data and saved evaluations."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator, PercentFormatter

from .dataset import DATA, ROOT, manifest
from .screen import measure
from .sparse import sparse_location

NAVY = "#14354a"
TEAL = "#037b74"
ORANGE = "#c44d22"
GRID = "#dde5e9"
MUTED = "#516876"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "axes.labelcolor": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": GRID,
        "axes.linewidth": 1,
        "text.color": NAVY,
        "ytick.color": MUTED,
        "xtick.color": MUTED,
        "savefig.facecolor": "white",
        "savefig.dpi": 165,
        "axes.titleweight": "bold",
        "axes.titlesize": 12,
        "font.size": 10,
    }
)


def style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.tick_params(axis="both", length=0, pad=5, labelsize=9)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.xaxis.set_major_locator(MaxNLocator(6))


def draw_trace(ax, x, dt, title, threshold=None):
    ev = measure(x, locations=True)
    tag = ev.decision(threshold)
    factor = 1000 * dt if dt is not None else 1
    centers = (np.arange(len(x)) + 0.5) * factor
    style(ax)
    middle = np.nanmedian(x)
    hz = dt is not None and middle > 0
    y = (x / middle - 1) * 100 if hz else x
    ax.plot(centers, y, color=NAVY, lw=0.65)
    if tag == "review":
        at = np.asarray(ev.edges) * factor
        cap = "recurrent"
        color = TEAL
    elif sparse_location(x, ev) is not None:
        at = np.array([sparse_location(x, ev) * factor])
        cap = "isolated"
        color = ORANGE
    else:
        at = np.array([])
        cap = tag
        color = MUTED
    ax.set_xlim(0, len(x) * factor)
    ax.margins(y=0.14)
    if len(at):
        for level in [ev.low, ev.high]:
            ax.axhline(
                (level / middle - 1) * 100 if hz else level,
                ls=(0, (4, 4)),
                color=color,
                lw=1.1,
                alpha=0.88,
            )
        ax.scatter(
            at,
            np.full(len(at), 0.99),
            transform=ax.get_xaxis_transform(),
            s=34,
            marker="v",
            zorder=5,
            color=color,
            clip_on=False,
        )
    ax.set_title(title, loc="left", pad=16)
    ax.text(
        1,
        1.115,
        cap,
        ha="right",
        va="baseline",
        color=color,
        fontsize=10,
        weight="bold",
        transform=ax.transAxes,
    )
    ax.set_xlabel("Time from start (ms)" if dt is not None else "Bin")
    ax.set_ylabel("Frequency shift (%)" if hz else "Signal")
    return ev


def single(x, dt, path, threshold=None):
    fig, ax = plt.subplots(figsize=(9.8, 3.6))
    fig.subplots_adjust(top=0.76, left=0.1, right=0.96, bottom=0.19)
    draw_trace(ax, x, dt, "Capture", threshold)
    fig.savefig(path)
    plt.close(fig)


def examples(folder, dest):
    keys = [("pre_600_2", "Oscillator 2", 600), ("pre_650_39", "Oscillator 39", 650)]
    info = {r["key"]: r for r in manifest(folder)}
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.4))
    fig.subplots_adjust(
        left=0.083, bottom=0.135, right=0.968, top=0.80, hspace=0.83, wspace=0.255
    )
    fig.text(
        0.034, 0.928, "What repeats across two captures?", fontsize=19, weight="bold"
    )
    fig.text(
        0.035,
        0.878,
        "TU Graz CHIP4  /  before irradiation     •     Dashed lines mark fitted levels. Triangles mark selected cuts.",
        fontsize=10.7,
        color=MUTED,
    )
    for j, cap in enumerate(["A0", "A1"]):
        with np.load(folder / (cap + ".npz"), allow_pickle=False) as data:
            for i, (key, label, mv) in enumerate(keys):
                name = key + "_" + cap
                x = data[name].astype(float)
                dt = float(info[name]["bin_seconds"])
                draw_trace(ax[i, j], x, dt, f"{label}   /   {mv} mV   /   {cap}")
    fig.text(
        0.035,
        0.036,
        "Frequency shift is relative to each trace median. A recurrent screen calls for waveform review. It cannot identify a trap.",
        fontsize=9.2,
        color=MUTED,
    )
    fig.savefig(dest / "captures.png")
    plt.close(fig)


def performance(src, dest):
    rows = list(csv.DictReader((src / "panels.csv").open()))
    inj = list(csv.DictReader((src / "injection_summary.csv").open()))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.9))
    fig.subplots_adjust(left=0.089, right=0.965, top=0.716, bottom=0.21, wspace=0.30)
    fig.text(
        0.034,
        0.89,
        "Sensitivity depends on the signal and background",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.035,
        0.827,
        "Left  /  simulated recurring targets      •      Right  /  known switching added to full measured A1 records",
        fontsize=10.5,
        color=MUTED,
    )
    for a in ax:
        style(a)
        a.set_ylim(-0.025, 1.085)
        a.set_yticks([0, 0.25, 0.50, 0.75, 1])
        a.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    for k, label, color in [
        ("score", "Recurrence screen", TEAL),
        ("persistent_split", "Persistent split", ORANGE),
    ]:
        r = [a for a in rows if a["panel"] == "target" and a["method"] == k]
        x = [int(a["case"][3:]) for a in r]
        y = [float(a["fraction"]) for a in r]
        if k == "score":
            ax[0].plot(x, y, "o-", color=color, ms=5, lw=2, label=label)
        else:
            ax[0].plot(
                x, y, "s--", color=color, ms=8, mfc="none", mew=1.4, lw=1.4, label=label
            )
    ax[0].set_xticks(x)
    ax[0].set_title("Flagged fraction", loc="left", pad=8)
    ax[0].set_xlabel("Level gap / noise RMS")
    ax[0].legend(loc="lower right", fontsize=9, frameon=False)
    r = [a for a in inj if a["background"] == "all"]
    for k, label, color in [
        ("gap_and_time_match", "Amplitude and time match", TEAL),
        ("shifted_match", "Half-record time shift", ORANGE),
    ]:
        x = [int(a["ppm"]) / 1e4 for a in r]
        y = [int(a[k]) / int(a["n"]) for a in r]
        ax[1].plot(x, y, "o-", color=color, ms=6, lw=2, label=label)
    ax[1].set_xticks(x)
    ax[1].set_title("Recovered fraction", loc="left", pad=8)
    ax[1].set_xlabel("Added gap (% of median frequency)")
    ax[1].legend(
        loc="center right", bbox_to_anchor=(1, 0.34), fontsize=9, frameon=False
    )
    fig.text(
        0.035,
        0.04,
        "The two panels have different endpoints. Neither estimates sensitivity to native RTN in the chip.",
        fontsize=9.4,
        color=MUTED,
    )
    fig.savefig(dest / "performance.png")
    plt.close(fig)


def run(dest, folder=DATA, src=ROOT / "results"):
    dest.mkdir(exist_ok=True, parents=True)
    examples(folder, dest)
    performance(src, dest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    run(cli.parse_args().out)
