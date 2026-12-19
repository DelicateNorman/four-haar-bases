"""Plot recorded diagnostics, rather than regenerating samples."""

from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt

text = Path("check_output.txt").read_text()
fig, (a, b) = plt.subplots(1, 2, figsize=(9.3, 4))
fig.subplots_adjust(left=0.085, right=0.985, bottom=0.19, top=0.765, wspace=0.24)
navy = "#19334D"
q = np.arange(1, 10)
for i, (n, clr) in enumerate(
    zip(
        (512, 2048, 8192, 32768),
        ("#be531d", "#aa82ae", "#117d8f", "#154974"),
        strict=True,
    )
):
    for ax, name in zip(
        (a, b), ["max output distances", "coupling errors"], strict=True
    ):
        values = np.fromstring(
            re.search(str(n) + r" [^\n]*?" + name + r" \[([^\]]+)\]", text)[1], sep=" "
        )
        ax.plot(
            q,
            values,
            marker=["d", "s", "^", "o"][i],
            ms=4,
            lw=1.7,
            color=clr,
            label=f"n = {n:,}",
        )
a.plot(q, (1 + 4 * q / 3) ** (-0.5), "--", color="#55575e", label="Limit bound")
for ax, name in zip(
    (a, b), ["Largest amplitude distance", "Error against ideal columns"], strict=True
):
    ax.set_title(name, loc="left", color=navy, fontweight="bold", pad=10, fontsize=12)
    ax.grid(axis="y", color="#e3e9ee")
    ax.set_xticks(q)
    ax.set_xlabel("Correction round", color=navy)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(colors=navy)
    ax.spines["bottom"].set_color("#d9e3eb")
a.set_ylim(0.245, 0.69)
b.set_ylim(0, 0.435)
fig.legend(
    *a.get_legend_handles_labels(),
    loc="upper center",
    ncol=5,
    frameon=False,
    fontsize=10,
    bbox_to_anchor=(0.52, 0.988),
)
fig.savefig("rounds.png", dpi=180)
