"""Plot the saved time histories. Requires matplotlib only for this figure."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def main():
    directory = Path(__file__).resolve().parent
    figure, axes = plt.subplots(1, 3, figsize=(12, 3.6), layout="constrained")
    cases = (
        ("terzaghi", "Terzaghi", "mean_excess_pressure_kPa", "reference_mean_pressure_kPa", "Mean excess pressure (kPa)"),
        ("mandel", "Mandel", "probe_pressure_kPa", "reference_pressure_kPa", "Probe excess pressure (kPa)"),
        ("cryer", "Cryer (sphere)", "center_pressure_kPa", "reference_pressure_kPa", "Center excess pressure (kPa)"),
    )
    for ax, (name, title, actual, reference, label) in zip(axes, cases):
        with np.load(directory / "traces" / (name + ".npz"), allow_pickle=False) as archive:
            data = dict(zip(archive["columns"], archive["values"].T))
        ax.plot(data["time_s"], data[reference], color="#192c40", linewidth=2.1, label="Series solution")
        ax.plot(data["time_s"], data[actual], color="#c94c19", linewidth=1.5, linestyle="--", label="BEM")
        ax.set(xlabel="Time (s)", ylabel=label, title=title)
        ax.grid(axis="y", color="#dddddd", linewidth=.6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False)
    figure.savefig(directory / "pressure_histories.png", dpi=180)
    plt.close(figure)


if __name__ == "__main__":
    main()
