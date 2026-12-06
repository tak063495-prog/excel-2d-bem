"""Plot equilibrium and the independently verified force limit of the horizontal block."""
import json

from run_v1 import HERE


def draw():
    block = json.loads((HERE / "v4.json").read_text())["straight_block"]
    path = block["path"]
    start, stop = path[0]["factor"], path[-1]["factor"]
    def xpos(factor):
        return 80 + 580 * (factor - start) / (stop-start)
    def yrow(accepted):
        return 100 if accepted else 190

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="720" height="320">',
        '<rect width="720" height="320" fill="white"/>',
        '<text x="80" y="38" font-size="18">Horizontal block: fixed-plane strength reduction</text>',
        '<text x="80" y="87" fill="#24744c">Accepted equilibrium</text>',
        '<text x="80" y="177" fill="#b33934">Force-infeasible above limit</text>',
        '<path d="M 80 245 H 660" stroke="#374151"/>',
        '<text x="320" y="305" fill="#374151">Strength factor F</text>',
    ]
    for tick in [1, 1.1, 1.2, 1.3, 1.4]:
        x = xpos(tick)
        svg.append(f'<path d="M {x:.2f} 245 v 6" stroke="#374151"/>')
        svg.append(f'<text x="{x:.2f}" y="270" text-anchor="middle">{tick:.1f}</text>')
    for trial in path:
        x, y = xpos(trial["factor"]), yrow(trial["accepted"])
        color = "#24744c" if trial["accepted"] else "#b33934"
        svg.append(f'<circle cx="{x:.2f}" cy="{y}" r="4" fill="{color}"/>')
    limit = xpos(block["theoretical_F"])
    svg.append(f'<path d="M {limit:.2f} 111 V 235" stroke="#374151" stroke-dasharray="4 4"/>')
    svg.append(f'<text x="{limit-12:.2f}" y="151" text-anchor="end">Analytic limit F = 1.400</text>')
    svg.append(f'<text x="{limit-12:.2f}" y="211" text-anchor="end">Upper trial F = 1.404</text>')
    svg.append("</svg>")
    (HERE / "v4-block-strength.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    draw()
