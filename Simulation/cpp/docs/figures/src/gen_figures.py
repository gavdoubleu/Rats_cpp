"""Generate the article SVG figures from the model maths."""
import math
import sys
from pathlib import Path

import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from single_node import PARAMS  # noqa: E402
import run_cpp  # noqa: E402

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

# Figures are written against var(--name) roles, then literalised to light hex so viewers
# without CSS variable support (librsvg, Inkscape, IDE previews) draw them correctly.
# Browsers in dark mode swap each light hex for its dark step via attribute selectors.
LIGHT = dict(surface="#fcfcfb", ink="#0b0b0b", ink2="#52514e", muted="#898781", grid="#e1e0d9",
             axis="#c3c2b7", healthy="#2a78d6", infectious="#eb6834", recovered="#1baf7a",
             exposed="#eda100", growth="#008300", human="#4a3aa7", plague="#e34948",
             shade="rgba(235,104,52,0.10)")
DARK = dict(surface="#1a1a19", ink="#ffffff", ink2="#c3c2b7", muted="#898781", grid="#2c2c2a",
            axis="#383835", healthy="#3987e5", infectious="#d95926", recovered="#199e70",
            exposed="#c98500", growth="#008300", human="#9085e9", plague="#e66767",
            shade="rgba(217,89,38,0.16)")

CLASS_RULES = """  text { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; fill: var(--ink); }
  .title { font-size: 17px; font-weight: 600; }
  .sub { font-size: 13px; fill: var(--ink2); }
  .tick { font-size: 12px; fill: var(--muted); font-variant-numeric: tabular-nums; }
  .lab { font-size: 13px; fill: var(--ink2); }
  .grid { stroke: var(--grid); stroke-width: 1; }
  .axis { stroke: var(--axis); stroke-width: 1; }
  .line { fill: none; stroke-width: 2; stroke-linejoin: round; stroke-linecap: round; }"""


def literalise(text, palette):
    for role, colour in palette.items():
        text = text.replace(f"var(--{role})", colour)
    return text


def dark_rules():
    rules = [literalise(CLASS_RULES, DARK)]
    for role, light in LIGHT.items():
        dark = DARK[role]
        if dark == light:
            continue
        rules.append(f'    [fill="{light}"] {{ fill: {dark}; }} [stroke="{light}"] {{ stroke: {dark}; }}\n'
                     f'    [style*="fill:{light}"] {{ fill: {dark} !important; }} '
                     f'[style*="stroke:{light}"] {{ stroke: {dark} !important; }}')
    return "\n".join(rules)


STYLE = (f"<style>\n{literalise(CLASS_RULES, LIGHT)}\n"
         f"  @media (prefers-color-scheme: dark) {{\n{dark_rules()}\n  }}\n</style>")


def svg(width, height, title, desc, body):
    return literalise(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" role="img" aria-labelledby="t d">\n'
        f'<title id="t">{title}</title>\n<desc id="d">{desc}</desc>\n{STYLE}\n'
        f'<rect width="{width}" height="{height}" fill="var(--surface)"/>\n{body}\n</svg>\n', LIGHT)


def path(xs, ys):
    return "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys))


class Axes:
    def __init__(self, left, top, width, height, x_range, y_range):
        self.left, self.top, self.width, self.height = left, top, width, height
        self.x0, self.x1 = x_range
        self.y0, self.y1 = y_range

    def px(self, x):
        return self.left + (np.asarray(x) - self.x0) / (self.x1 - self.x0) * self.width

    def py(self, y):
        return self.top + self.height - (np.asarray(y) - self.y0) / (self.y1 - self.y0) * self.height

    def frame(self, x_ticks, y_ticks, x_fmt=str, y_fmt=str, x_grid=False):
        parts = []
        for y in y_ticks:
            yy = self.py(y)
            parts.append(f'<line class="grid" x1="{self.left}" x2="{self.left + self.width}" y1="{yy:.1f}" y2="{yy:.1f}"/>')
            parts.append(f'<text class="tick" x="{self.left - 8}" y="{yy + 4:.1f}" text-anchor="end">{y_fmt(y)}</text>')
        base = self.top + self.height
        parts.append(f'<line class="axis" x1="{self.left}" x2="{self.left + self.width}" y1="{base}" y2="{base}"/>')
        for x in x_ticks:
            xx = self.px(x)
            if x_grid:
                parts.append(f'<line class="grid" x1="{xx:.1f}" x2="{xx:.1f}" y1="{self.top}" y2="{base}"/>')
            parts.append(f'<text class="tick" x="{xx:.1f}" y="{base + 18}" text-anchor="middle">{x_fmt(x)}</text>')
        return "\n".join(parts)


# ── Figure 2: Erlang stages ─────────────────────────────────────────────────
def erlang():
    days = np.linspace(0, 80, 400)
    mean = 1 / PARAMS["rat_maturation_rate"]
    pdf = lambda k: (k / mean) ** k * days ** (k - 1) * np.exp(-k * days / mean) / math.factorial(k - 1)
    ax = Axes(70, 80, 600, 260, (0, 80), (0, 0.06))
    one, four = pdf(1), pdf(4)
    body = [f'<text class="title" x="24" y="32">How long a young rat takes to grow up</text>',
            f'<text class="sub" x="24" y="54">Share of pups reaching adulthood on each day, average wait 20 days</text>',
            ax.frame(range(0, 81, 10), [0, 0.02, 0.04, 0.06], y_fmt=lambda v: f"{v * 100:.0f}%"),
            f'<line class="axis" stroke-dasharray="4 4" x1="{ax.px(20):.1f}" x2="{ax.px(20):.1f}" y1="{ax.top}" y2="{ax.top + ax.height}"/>',
            f'<text class="tick" x="{ax.px(20) + 6:.1f}" y="{ax.top + 12}">average</text>',
            f'<path class="line" stroke="var(--muted)" d="{path(ax.px(days), ax.py(one))}"/>',
            f'<path class="line" stroke="var(--healthy)" d="{path(ax.px(days), ax.py(four))}"/>',
            f'<text class="lab" x="{ax.px(2.5):.1f}" y="{ax.py(0.05) - 4:.1f}">One stage: many grow up</text>',
            f'<text class="lab" x="{ax.px(2.5):.1f}" y="{ax.py(0.05) + 13:.1f}">far too soon</text>',
            f'<text class="lab" x="{ax.px(31):.1f}" y="{ax.py(0.042):.1f}" style="fill:var(--healthy)">Four stages: most grow up</text>',
            f'<text class="lab" x="{ax.px(31):.1f}" y="{ax.py(0.042) + 17:.1f}" style="fill:var(--healthy)">close to day 20</text>',
            f'<text class="tick" x="{ax.left + ax.width / 2}" y="{ax.top + ax.height + 40}" text-anchor="middle">Days since birth</text>']
    (OUT / "erlang_stages.svg").write_text(svg(720, 400, "Time to adulthood: one stage versus four",
        "Two curves of time to adulthood with a 20 day average. One stage peaks at day zero and decays; four stages form a hump near day 20.",
        "\n".join(body)))


# ── Figure 3: attachment saturation ─────────────────────────────────────────
def attachment():
    rats = np.linspace(0, 50, 300)
    half = PARAMS["flea_attachment_half_saturation"]
    frac = rats / (rats + half)
    ax = Axes(70, 80, 600, 260, (0, 50), (0, 1))
    typical = 31.8
    body = ['<text class="title" x="24" y="32">How quickly a free flea finds a rat</text>',
            '<text class="sub" x="24" y="54">Flea\'s finding speed as a share of its top speed, against rats within reach</text>',
            ax.frame(range(0, 51, 10), [0, 0.25, 0.5, 0.75, 1], y_fmt=lambda v: f"{v * 100:.0f}%"),
            f'<path class="line" stroke="var(--healthy)" d="{path(ax.px(rats), ax.py(frac))}"/>',
            f'<line class="axis" stroke-dasharray="4 4" x1="{ax.px(half):.1f}" x2="{ax.px(half):.1f}" y1="{ax.py(0.5):.1f}" y2="{ax.top + ax.height}"/>',
            f'<circle cx="{ax.px(half):.1f}" cy="{ax.py(0.5):.1f}" r="5" fill="var(--healthy)" stroke="var(--surface)" stroke-width="2"/>',
            f'<text class="lab" x="{ax.px(half) + 10:.1f}" y="{ax.py(0.5) + 18:.1f}">8.75 rats: half speed</text>',
            f'<circle cx="{ax.px(typical):.1f}" cy="{ax.py(typical / (typical + half)):.1f}" r="5" fill="var(--healthy)" stroke="var(--surface)" stroke-width="2"/>',
            f'<text class="lab" x="{ax.px(typical):.1f}" y="{ax.py(typical / (typical + half)) + 24:.1f}" text-anchor="middle">Healthy nest, ~32 rats: 78%</text>',
            f'<text class="tick" x="{ax.left + ax.width / 2}" y="{ax.top + ax.height + 40}" text-anchor="middle">Rats within reach</text>']
    (OUT / "attachment_curve.svg").write_text(svg(720, 400, "Flea attachment slows as rats die out",
        "Curve of A over A plus 8.75, rising from zero to near one. Half speed at 8.75 rats; a healthy nest of 32 rats gives 78 percent.",
        "\n".join(body)))


# ── Figure 4: dead-rat cascade (real single-node run) ───────────────────────
MEDIEVAL_RUN = Path(__file__).resolve().parents[3] / "configs" / "medieval_run" / "run.yaml"
# Slower detachment and a larger larval cap give ~2.5 fleas per rat at the disease-free
# state; with medieval defaults (~0.5 per rat) a lone nest cannot sustain plague.
CASCADE_OVERRIDES = {"flea_detachment_rate": 0.5, "fleas_per_rat": 35.0}


def cascade():
    # Real C++ binary, one isolated node, medieval parameters and round-down rule, no seasons.
    t_end = 120
    medieval = yaml.safe_load(MEDIEVAL_RUN.read_text())["ode_params"]
    ode_params = {name: value for name, value in medieval.items() if "seasonality" not in name}
    ode_params.update(CASCADE_OVERRIDES)
    initial_state = run_cpp.seeded(run_cpp.disease_free_state(ode_params), 1.0, infectious_fleas=2.5)
    days, states = run_cpp.run(initial_state, t_end, ode_params)
    series = states.T
    index = run_cpp.ix
    juvenile_start = index["J0"]
    healthy = (series[index["RS"]] + series[index["RR"]]
               + series[juvenile_start:juvenile_start + run_cpp.N_JUV].sum(axis=0))
    infected = series[index["RI"]]
    free_inf = series[index["FI"]]
    peak = days[np.argmax(free_inf)]
    above = days[free_inf > 0.5 * free_inf.max()]
    top = Axes(80, 84, 590, 170, (0, t_end), (0, 35))
    bottom = Axes(80, 324, 590, 140, (0, t_end), (0, 20))
    body = ['<text class="title" x="24" y="32">When the rats die, the fleas go looking</text>',
            '<text class="sub" x="24" y="54">One nest after a single infected rat arrives (model output, no seasons)</text>']
    for ax in (top, bottom):
        body.append(f'<rect x="{ax.px(above[0]):.1f}" y="{ax.top}" width="{ax.px(above[-1]) - ax.px(above[0]):.1f}" height="{ax.height}" fill="var(--shade)"/>')
    body += [top.frame([], [0, 10, 20, 30]),
             f'<text class="lab" x="{top.left}" y="{top.top - 10}">Rats in the nest</text>',
             f'<path class="line" stroke="var(--healthy)" d="{path(top.px(days), top.py(healthy))}"/>',
             f'<path class="line" stroke="var(--infectious)" d="{path(top.px(days), top.py(infected))}"/>',
             f'<text class="lab" x="{top.px(4):.1f}" y="{top.py(healthy[0]) - 8:.1f}" style="fill:var(--healthy)">Healthy rats</text>',
             f'<text class="lab" x="{top.px(31):.1f}" y="{top.py(infected.max()) - 6:.1f}" style="fill:var(--infectious)">Sick rats</text>',
             bottom.frame(range(0, t_end + 1, 20), [0, 10, 20]),
             f'<text class="lab" x="{bottom.left}" y="{bottom.top - 10}">Free infectious fleas, no host</text>',
             f'<path class="line" stroke="var(--infectious)" d="{path(bottom.px(days), bottom.py(free_inf))}"/>',
             f'<text class="lab" x="{bottom.px(above[-1]) + 8:.1f}" y="{bottom.py(free_inf.max()) + 4:.1f}">Peak risk to people, day {peak:.0f}</text>',
             f'<text class="tick" x="{bottom.left + bottom.width / 2}" y="{bottom.top + bottom.height + 40}" text-anchor="middle">Days since plague arrived</text>']
    (OUT / "dead_rat_cascade.svg").write_text(svg(720, 520, "Rats die, free infectious fleas rise",
        f"Two stacked charts over 120 days. Healthy rats crash from about {healthy[0]:.0f} to {healthy.min():.0f}; sick rats peak near {infected.max():.0f}. Free infectious fleas peak at about {free_inf.max():.0f} near day {peak:.0f}.",
        "\n".join(body)))
    print(f"cascade: FI peak {free_inf.max():.1f} on day {peak:.0f}, healthy start {healthy[0]:.1f}, min {healthy.min():.2f}")


# ── Figure 5: seasonality ───────────────────────────────────────────────────
def seasonality():
    day = np.linspace(0, 365, 366)
    birth = 1 + 0.3 * np.sin(2 * np.pi * (day - 80.75) / 365)
    death = 1 + 0.3 * np.sin(2 * np.pi * (day - 263.75) / 365)
    ax = Axes(70, 80, 600, 250, (0, 365), (0.6, 1.4))
    month_starts = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]
    month_names = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
    body = ['<text class="title" x="24" y="32">Summer for breeding, winter for dying</text>',
            '<text class="sub" x="24" y="54">Seasonal multiplier applied to the average rate</text>',
            ax.frame([], [0.7, 1.0, 1.3], y_fmt=lambda v: f"{v:.1f}x"),
            f'<path class="line" stroke="var(--growth)" d="{path(ax.px(day), ax.py(birth))}"/>',
            f'<path class="line" stroke="var(--plague)" d="{path(ax.px(day), ax.py(death))}"/>']
    for start, name in zip(month_starts, month_names):
        body.append(f'<text class="tick" x="{ax.px(start + 15):.1f}" y="{ax.top + ax.height + 18}" text-anchor="middle">{name}</text>')
    for peak_day, label, colour in ((172, "Midsummer", "--growth"), (355, "Midwinter", "--plague")):
        body.append(f'<circle cx="{ax.px(peak_day):.1f}" cy="{ax.py(1.3):.1f}" r="5" fill="var({colour})" stroke="var(--surface)" stroke-width="2"/>')
        body.append(f'<text class="tick" x="{ax.px(peak_day):.1f}" y="{ax.py(1.3) - 12:.1f}" text-anchor="middle">{label}</text>')
    body += [f'<text class="lab" x="{ax.px(105):.1f}" y="{ax.py(1.26):.1f}" text-anchor="end" style="fill:var(--growth)">Births</text>',
             f'<text class="lab" x="{ax.px(290):.1f}" y="{ax.py(1.26):.1f}" text-anchor="end" style="fill:var(--plague)">Deaths</text>']
    (OUT / "seasonality.svg").write_text(svg(720, 380, "Seasonal birth and death multipliers",
        "Two sine curves over a calendar year between 0.7x and 1.3x. Births peak at midsummer, deaths at midwinter.",
        "\n".join(body)))


# ── Figure 7: rat fate ──────────────────────────────────────────────────────
def rat_fate():
    total = PARAMS["rat_death_rate"] + PARAMS["rat_recovery_rate"] + PARAMS["rat_natural_death_rate"]
    plague = round(100 * PARAMS["rat_death_rate"] / total)
    recover = round(100 * PARAMS["rat_recovery_rate"] / total)
    other = 100 - plague - recover
    colours = ["--plague"] * plague + ["--recovered"] * recover + ["--muted"] * other
    body = ['<text class="title" x="24" y="32">What happens to 100 sick rats</text>']
    for index, colour in enumerate(colours):
        row, col = divmod(index, 10)
        body.append(f'<circle cx="{48 + col * 26}" cy="{72 + row * 26}" r="10" fill="var({colour})"/>')
    for row_y, colour, count, text in ((92, "--plague", plague, "die of plague, within about a week"),
                                       (160, "--recovered", recover, "recover, immune for about 4 months"),
                                       (228, "--muted", other, "die of other causes first")):
        body.append(f'<circle cx="{316}" cy="{row_y - 5}" r="7" fill="var({colour})"/>')
        body.append(f'<text class="title" x="332" y="{row_y}">{count}</text>')
        body.append(f'<text class="lab" x="360" y="{row_y}">{text}</text>')
    (OUT / "rat_fate.svg").write_text(svg(620, 330, "Fate of 100 infected rats",
        f"Grid of 100 dots: {plague} die of plague, {recover} recover, {other} die of other causes.",
        "\n".join(body)))


for make in (erlang, attachment, cascade, seasonality, rat_fate):
    make()
