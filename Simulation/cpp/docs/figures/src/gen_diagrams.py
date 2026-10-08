"""Hand-laid diagrams: compartment flows and node network."""
import math
import sys
from pathlib import Path

sys.argv = [sys.argv[0], sys.argv[1]]
OUT = Path(sys.argv[1])
exec((Path(__file__).parent / "gen_figures.py").read_text().split("# ── Figure 2")[0])

EXTRA_RULES = """  .box { fill: var(--surface); stroke: var(--axis); stroke-width: 1.5; }
  .group { fill: none; stroke: var(--axis); stroke-width: 1; stroke-dasharray: 5 4; }
  .name { font-size: 15px; font-weight: 600; }
  .note { font-size: 12px; fill: var(--ink2); }
  .flow { fill: none; stroke-width: 2; }
  .halo { fill: none; stroke: var(--surface); stroke-width: 7; }"""
EXTRA = (f"<style>\n{literalise(EXTRA_RULES, LIGHT)}\n"
         f"  @media (prefers-color-scheme: dark) {{\n{literalise(EXTRA_RULES, DARK)}\n  }}\n</style>")
COLOURS = ["healthy", "infectious", "recovered", "exposed", "growth", "human", "plague", "muted"]


def markers():
    out = ["<defs>"]
    for colour in COLOURS:
        out.append(f'<marker id="arrow-{colour}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
                   f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="var(--{colour})"/></marker>')
    out.append("</defs>")
    return "\n".join(out)


def arrow(d, colour, width=2, dashed=False, both=False, halo=False):
    dash = ' stroke-dasharray="6 4"' if dashed else ""
    start = f' marker-start="url(#arrow-{colour})"' if both else ""
    under = f'<path class="halo" d="{d}"/>' if halo else ""
    return (f'{under}<path class="flow" d="{d}" stroke="var(--{colour})" stroke-width="{width}"{dash}{start} '
            f'marker-end="url(#arrow-{colour})"/>')


def box(x, y, width, height, name, note=None, colour=None, rx=10):
    stroke = f' style="stroke:var(--{colour})"' if colour else ""
    out = [f'<rect class="box" x="{x}" y="{y}" width="{width}" height="{height}" rx="{rx}"{stroke}/>']
    if note:
        out.append(f'<text class="name" x="{x + width / 2}" y="{y + height / 2 - 3}" text-anchor="middle">{name}</text>')
        out.append(f'<text class="note" x="{x + width / 2}" y="{y + height / 2 + 14}" text-anchor="middle">{note}</text>')
    else:
        out.append(f'<text class="name" x="{x + width / 2}" y="{y + height / 2 + 5}" text-anchor="middle">{name}</text>')
    return "\n".join(out)


def label(x, y, text, anchor="middle", cls="note"):
    return f'<text class="{cls}" x="{x}" y="{y}" text-anchor="{anchor}">{text}</text>'


def flea_row(y, title):
    """Box holding clean -> exposed -> infectious flea chips; returns svg and chip centres."""
    centres = {"clean": 300, "exposed": 475, "infectious": 650}
    colours = {"clean": "healthy", "exposed": "exposed", "infectious": "infectious"}
    out = [f'<rect class="group" x="215" y="{y}" width="520" height="100" rx="12"/>',
           label(229, y + 20, title, "start", "lab")]
    for state, cx in centres.items():
        out.append(box(cx - 60, y + 38, 120, 40, state.capitalize(), colour=colours[state], rx=20))
    out.append(arrow(f"M362,{y + 58} L413,{y + 58}", "exposed"))
    out.append(arrow(f"M537,{y + 58} L588,{y + 58}", "infectious"))
    return "\n".join(out), centres


def compartments():
    rats_y, hosted_y, free_y = 120, 262, 476
    parts = [EXTRA, markers(),
             '<text class="title" x="24" y="32">How rats, fleas and people are linked</text>',
             '<text class="sub" x="24" y="54">Each box is a group the model counts; each arrow is a daily flow between groups</text>']
    # Rats
    parts += [box(30, rats_y, 130, 56, "Young rats"),
              box(220, rats_y, 130, 56, "Healthy", "never infected", "healthy"),
              box(410, rats_y, 130, 56, "Sick", "carrying plague", "infectious"),
              box(600, rats_y, 130, 56, "Recovered", "immune for now", "recovered"),
              arrow(f"M162,{rats_y + 28} L218,{rats_y + 28}", "growth"),
              label(190, rats_y + 20, "grow up"),
              arrow(f"M352,{rats_y + 28} L408,{rats_y + 28}", "infectious"),
              arrow(f"M542,{rats_y + 28} L598,{rats_y + 28}", "recovered"),
              label(570, rats_y + 20, "recover"),
              arrow(f"M255,{rats_y - 2} C255,{rats_y - 30} 95,{rats_y - 30} 95,{rats_y - 4}", "growth"),
              label(175, rats_y - 28, "births"),
              arrow(f"M665,{rats_y - 2} C665,{rats_y - 30} 315,{rats_y - 30} 315,{rats_y - 4}", "muted", dashed=True),
              label(490, rats_y - 28, "immunity fades")]
    # Fleas on rats
    hosted_svg, centres = flea_row(hosted_y, "Fleas on rats")
    parts.append(hosted_svg)
    # Sick rat exposes clean fleas: sick box down to the clean -> exposed arrow
    parts.append(arrow(f"M475,{rats_y + 58} L475,{hosted_y + 36}", "infectious", dashed=True))
    parts.append(label(483, rats_y + 122, "feeding on a sick rat", "start"))
    # Infectious fleas bite healthy rats
    parts.append(arrow(f"M650,{hosted_y + 36} L650,{rats_y + 98} L380,{rats_y + 98} L380,{rats_y + 32}", "infectious",
                       dashed=True, halo=True))
    parts.append(label(560, rats_y + 92, "infectious bites"))
    # Fleas on rats <-> free fleas
    parts += [arrow(f"M250,{hosted_y + 102} L250,{free_y - 2}", "healthy"),
              arrow(f"M272,{free_y - 2} L272,{hosted_y + 102}", "healthy"),
              label(284, hosted_y + 144, "drop off", "start"),
              label(284, hosted_y + 160, "climb back on", "start"),
              label(284, hosted_y + 176, "(slower when few rats)", "start")]
    # Plague deaths release fleas
    parts += [arrow(f"M690,{hosted_y + 102} L690,{free_y - 2}", "plague", width=5),
              f'<text class="lab" x="678" y="{hosted_y + 152}" text-anchor="end" style="font-weight:600">Sick rat dies:</text>',
              label(678, hosted_y + 169, "all its fleas fall off at once", "end")]
    # Free fleas
    free_svg, _ = flea_row(free_y, "Free fleas in the nest")
    parts.append(free_svg)
    # Eggs and larvae
    parts += [box(30, free_y + 30, 130, 56, "Larvae", "~2 weeks to adult"),
              arrow(f"M213,{hosted_y + 60} C120,{hosted_y + 60} 95,{hosted_y + 130} 95,{free_y + 28}", "growth"),
              label(150, hosted_y + 116, "eggs"),
              arrow(f"M162,{free_y + 58} L238,{free_y + 58}", "growth")]
    # Humans
    parts += [box(800, free_y + 16, 100, 68, "People", "human model", "human"),
              arrow(f"M737,{free_y + 38} L798,{free_y + 38}", "human"),
              label(768, free_y + 30, "bites"),
              arrow(f"M798,{free_y + 70} C770,{free_y + 70} 770,{free_y + 128} 475,{free_y + 128} L475,{free_y + 80}", "human",
                    dashed=True),
              label(640, free_y + 146, "sick people infect clean free fleas")]
    # Legend
    legend_y = 670
    x = 30
    for colour, text in (("infectious", "disease spreads"), ("growth", "births and growing up"),
                         ("healthy", "fleas move on and off"), ("plague", "plague deaths"),
                         ("human", "link to people")):
        parts.append(f'<line x1="{x}" x2="{x + 26}" y1="{legend_y}" y2="{legend_y}" stroke="var(--{colour})" stroke-width="3"/>')
        parts.append(label(x + 34, legend_y + 4, text, "start", "lab"))
        x += 34 + 7.2 * len(text) + 28
    parts.append(label(30, legend_y + 30, "Dashed arrows push a change of state; solid arrows move animals or fleas. "
                       "When a rat changes group, its fleas move with it.", "start"))
    (OUT / "compartments.svg").write_text(svg(920, 720, "Rat, flea and human compartments",
        "Flow diagram. Young rats grow into healthy rats, which become sick when bitten by infectious fleas, then die or recover. "
        "Fleas ride on rats or live free in the nest, each clean, exposed or infectious. Sick rats expose fleas feeding on them. "
        "When sick rats die, their fleas fall into the free pool. Fleas lay eggs that become larvae and then free fleas. "
        "Free infectious fleas bite people, and sick people infect clean free fleas.",
        "\n".join(parts)))


def network():
    centre_x, centre_y, ring = 300, 290, 150
    neighbours = [(centre_x + ring * math.cos(math.radians(30 + 60 * k)),
                   centre_y + ring * math.sin(math.radians(30 + 60 * k))) for k in range(6)]
    outer = [(centre_x + 2 * ring * math.cos(math.radians(60 * k)) * 0.8,
              centre_y + 2 * ring * math.sin(math.radians(60 * k)) * 0.8) for k in range(6)]
    parts = [EXTRA, markers(),
             '<text class="title" x="24" y="32">Fleas can reach the rats next door</text>',
             '<text class="sub" x="24" y="54">Each place counts its own rats fully and its neighbours\' rats at a small weight</text>']
    for ox, oy in outer:
        for nx, ny in neighbours:
            if math.dist((ox, oy), (nx, ny)) < 1.1 * ring:
                parts.append(f'<line x1="{nx:.1f}" y1="{ny:.1f}" x2="{ox:.1f}" y2="{oy:.1f}" stroke="var(--grid)" stroke-width="1.5"/>')
        parts.append(f'<circle cx="{ox:.1f}" cy="{oy:.1f}" r="16" fill="var(--surface)" stroke="var(--grid)" stroke-width="1.5"/>')
    for nx, ny in neighbours:
        angle = math.atan2(ny - centre_y, nx - centre_x)
        start = (centre_x + 54 * math.cos(angle), centre_y + 54 * math.sin(angle))
        end = (nx - 40 * math.cos(angle), ny - 40 * math.sin(angle))
        parts.append(arrow(f"M{start[0]:.1f},{start[1]:.1f} L{end[0]:.1f},{end[1]:.1f}", "healthy", width=1.5, both=True))
        parts.append(f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="34" fill="var(--surface)" stroke="var(--healthy)" stroke-width="1.5"/>')
        parts.append(label(f"{nx:.1f}", f"{ny + 5:.1f}", "30 rats", cls="lab"))
    parts += [f'<circle cx="{centre_x}" cy="{centre_y}" r="50" fill="var(--surface)" stroke="var(--healthy)" stroke-width="3"/>',
              label(centre_x, centre_y - 4, "Home", cls="name"),
              label(centre_x, centre_y + 14, "30 rats", cls="lab")]
    sum_x = 600
    parts += [label(sum_x, 190, "Rats within reach of a flea at home", "start", "name"),
              label(sum_x, 222, "home rats, counted in full", "start", "lab"),
              label(sum_x + 300, 222, "30", "end", "name"),
              label(sum_x, 248, "6 neighbours x 30 rats x 0.02", "start", "lab"),
              label(sum_x + 300, 248, "+ 3.6", "end", "name"),
              f'<line class="axis" x1="{sum_x}" x2="{sum_x + 300}" y1="262" y2="262"/>',
              label(sum_x, 286, "total", "start", "lab"),
              label(sum_x + 300, 286, "33.6", "end", "name"),
              label(sum_x, 340, "A rat next door counts as one fiftieth", "start"),
              label(sum_x, 356, "of a rat at home (weight 0.02). Free fleas", "start"),
              label(sum_x, 372, "cross between places at the same weight,", "start"),
              label(sum_x, 388, "so plague creeps outward place by place.", "start")]
    (OUT / "network.svg").write_text(svg(940, 530, "Neighbouring places share fleas",
        "A home node with 30 rats ringed by six neighbours of 30 rats each, linked by thin two-way arrows. "
        "Rats within reach at home are 30 plus 6 times 30 times 0.02, giving 33.6.",
        "\n".join(parts)))


compartments()
network()
