"""Plots of allele frequencies by generation, population, allele and replicate."""

from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

# Eight colours that stay distinguishable with colour blindness, in fixed order.
COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600",
           "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
OTHER = "#9c9c9c"   # alleles after the eighth
TEXT = "#191919"
MUTED = "#666666"


def unique(rows, column):
    """Different values of a column, in the order in which they appear."""
    return list(dict.fromkeys(row[column] for row in rows))


def allele_colours(rows):
    """Give each allele a colour. Alleles after the eighth are all grey."""
    return {allele: COLOURS[i] if i < len(COLOURS) else OTHER
            for i, allele in enumerate(unique(rows, "allele"))}


def select(rows, populations=None, alleles=None, replicates=None):
    """Keep only the rows with these populations, alleles and replicates."""
    for column, wanted in [("population", populations), ("allele", alleles),
                           ("replicate", replicates)]:
        if wanted:
            known = unique(rows, column)
            for value in wanted:
                if value not in known:
                    raise ValueError(f"no {column} {value!r} in the results; choose from "
                                     f"{', '.join(map(str, known))}")
            rows = [row for row in rows if row[column] in wanted]
    if not rows:
        raise ValueError("no results left to plot: these filters never occur together")
    return rows


def lines(rows, *columns):
    """Group rows into lines: {values of columns: (generations, frequencies)}."""
    result = {}
    for row in rows:
        x, y = result.setdefault(tuple(row[c] for c in columns), ([], []))
        x.append(row["generation"])
        y.append(row["frequency"])
    return result


def mean_line(rows, population, allele):
    """Mean frequency over the replicates, for every generation."""
    values = {}
    for row in rows:
        if row["population"] == population and row["allele"] == allele:
            values.setdefault(row["generation"], []).append(row["frequency"])
    generations = sorted(values)
    return generations, [sum(values[g]) / len(values[g]) for g in generations]


def draw(ax, line, **style):
    """Draw one line, or a dot if the population exists for one generation only."""
    generations, frequencies = line
    if len(generations) == 1:
        style.update(marker="o", markersize=6, clip_on=False)
    ax.plot(generations, frequencies, **style)


def make_grid(row_count, column_count, generations):
    """Empty panels that share both axes."""
    figure = Figure(figsize=(max(6, 3 * column_count + 1), 2.3 * row_count + 1.4),
                    layout="constrained")
    axes = figure.subplots(row_count, column_count, sharex=True, sharey=True,
                           squeeze=False)
    for ax in axes.flat:
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlim(min(generations), max(max(generations), min(generations) + 1))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
        ax.grid(color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#c8c8c8")
        ax.tick_params(colors=MUTED, labelsize=9)
    figure.supxlabel("Generation", color=TEXT, fontsize=11)
    figure.supylabel("Allele frequency", color=TEXT, fontsize=11)
    return figure, axes


def plot_by_allele(rows, colours=None):
    """One panel per population and allele, one thin line per replicate."""
    colours = colours or allele_colours(rows)
    populations, alleles = unique(rows, "population"), unique(rows, "allele")
    replicates = unique(rows, "replicate")
    figure, axes = make_grid(len(populations), len(alleles), unique(rows, "generation"))
    data = lines(rows, "population", "allele", "replicate")

    for i, population in enumerate(populations):
        for j, allele in enumerate(alleles):
            ax = axes[i][j]
            ax.set_title(f"{population}: allele {allele}", fontsize=10, color=TEXT, loc="left")
            for replicate in replicates:
                if (population, allele, replicate) in data:
                    draw(ax, data[population, allele, replicate], color=colours[allele],
                         linewidth=1.2 if len(replicates) > 1 else 2,
                         alpha=max(0.15, min(1, 4 / len(replicates))))
            if len(replicates) > 1:
                draw(ax, mean_line(rows, population, allele), color=TEXT, linewidth=2)

    if len(replicates) > 1:
        figure.legend(handles=[
            Line2D([], [], color=MUTED, linewidth=1.2, alpha=0.6,
                   label=f"each of {len(replicates)} replicates (in the allele's colour)"),
            Line2D([], [], color=TEXT, linewidth=2, label="mean of the replicates"),
        ], loc="outside upper left", ncols=2, frameon=False, fontsize=9)
    else:
        figure.suptitle(f"Replicate {replicates[0]}", x=0.01, ha="left", fontsize=11,
                        color=TEXT)
    return figure


def plot_by_replicate(rows, limit=4, colours=None):
    """One panel per population and replicate, one coloured line per allele.

    Only the first `limit` replicates are drawn, so the panels stay readable.
    """
    colours = colours or allele_colours(rows)
    populations, alleles = unique(rows, "population"), unique(rows, "allele")
    replicates = unique(rows, "replicate")
    shown = replicates[:limit]
    figure, axes = make_grid(len(populations), len(shown), unique(rows, "generation"))
    data = lines(rows, "population", "replicate", "allele")

    for i, population in enumerate(populations):
        for j, replicate in enumerate(shown):
            ax = axes[i][j]
            ax.set_title(f"{population}: replicate {replicate}", fontsize=10, color=TEXT,
                         loc="left")
            for allele in alleles:
                if (population, replicate, allele) in data:
                    draw(ax, data[population, replicate, allele], color=colours[allele],
                         linewidth=2)

    handles = [Line2D([], [], color=colours[a], linewidth=2, label=f"allele {a}")
               for a in alleles if colours[a] != OTHER]
    if any(colours[a] == OTHER for a in alleles):
        handles.append(Line2D([], [], color=OTHER, linewidth=2, label="other alleles"))
    title = None
    if len(shown) < len(replicates):
        title = f"First {len(shown)} of {len(replicates)} replicates"
    figure.legend(handles=handles, loc="outside upper left", ncols=min(len(handles), 3),
                  frameon=False, fontsize=9, title=title, alignment="left")
    return figure
