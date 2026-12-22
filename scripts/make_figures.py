"""Redraw the repository's figures from the model, into docs/.

The figures that were here before had no code: a script made them once and was
not kept, so nothing could regenerate or check them. Worse, their numbers come
from a parameter set this repository later rejected (lesson 24): the maximum
selectivity they show, 0.78, is not what the accepted set gives. A figure that
disagrees with the calibration section of its own README is worse than no
figure, so they are replaced by these.

    python3 scripts/make_figures.py [output_dir]

No dose or threshold here is chosen to look right. The dose is the one the
model itself says is most selective, and every panel title is checked against
the numbers printed when this runs.
"""
import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))
from dnarepair.repair import (RepairParams, survival, cumulative_toll,
                              simulate_reversion)
from dnarepair.calibration import CALIBRATED_BOTH, feasible_sets

BLUE, RED, GREY = "#2B5D8A", "#B5342C", "#6B6B6B"
NCYC = 6


def main(outdir="docs"):
    out = pathlib.Path(outdir); out.mkdir(parents=True, exist_ok=True)
    P = RepairParams(**CALIBRATED_BOTH)

    doses = np.linspace(0, 12, 400)
    sv_c = np.array([survival(d, True, False, P) for d in doses])
    sv_d = np.array([survival(d, False, False, P) for d in doses])
    i = int(np.argmax(sv_c - sv_d))
    DOSE = float(round(doses[i], 2))
    print(f"most selective dose {DOSE}: competent {sv_c[i]:.3f}, "
          f"deficient {sv_d[i]:.3f}, gap {sv_c[i]-sv_d[i]:.3f}")

    arms = [("ninguno", False, False), ("platino", True, False),
            ("PARPi", False, True), ("ambos", True, True)]
    bars = {n: (survival(DOSE if p else 0.0, True, q, P),
                survival(DOSE if p else 0.0, False, q, P))
            for n, p, q in arms}
    for n, v in bars.items():
        print(f"  {n:9s} competent {v[0]:.2f}  deficient {v[1]:.2f}")

    # The tumour kill is a range, not a number: every set below is compatible
    # with the same published anchors, and none of them is measured.
    sets = feasible_sets()
    kills = np.array([-np.log10(max(survival(DOSE, False, True,
                                             RepairParams(**s)), 1e-9) ** NCYC)
                      for s in sets])
    lo, med, hi = np.percentile(kills, [5, 50, 95])
    print(f"tumour kill over {len(sets)} compatible sets: {lo:.1f} to {hi:.0f} "
          f"orders, median {med:.1f}")

    revs = [1e-4, 1e-3, 1e-2, 1e-1]
    traj = {r: simulate_reversion(r, DOSE, n_cycles=NCYC, params=P) for r in revs}
    recs = [0.5, 0.7, 0.9]
    tolls = {r: cumulative_toll(DOSE, n_cycles=NCYC, recovery=r, params=P)
             for r in recs}
    ends = {r: tolls[r]["normal_tissue"][-1] for r in recs}
    print("normal tissue left at cycle 6:", {k: round(v, 3) for k, v in ends.items()})

    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9,
                         "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 200, "savefig.bbox": "tight"})
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(7.0, 5.4))

    a.plot(doses, sv_c, color=BLUE, lw=2, label="HR competente")
    a.plot(doses, sv_d, color=RED, lw=2, ls="--", label="HR deficiente")
    a.fill_between(doses, sv_d, sv_c, color=BLUE, alpha=0.12)
    a.axvline(DOSE, color=GREY, lw=0.9, ls=":")
    a.annotate(f"máx. diferencia {sv_c[i]-sv_d[i]:.2f}\nen dosis {DOSE:g}",
               xy=(DOSE, 0.46), xytext=(DOSE + 2.2, 0.62), fontsize=7, color=GREY,
               arrowprops=dict(arrowstyle="-", color=GREY, lw=0.8))
    a.set_xlabel("Dosis (unidades arbitrarias)")
    a.set_ylabel("Fracción superviviente")
    a.set_title("La ventana es estrecha y se cierra")
    a.legend(fontsize=7, frameon=False)
    a.margins(0.04)

    x = np.arange(len(arms)); w = 0.38
    b.bar(x - w/2, [bars[n][0] for n, _, _ in arms], w, color=BLUE,
          label="HR competente")
    b.bar(x + w/2, [bars[n][1] for n, _, _ in arms], w, color=RED, hatch="//",
          edgecolor="white", label="HR deficiente")
    for k, (n, _, _) in enumerate(arms):
        for j, off in enumerate((-w/2, w/2)):
            b.text(k + off, bars[n][j] + 0.04, f"{bars[n][j]:.2f}", ha="center",
                   fontsize=7, color=GREY)
    b.set_xticks(x); b.set_xticklabels([n for n, _, _ in arms])
    b.set_ylabel("Fracción superviviente")
    b.set_title("La célula sana paga en los tres brazos")
    b.legend(fontsize=7, frameon=False, ncol=2)
    b.set_ylim(0, 1.45)

    for r, col in zip(revs, ["#17375E", BLUE, "#7FA6C9", RED]):
        c.semilogy(traj[r]["burden"], color=col, lw=1.6, label=f"{r:.0e}")
    c.axhspan(1e-6, 0.01, color=GREY, alpha=0.12)
    c.text(0.97, 0.12, "por debajo\nde detección", transform=c.transAxes,
           ha="right", fontsize=7, color=GREY)
    c.set_xlabel(f"Intervalo ({NCYC} ciclos, luego observación)")
    c.set_ylabel("Carga tumoral")
    c.set_title("El nadir visible no distingue nada")
    c.legend(title="fracción revertante", fontsize=7, title_fontsize=7,
             ncol=2, frameon=False)
    c.set_ylim(1e-6, 4)

    for r, col in zip(recs, ["#7FA6C9", BLUE, "#17375E"]):
        h = tolls[r]["normal_tissue"]
        d.plot(range(len(h)), h, "o-", color=col, lw=1.6, ms=4)
        d.text(len(h) - 1 + 0.15, h[-1], f"recuperación {r}", fontsize=7,
               color=col, va="center")
    lowest = min(ends.values())
    d.set_ylim(lowest - 0.055, 1.008)
    d.text(0.02, 0.02,
           f"en estos {NCYC} ciclos el tumor cae entre {lo:.1f} y {hi:.0f} órdenes "
           f"según los\nparámetros (mediana {med:.0f}). Nadie los ha medido.",
           transform=d.transAxes, fontsize=7, color=RED, va="bottom")
    d.set_xlabel("Ciclo de tratamiento")
    d.set_ylabel("Tejido sano que queda")
    d.set_title("El peaje se estabiliza, no desaparece")
    d.set_xlim(-0.3, NCYC + 2.6)

    for ax, L in zip([a, b, c, d], "abcd"):
        ax.text(-0.16, 1.04, L, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom")
    fig.tight_layout()
    p = out / "synthetic_lethality.png"
    fig.savefig(p)
    plt.close(fig)
    print("wrote", p)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "docs")
