"""Read archived trajectories without starting or modifying a solver run."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, font_manager
from model import STRESSES, reference, analysis

for font in Path("/usr/share/texmf/fonts/opentype/public/lm").glob("lmroman10-*.otf"):
    font_manager.fontManager.addfont(str(font))
plt.rcParams.update({"font.family": "serif", "font.serif": ["Latin Modern Roman","DejaVu Serif"],
                     "mathtext.fontset": "cm", "font.size": 12})


def save(fig, folder, name):
    for ax in fig.axes:
        ax.grid(alpha=.22)
        ax.set_axisbelow(True)
    fig.tight_layout()
    for ext in ("png","svg"):
        fig.savefig(folder/f"{name}.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def read(folder, name):
    with (folder/name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def transitions(rows):
    return [(u,v) for u,v in zip(rows,rows[1:])
            if u.get("negative_eigenvalues") != v.get("negative_eigenvalues")]


def riks_axes(ax, label):
    ax.locator_params(axis="x", nbins=5)
    ax.set(xlabel=label, ylabel=r"Normalized load $\lambda/\lambda_{\mathrm{cr},1}$")
    ax.axhline(1., color="0.35", ls="--", lw=1., zorder=1)


def trajectory(p, folder, rows, out):
    # Preserve arc order, including turns and unloading.
    fig, axes = plt.subplots(1,2,figsize=(11,4.5))
    load = [float(r["LPF_over_LPF_cr"]) for r in rows]
    for ax, (key, label) in zip(axes, abscissas(p)):
        compare = key == "shortening_AB_over_a"
        ax.plot([float(r[key]) for r in rows], load, lw=1.5,
                label="Corners AB" if compare else None)
        if compare:
            ax.plot([float(r["mean_shortening_x_over_a"]) for r in rows], load,
                    "--", color="tab:orange", lw=1.5, label="Edge mean")
        riks_axes(ax, label)
        if "negative_eigenvalues" in rows[0]:
            counts = [int(r["negative_eigenvalues"]) for r in rows]
            for n in sorted(set(counts)):
                segment = [r for r,c in zip(rows,counts) if c == n]
                ax.scatter([float(r[key]) for r in segment],
                           [float(r["LPF_over_LPF_cr"]) for r in segment],
                           s=12, label=f"{n} negative", color=plt.cm.tab10(n%10))
            for u,v in transitions(rows):
                ax.plot([float(u[key]),float(v[key])],
                        [float(u["LPF_over_LPF_cr"]),float(v["LPF_over_LPF_cr"])],
                        "ko-", markerfacecolor="none", markersize=7)
        if compare or "negative_eigenvalues" in rows[0]:
            ax.legend(fontsize=9)
    fig.suptitle(analysis(p)+"   "+folder.name+"   "+p["riks"]["material_model"])
    save(fig,out,folder.name+"_trajectory")


def abscissas(p):
    q = p["reference_loading"]
    if q["sigma_x_MPa"]:
        x = "shortening_AB_over_a", r"Longitudinal shortening $\Delta a/a$"
    elif q["sigma_y_MPa"]:
        x = "shortening_AD_over_b", r"Shortening $-v_D/b$"
    else:
        x = "shear_AD", r"Corner displacement $u_D/b$"
    return (x, ("max_abs_w_over_h", r"Total $\max |w|/h$"))


def report(p, which, folders, stage, trajectories=None):
    out = folders[0].parent/stage
    out.mkdir(exist_ok=True)
    summary = []
    ref = reference(p)
    previous = None
    if which == "riks" and stage == "convergence":
        fig, axes = plt.subplots(1,2,figsize=(11,4.5))
        for ax, (key, label) in zip(axes, abscissas(p)):
            riks_axes(ax, label)
            if key == "shortening_AB_over_a":
                ax.set_title("Corners AB (solid)     Edge mean (dashed)", fontsize=10)
    for folder in folders:
        mesh = json.loads((folder/"mesh.json").read_text())
        row = dict(mesh=folder.name, elements=mesh["num_quad9"], dofs=mesh["shell_dofs"])
        if which == "lba":
            modes = read(folder,"Plate_LBA_modes.csv")
            first = next((m for m in modes if m["positive_mode"]=="1"), None)
            if first is None:
                raise ValueError(f"No positive factor at {folder}. Check loads and requested modes")
            value = float(first["load_factor"])
            row.update(LPF=value, k=first["k"])
            row.update({key: first[key] for key in STRESSES})
            row.update(Ncr_MN_m=first["Ncr_MN_m"], Pcr_MN=first["Pcr_MN"])
            row.update(reference_LPF=ref, difference_pct=100*(value/ref-1) if ref else None)
            if stage == "figures":
                fig, ax = plt.subplots(figsize=(7,4))
                ax.bar([r["NUME_ORDRE"] for r in modes], [float(r["load_factor"]) for r in modes])
                ax.set(xlabel="MED order",ylabel="Signed load factor",title=folder.name)
                save(fig,out,folder.name+"_modes")
        else:
            rows = (trajectories[folder] if trajectories is not None
                    else read(folder,"Plate_Riks_trajectory.csv"))
            peak = max(rows, key=lambda r: float(r["LPF"]))
            value = float(peak["LPF"])
            brackets = transitions(rows)
            onset = next((r for r in rows if float(r["max_eq_plastic_strain"])>1.e-10),{})
            row.update(max_recorded_LPF=value, last_LPF=rows[-1]["LPF"],
                       LPF_cr=peak["LPF_cr"],
                       max_recorded_LPF_over_LPF_cr=peak["LPF_over_LPF_cr"],
                       last_LPF_over_LPF_cr=rows[-1]["LPF_over_LPF_cr"],
                       last_max_abs_w_over_h=rows[-1]["max_abs_w_over_h"],
                       first_plastic_LPF=onset.get("LPF"),
                       inertia_changes=len(brackets) if "negative_eigenvalues" in rows[0] else None,
                       first_change_from_LPF=brackets[0][0]["LPF"] if brackets else None,
                       first_change_to_LPF=brackets[0][1]["LPF"] if brackets else None)
            # All components refer to the same frame, including negative compression.
            for prefix, state in (("at_max_LPF", peak), ("last", rows[-1])):
                row.update({prefix+"_"+key: state[key] for key in STRESSES})
            if stage == "figures":
                trajectory(p,folder,rows,out)
            else:
                load = [float(r["LPF_over_LPF_cr"]) for r in rows]
                for ax,(key,_) in zip(axes,abscissas(p)):
                    line, = ax.plot([float(r[key]) for r in rows], load, label=folder.name)
                    if key == "shortening_AB_over_a":
                        ax.plot([float(r["mean_shortening_x_over_a"]) for r in rows],
                                load, "--", color=line.get_color())
        row["change_pct"] = 100*(value/previous-1) if previous else None
        previous = value
        summary.append(row)
    if stage == "figures":
        print("FIGURES",out)
        return
    if which == "lba":
        fig, ax = plt.subplots(figsize=(7,4.5))
        ax.semilogx([r["elements"] for r in summary],[r["LPF"] for r in summary],
                    "o-",label="First positive LBA factor")
        if ref:
            ax.axhline(ref,color="tab:red",ls="--",label="Thin-plate reference")
        ax.set(xlabel="QUAD9 elements",ylabel="Load factor")
        ax.legend()
    else:
        for ax in axes:
            ax.legend(fontsize=9)
    name = "convergence" if len(folders)>1 else "summary_"+folders[0].name
    save(fig,out,name)
    with (out/(name+".csv")).open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    print("SUMMARY",out/(name+".csv"))
