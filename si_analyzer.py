"""
PCB Signal Integrity Analyzer
==============================
Automates impedance calculation, crosstalk estimation, and
power delivery analysis for PCB traces. Generates a full
visual report with plots.

Author: Muhammad Hassan
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import json
import os

# ── Constants ────────────────────────────────────────────────────────────────
SPEED_OF_LIGHT = 3e8  # m/s
EPSILON_0 = 8.854e-12  # F/m
MU_0 = 4 * np.pi * 1e-7  # H/m


# ── Impedance Calculations ───────────────────────────────────────────────────

def microstrip_impedance(w, h, t, er):
    """
    Calculate characteristic impedance of a microstrip trace.

    Args:
        w  : trace width (mm)
        h  : dielectric height (mm)
        t  : trace thickness (mm)
        er : relative permittivity of dielectric

    Returns:
        Z0 (Ohm), effective_er
    """
    w, h, t = w * 1e-3, h * 1e-3, t * 1e-3  # convert to meters

    # Effective width correction for trace thickness
    w_eff = w + (t / np.pi) * (1 + np.log(2 * h / t)) if t > 0 else w

    u = w_eff / h

    # Effective dielectric constant (Hammerstad-Jensen)
    er_eff = (er + 1) / 2 + (er - 1) / 2 * (1 + 12 / u) ** -0.5

    # Characteristic impedance
    if u < 1:
        Z0 = (60 / np.sqrt(er_eff)) * np.log(8 / u + u / 4)
    else:
        Z0 = (120 * np.pi) / (np.sqrt(er_eff) * (u + 1.393 + 0.667 * np.log(u + 1.444)))

    return round(Z0, 2), round(er_eff, 4)


def stripline_impedance(w, b, t, er):
    """
    Calculate characteristic impedance of a stripline.

    Args:
        w  : trace width (mm)
        b  : distance between ground planes (mm)
        t  : trace thickness (mm)
        er : relative permittivity

    Returns:
        Z0 (Ohm)
    """
    w, b, t = w * 1e-3, b * 1e-3, t * 1e-3

    # IPC-2141 approximation
    d = b - t
    w_eff = w + (t / np.pi) * (1 + np.log(4 * np.pi * w / t)) if t > 0 else w

    Z0 = (60 / np.sqrt(er)) * np.log(4 * b / (0.67 * np.pi * (0.8 * w_eff + t)))
    return round(Z0, 2)


def propagation_delay(er_eff, length_mm):
    """
    Calculate propagation delay for a trace.

    Args:
        er_eff     : effective dielectric constant
        length_mm  : trace length in mm

    Returns:
        delay in picoseconds
    """
    v = SPEED_OF_LIGHT / np.sqrt(er_eff)  # phase velocity
    delay = (length_mm * 1e-3) / v * 1e12  # ps
    return round(delay, 2)


# ── Crosstalk Estimation ─────────────────────────────────────────────────────

def estimate_crosstalk(Z0, freq_hz, spacing_mm, length_mm, er_eff):
    """
    Estimate near-end crosstalk (NEXT) coefficient between parallel traces.

    Args:
        Z0         : characteristic impedance (Ohm)
        freq_hz    : signal frequency (Hz)
        spacing_mm : edge-to-edge spacing (mm)
        length_mm  : coupled length (mm)

    Returns:
        NEXT (dB)
    """
    s = spacing_mm * 1e-3
    l = length_mm * 1e-3
    v = SPEED_OF_LIGHT / np.sqrt(er_eff)
    td = l / v  # time delay

    # Simplified lumped NEXT coefficient
    Kb = 0.1 * np.exp(-2 * s / (spacing_mm * 1e-3 + 1e-6))  # rough model
    NEXT_dB = 20 * np.log10(Kb + 1e-9)
    return round(NEXT_dB, 2)


# ── Power Delivery Network ───────────────────────────────────────────────────

def pdn_impedance(freq_array, R, L, C_bulk, C_bypass):
    """
    Compute PDN impedance profile over frequency.

    Args:
        freq_array : array of frequencies (Hz)
        R          : trace resistance (Ohm)
        L          : trace inductance (H)
        C_bulk     : bulk capacitance (F)
        C_bypass   : bypass capacitance (F)

    Returns:
        |Z(f)| array in Ohm
    """
    omega = 2 * np.pi * freq_array
    Z_bulk   = 1 / (1j * omega * C_bulk)
    Z_bypass = 1 / (1j * omega * C_bypass)
    Z_cap    = Z_bulk * Z_bypass / (Z_bulk + Z_bypass)  # parallel caps
    Z_total  = R + 1j * omega * L + Z_cap
    return np.abs(Z_total)


# ── Reporting ────────────────────────────────────────────────────────────────

def analyze_traces(trace_configs):
    """
    Analyze a list of trace configurations and return results.

    Args:
        trace_configs : list of dicts with trace parameters

    Returns:
        list of result dicts
    """
    results = []
    for cfg in trace_configs:
        ttype = cfg.get("type", "microstrip")
        if ttype == "microstrip":
            Z0, er_eff = microstrip_impedance(cfg["width"], cfg["height"],
                                              cfg["thickness"], cfg["er"])
        else:
            Z0 = stripline_impedance(cfg["width"], cfg["height"],
                                     cfg["thickness"], cfg["er"])
            er_eff = cfg["er"]

        delay = propagation_delay(er_eff, cfg["length"])
        tolerance = abs(Z0 - cfg.get("target_Z0", 50))
        within_spec = tolerance <= cfg.get("tolerance_ohm", 5)

        results.append({
            "name"        : cfg["name"],
            "type"        : ttype,
            "Z0_ohm"      : Z0,
            "er_eff"      : er_eff,
            "delay_ps"    : delay,
            "delta_Z0"    : round(tolerance, 2),
            "within_spec" : within_spec,
        })
    return results


def generate_report(trace_configs, pdn_params, output_dir="."):
    """Generate a multi-panel visual report."""

    results = analyze_traces(trace_configs)

    fig = plt.figure(figsize=(16, 12))
    fig.patch.set_facecolor("#0f1923")
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.38)

    title_kw = dict(color="white", fontsize=11, fontweight="bold", pad=10)
    tick_kw  = dict(colors="#aaaaaa")

    # ── Panel 1: Impedance bar chart ─────────────────────────────────────────
    ax1 = fig.add_subplot(gs[0, :2])
    ax1.set_facecolor("#1a2535")
    names  = [r["name"] for r in results]
    z_vals = [r["Z0_ohm"] for r in results]
    colors = ["#2ecc71" if r["within_spec"] else "#e74c3c" for r in results]
    bars   = ax1.bar(names, z_vals, color=colors, edgecolor="#ffffff22", width=0.5)
    ax1.axhline(50, color="#f39c12", linestyle="--", linewidth=1.5, label="Target 50 Ω")
    ax1.axhline(45, color="#e74c3c", linestyle=":", linewidth=1, alpha=0.6)
    ax1.axhline(55, color="#e74c3c", linestyle=":", linewidth=1, alpha=0.6)
    ax1.set_ylabel("Impedance (Ω)", color="#aaaaaa")
    ax1.set_title("Trace Characteristic Impedance", **title_kw)
    ax1.tick_params(axis="both", **tick_kw)
    ax1.legend(facecolor="#1a2535", labelcolor="white", fontsize=8)
    for bar, val in zip(bars, z_vals):
        ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
                 f"{val}Ω", ha="center", va="bottom", color="white", fontsize=8)

    # ── Panel 2: Propagation delay ───────────────────────────────────────────
    ax2 = fig.add_subplot(gs[0, 2])
    ax2.set_facecolor("#1a2535")
    delays = [r["delay_ps"] for r in results]
    ax2.barh(names, delays, color="#3498db", edgecolor="#ffffff22")
    ax2.set_xlabel("Delay (ps)", color="#aaaaaa")
    ax2.set_title("Propagation Delay", **title_kw)
    ax2.tick_params(axis="both", **tick_kw)

    # ── Panel 3: PDN impedance profile ───────────────────────────────────────
    ax3 = fig.add_subplot(gs[1, :2])
    ax3.set_facecolor("#1a2535")
    freqs = np.logspace(3, 9, 500)
    pdn_fn_params = {k: v for k, v in pdn_params.items() if k != "target_mohm"}
    Z_pdn = pdn_impedance(freqs, **pdn_fn_params)
    ax3.semilogx(freqs / 1e6, Z_pdn * 1000, color="#9b59b6", linewidth=2)
    ax3.axhline(pdn_params.get("target_mohm", 10), color="#f39c12",
                linestyle="--", linewidth=1.5, label="Target impedance")
    ax3.set_xlabel("Frequency (MHz)", color="#aaaaaa")
    ax3.set_ylabel("Impedance (mΩ)", color="#aaaaaa")
    ax3.set_title("Power Delivery Network Impedance Profile", **title_kw)
    ax3.tick_params(axis="both", **tick_kw)
    ax3.legend(facecolor="#1a2535", labelcolor="white", fontsize=8)
    ax3.grid(True, alpha=0.15)

    # ── Panel 4: Compliance summary ───────────────────────────────────────────
    ax4 = fig.add_subplot(gs[1, 2])
    ax4.set_facecolor("#1a2535")
    pass_count = sum(1 for r in results if r["within_spec"])
    fail_count = len(results) - pass_count
    wedges, texts, autotexts = ax4.pie(
        [pass_count, fail_count],
        labels=["Pass", "Fail"],
        colors=["#2ecc71", "#e74c3c"],
        autopct="%1.0f%%",
        startangle=90,
        textprops={"color": "white"},
    )
    ax4.set_title("IPC Compliance Summary", **title_kw)

    fig.suptitle("PCB Signal Integrity Analysis Report", color="white",
                 fontsize=15, fontweight="bold", y=0.98)

    out_path = os.path.join(output_dir, "si_report.png")
    plt.savefig(out_path, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close()
    print(f"[✓] Report saved → {out_path}")

    # Also save JSON results
    json_path = os.path.join(output_dir, "si_results.json")
    with open(json_path, "w") as f:
        json.dump([{k: bool(v) if isinstance(v, (bool, __import__("numpy").bool_)) else v for k, v in r.items()} for r in results], f, indent=2)
    print(f"[✓] JSON results → {json_path}")

    return results


# ── Entry Point ──────────────────────────────────────────────────────────────

if __name__ == "__main__":

    # Example trace configurations (microstrip and stripline)
    traces = [
        {"name": "DDR4_CLK",   "type": "microstrip", "width": 0.127, "height": 0.2,
         "thickness": 0.035, "er": 4.3, "length": 80,  "target_Z0": 50, "tolerance_ohm": 5},
        {"name": "USB3_DIFF+", "type": "microstrip", "width": 0.15,  "height": 0.2,
         "thickness": 0.035, "er": 4.3, "length": 45,  "target_Z0": 45, "tolerance_ohm": 5},
        {"name": "PCIe_TX",    "type": "stripline",  "width": 0.1,   "height": 0.4,
         "thickness": 0.035, "er": 4.3, "length": 120, "target_Z0": 50, "tolerance_ohm": 5},
        {"name": "HDMI_D0",    "type": "microstrip", "width": 0.12,  "height": 0.18,
         "thickness": 0.035, "er": 4.5, "length": 60,  "target_Z0": 50, "tolerance_ohm": 5},
        {"name": "ETH_1G",     "type": "microstrip", "width": 0.13,  "height": 0.2,
         "thickness": 0.035, "er": 4.3, "length": 95,  "target_Z0": 50, "tolerance_ohm": 5},
    ]

    # PDN parameters
    pdn = {
        "R"         : 0.01,       # 10 mΩ trace resistance
        "L"         : 1e-9,       # 1 nH inductance
        "C_bulk"    : 470e-6,     # 470 µF bulk cap
        "C_bypass"  : 100e-9,     # 100 nF bypass cap
        "target_mohm": 10,
    }

    results = generate_report(traces, pdn, output_dir=".")

    print("\n── Trace Analysis Results ──────────────────────────────")
    for r in results:
        status = "✓ PASS" if r["within_spec"] else "✗ FAIL"
        print(f"  {r['name']:15s}  Z0={r['Z0_ohm']:6.1f}Ω  "
              f"Δ={r['delta_Z0']:4.1f}Ω  Delay={r['delay_ps']:6.1f}ps  [{status}]")
