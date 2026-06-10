# PCB Signal Integrity Analyzer

A Python tool for automated PCB trace analysis — calculates characteristic impedance, propagation delay, and power delivery network (PDN) impedance profile. Generates a visual report and JSON output.

## Features

- **Microstrip & Stripline impedance** using IPC/Hammerstad-Jensen models
- **Propagation delay** estimation per trace
- **PDN impedance profile** across 1 kHz – 1 GHz
- **IPC compliance check** against target impedance with tolerance
- **Visual report** (multi-panel PNG) + structured JSON output

## Example Output

![SI Report](si_report.png)

## Installation

```bash
pip install numpy matplotlib scipy
```

## Usage

```bash
python si_analyzer.py
```

Edit the `traces` and `pdn` dictionaries in `__main__` to match your board stackup.

### Trace Config Fields

| Field | Description | Unit |
|---|---|---|
| `name` | Net/signal name | — |
| `type` | `microstrip` or `stripline` | — |
| `width` | Trace width | mm |
| `height` | Dielectric height (microstrip) or plane-to-plane (stripline) | mm |
| `thickness` | Copper thickness | mm |
| `er` | Relative permittivity of dielectric | — |
| `length` | Trace length | mm |
| `target_Z0` | Desired impedance | Ω |
| `tolerance_ohm` | Acceptable deviation | Ω |

## Skills Demonstrated

- PCB Design & IPC Standards
- Signal Integrity (SI) & Power Integrity (PI) Analysis
- Python / NumPy / Matplotlib
- Automated design validation

## Author

Muhammad Hassan — Electronics Engineer  
[LinkedIn](https://linkedin.com/in/muhammad-hassan-msc)
