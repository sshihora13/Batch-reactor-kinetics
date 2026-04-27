# 🧪 Kinetic Parameter Estimation in a Batch Reactor — Python Analysis

> Recreating chemical engineering lab results using Python — converting raw conductivity data into kinetic parameters through data analysis and visualization.

---

## 📌 Overview

This project reproduces the full analysis from a **Chemical Reaction Engineering (CRE) lab experiment** conducted at **Otto von Guericke Universität Magdeburg**.

The experiment studied the **hydrolysis of acetic anhydride** in an isothermal batch reactor at three temperatures. The original analysis was done manually in Excel — this project automates the entire workflow in Python.

**Reaction:**
```
(CH₃CO)₂O  +  H₂O  →  2 CH₃COOH       ΔHR = −55.5 kJ/mol
```

---

## 🎯 Objectives

- Convert raw conductivity measurements into acetic acid concentration
- Fit multiple rate law models to experimental data
- Determine the best-fit reaction order (α)
- Estimate **Activation Energy (EA)** and **Collision Factor (k∞)** using the Arrhenius Law
- Automate generation of all 14 graphs using Python

---

## 📊 Results Summary

| Rate Law         | EA (J/mol)  | k∞ (s⁻¹)    | Avg R²  |
|------------------|-------------|-------------|---------|
| Power Law α = 1  | 40,882.68   | 12,303.65   | 0.9988  |
| Power Law α = 0.9| 36,592.32   | 4,485.62    | 0.9986  |
| Power Law α = 1.1| 41,212.64   | 40,677.46   | 0.9995  |
| Autocatalytic    | 22,884.47   | 24,633.22   | 0.9764  |

✅ **Best fit: α = 1** (average R² = 0.9988)  
✅ **EA = 41,373 J/mol**  
✅ **k∞ = 12,303 s⁻¹**

---

## 📈 Graphs Generated

| Graph | Description |
|-------|-------------|
| Graph 1 | Acetic acid concentration vs time at 30, 40, 50°C |
| Graph 2 | Power law F(C) vs time for α = 1 |
| Graph 3 | Power law (α ≠ 1) at 30°C |
| Graph 4 | Power law (α ≠ 1) at 40°C |
| Graph 5 | Power law (α ≠ 1) at 50°C |
| Graph 6 | Autocatalytic approach |
| Graphs 7–14 | Linearized Arrhenius plots for each rate law model |

---

## 🗂️ Project Structure

```
📁 batch-reactor-kinetics/
│
├── plot.py              ← Main Python script (all graphs)
├── README.md            ← This file
│
└── 📁 outputs/          ← All 14 generated graphs
    ├── graph1_concentration_vs_time.png
    ├── graph2_power_law_alpha1.png
    ├── graph3_power_law_30C.png
    ├── graph4_power_law_40C.png
    ├── graph5_power_law_50C.png
    ├── graph6_autocatalytic.png
    ├── graph7_arrhenius_Autocatalytic.png
    ├── graph8_arrhenius_alpha_1.4.png
    ├── graph9_arrhenius_alpha_1.3.png
    ├── graph10_arrhenius_alpha_1.2.png
    ├── graph11_arrhenius_alpha_1.1.png
    ├── graph12_arrhenius_alpha_1.0.png
    ├── graph13_arrhenius_alpha_0.9.png
    └── graph14_arrhenius_alpha_0.8.png
```

---

## ⚙️ Installation & Usage

### 1. Clone the repository
```bash
git clone https://github.com/sshihora13/batch-reactor-kinetics.git
cd batch-reactor-kinetics
```

### 2. Create a virtual environment
```bash
python -m venv .venv
```

Activate it:
- **Windows:** `.venv\Scripts\activate`
- **Mac/Linux:** `source .venv/bin/activate`

### 3. Install dependencies
```bash
pip install numpy matplotlib scipy
```

### 4. Run the script
```bash
python plot.py
```

All 14 graphs will be saved to the `outputs/` folder automatically.

---

## 🧠 Theory & Methods

### Rate Laws Tested

**Power Law (α = 1):**
```
F(C) = -ln(1 - cAc / 2cA0) = k·t
```

**Power Law (α ≠ 1):**
```
F(C) = (cA0 - 0.5·cAc)^(1-α) / (α-1)  -  cA0^(1-α) / (α-1)  =  k·t
```

**Autocatalytic:**
```
F(C) = ln[ (√(2cA0) + √cAc) / (√(2cA0) - √cAc) ]  =  √(2·KAc·cA0) · k · t
```

**Arrhenius (linearized):**
```
ln(k) = -EA/R · (1/T) + ln(k∞)
```

### Key Constants
| Symbol | Value | Description |
|--------|-------|-------------|
| cA0 | 0.192 mol/L | Initial concentration of acetic anhydride |
| KAc | 10⁻⁴·⁷⁵ mol/L | Dissociation equilibrium constant |
| R | 8.314 J/mol·K | Universal gas constant |

---

## 🐍 Python Concepts Used

| Concept | Where Used |
|---------|-----------|
| `numpy arrays` | Storing and computing on experimental data |
| `def` functions | Reusable F(C) calculations for each rate law |
| `boolean masking` | Selecting kinetic region (0–300 s) |
| `matplotlib` | Plotting and saving all graphs |
| `scipy.stats.linregress` | Arrhenius linear regression |
| `os.path.join` | Cross-platform file saving |
| `f-strings` | Unique filenames for each graph |
| `enumerate` & `zip` | Clean looping over datasets |

---

## 🔬 Experimental Setup

- **Reactor:** Jacketed isothermal batch reactor
- **Reactant:** 10 mL acetic anhydride + 540 mL deionised water
- **Temperatures:** 30°C, 40°C, 50°C
- **Measurement:** Conductivity recorded every 15s (0–300s), then every 30s until equilibrium
- **Conversion:** Conductivity → concentration using calibration equation (range: 0.0006–0.5 mol/L)

---

## 📚 References

1. A. Seidel-Morgenstern, *Laboratory Guide: Estimation of Kinetic Parameters in a Batch Reactor*, Otto von Guericke Universität Magdeburg, 2007
2. Levenspiel, O. *Chemical Reaction Engineering*, Wiley & Sons, 1999

---

## 👨‍🔬 Author

**Satyambhai Shihora**  
Chemical Engineering Student — Otto von Guericke Universität Magdeburg  
[LinkedIn]([https://linkedin.com/in/your-profile](https://www.linkedin.com/in/satyamshihora/))

---

## 📝 License

This project is open source and available under the [MIT License](LICENSE).
