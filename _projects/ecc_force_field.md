---
layout: page
title: "ECC Force Field Development for Ion Channels"
description: "Incorporating mean-field electronic polarization via Electronic Continuum Correction (ECC) and radius-corrected ion Lennard-Jones parameters to reproduce experimental K+ channel I–V curves and selectivity."
img: assets/img/ecc-energy-landscape.png
github: https://github.com/deGrootLab/Charge_Scaling_in_Potassium_Channel_Simulations_paper
importance: 4
category: research
related_publications: true
---

**Collaborators:** Chenggong Hui, Reinier de Vries, Prof. Bert L. de Groot (**Max Planck Institute for Multidisciplinary Sciences**) & Dr. Wojciech Kopec (**QMUL**)  
**Publication:** [Hui, de Vries, Kopec & de Groot, *PNAS* 122(21), e2423866122 (2025)](https://doi.org/10.1073/pnas.2423866122)  
**Parameters & Simulation Inputs:** [GitHub — Charge Scaling in Potassium Channel Simulations](https://github.com/deGrootLab/Charge_Scaling_in_Potassium_Channel_Simulations_paper)

---

### Scientific Challenge

Classical fixed-charge force fields (such as **CHARMM36m** and **Amber14sb**) have long exhibited two persistent discrepancies in molecular dynamics (MD) simulations of potassium ($\mathrm{K}^+$) channels:

1. **Underestimated conductance:** Simulated single-channel $\mathrm{K}^+$ currents are typically an order of magnitude lower than experimental values (~100 pS), forcing simulations to rely on unphysiologically high voltages.
2. **Lower selectivity-filter occupancy:** Simulated selectivity filters (SF) typically alternate between 2-ion and 3-ion states, lower than the near-full occupancy (~3.4–4 ions) observed by anomalous X-ray diffraction.

A central physical omission behind both discrepancies is the absence of **electronic polarization** in standard fixed-charge force fields, which overestimates bare ion–ion electrostatic repulsion inside the tightly packed selectivity filter {% cite hui2025effective %}.

### Approach: Electronic Continuum Correction (ECC) & Radius-Corrected Ions

Using the **Electronic Continuum Correction (ECC)**—which introduces electronic screening in a mean-field manner by scaling formal partial charges of ions and charged amino-acid side chains—we systematically parameterized and benchmarked ECC force fields across **CHARMM36m** and **Amber14sb** on five potassium channels (**NaK2K**, **TRAAK**, **MthK**, **Kv1.2–2.1**, and **KcsA E71A**) {% cite hui2025effective %}:

- **Radius-Corrected Ion Lennard-Jones Parameters:** Naively scaling ion charges inflates cation solvation radii and destroys $\mathrm{K}^+/\mathrm{Na}^+$ selectivity. Using Hamiltonian Replica Exchange (HRE) grid searches, we developed radius-corrected Lennard-Jones ($\sigma$) parameters for $\mathrm{K}^+$, $\mathrm{Na}^+$, and $\mathrm{Cl}^-$ across scaling factors from `1.00` down to `0.65`, preserving first-solvation-shell radii and matching Born-scaled solvation free energies {% cite hui2025effective %}.
- **Selectivity-Filter Tuning for Amber14sb (`Amber14sb-S3`):** HRE analysis revealed that default Amber14sb traps the filter in overly stable states due to strong carbonyl oxygen partial charges (`-0.5679 e`); slightly adjusting the S3 carbonyl oxygen charge to `-0.53 e` balances 3-ion and 4-ion states and restores rapid permeation {% cite hui2025effective %}.

<div class="row justify-content-sm-center">
  <div class="col-sm-12 mt-3 mt-md-0">
    {% include figure.liquid loading="eager" path="assets/img/ecc-iv-curves.png" title="Simulated vs. experimental full I–V curves for NaK2K, TRAAK, and MthK" class="img-fluid rounded z-depth-1" zoomable=true %}
  </div>
</div>
<div class="caption">
  Full current–voltage (I–V) curves simulated purely from atomistic MD across physiological and experimental voltages for NaK2K, TRAAK, and MthK using ECC-CHARMM36m (A–C) and ECC-Amber14sb-S3 (D–F), compared with experimental single-channel recordings (black). Adapted from Hui et al., <i>PNAS</i> (2025), CC BY 4.0.
</div>

### Key Findings

- **13-Fold Conductance Increase & Quantitative I–V Curves:** In **ECC-CHARMM36m** (optimal scaling factor **0.78** with radius-corrected ion LJ parameters), simulated $\mathrm{K}^+$ conductance rises up to 13-fold, reproducing full experimental $I$–$V$ curves across NaK2K, TRAAK, MthK, Kv1.2–2.1, and KcsA E71A at physiological voltages ($\pm 50\text{–}150\text{ mV}$) {% cite hui2025effective %}.
- **Direct Knock-On Driven by Balanced 3-Ion / 4-Ion Energetics:** Reduced ion–ion repulsion lowers the free-energy barrier between 3-$\mathrm{K}^+$ and 4-$\mathrm{K}^+$ filter occupancy states, enabling rapid water-free direct knock-on permeation while preserving robust $\mathrm{K}^+/\mathrm{Na}^+$ selectivity {% cite hui2025effective %}.
- **Atomistic Origin of Inward Rectification:** Permeation-cycle graph analysis in MthK identifies the rate-limiting $\mathrm{WKKK0K} \leftrightarrow \mathrm{WKK0KK}$ transition (S4 $\leftrightarrow$ S3 transfer), whose transition rate is threefold faster at $-150\text{ mV}$ than at $+150\text{ mV}$, explaining intrinsic pore-domain inward rectification {% cite hui2025effective %}.

<div class="row justify-content-sm-center">
  <div class="col-sm-7 mt-3 mt-md-0">
    {% include figure.liquid loading="eager" path="assets/img/ecc-energy-landscape.png" title="Schematic energy landscape between 3 K+ and 4 K+ selectivity filter states with and without ECC polarization" class="img-fluid rounded z-depth-1" zoomable=true %}
  </div>
</div>
<div class="caption">
  Schematic free-energy landscape between 3-K<sup>+</sup> and 4-K<sup>+</sup> selectivity-filter states with polarization off (blue) vs. ECC polarization on (gold): screened ion–ion repulsion lowers the permeation barrier and balances 3-ion and 4-ion populations. Adapted from Hui et al., <i>PNAS</i> (2025), CC BY 4.0.
</div>

### Open-Source Parameters

All charge-scaled topologies, radius-corrected ion Lennard-Jones parameters (CHARMM36m and Amber14sb-S3 across scaling factors), and GROMACS input files are openly available on GitHub:

- [deGrootLab/Charge_Scaling_in_Potassium_Channel_Simulations_paper](https://github.com/deGrootLab/Charge_Scaling_in_Potassium_Channel_Simulations_paper)
- [deGrootLab/Sfilter_Cylinder](https://github.com/deGrootLab/Sfilter_Cylinder) (selectivity-filter analysis scripts)
