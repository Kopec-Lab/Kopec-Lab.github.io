---
layout: page
title: "hERG Ion Permeation & Cardiac-Safety Pharmacology"
description: "Computational electrophysiology and ML-assisted prediction of small-molecule inhibition and activation of the hERG potassium channel (Led by Ivan Manoza)."
img: assets/img/herg-toc.jpg
importance: 2
category: research
related_publications: true
---

**Lead researcher:** [Ivan Manoza](/people/) (BBSRC DTP AI in Drug Discovery PhD student, QMUL)  
**Collaborators:** Dr. Vytautas Gapsys (**Johnson & Johnson / Janssen**) & Dr. Wojciech Kopec  
**Preprint:** [Manoza, Gapsys & Kopec, *bioRxiv* (Oct 2026)](https://www.biorxiv.org/content/10.64898/2026.10.21.760785v1)

---

<div class="row justify-content-sm-center">
  <div class="col-sm-12 mt-3 mt-md-0">
    {% include figure.liquid loading="eager" path="assets/img/herg-toc.jpg" title="Computational Electrophysiology Assay of hERG Modulation" class="img-fluid rounded z-depth-1" zoomable=true %}
  </div>
</div>
<div class="caption">
  Atomistic computational electrophysiology of the hERG potassium channel under transmembrane voltage (+300 mV), capturing baseline ion permeation (Apo), conductance enhancement by the fenestration activator PD-118057, and pore blockade by the classical inhibitor Astemizole.
</div>

### Scientific Background

The human *ether-à-go-go*-related gene (**hERG**, Kv11.1) potassium channel is essential for cardiac action potential repolarization. Unintended pharmacological blockade of hERG is one of the leading causes of drug-induced long QT syndrome, arrhythmias, and late-stage drug attrition, whereas small-molecule hERG activators offer therapeutic opportunities for congenital channelopathies. Despite extensive cryo-EM and electrophysiological characterization, linking static drug-bound poses directly to quantitative functional outcomes (block vs. activation and single-channel conductance) remains a major challenge in computational drug discovery.

### Approach & Key Findings

Combining atomistic **computational electrophysiology** molecular dynamics (MD) simulations with machine-learning and structure-based drug-discovery workflows, this project builds a mechanistic, physics-based computational assay for hERG function and modulation {% cite manoza2026computational %}:

- **Ion Permeation & Conductance Asymmetry:** Atomistic MD simulations under applied transmembrane voltage reproduce the characteristic inward/outward single-channel conductance asymmetry of hERG and trace this behavior to the conformational dynamics of selectivity-filter residue **S624** {% cite manoza2026computational %}.
- **Mechanisms of Inhibition:** Simulations of classical hERG inhibitors starting from cryo-EM poses show how compounds anchored in the central cavity sterically occlude $\mathrm{K}^+$ access to the selectivity filter {% cite manoza2026computational %}.
- **Mechanisms of Activation:** Modeling of small-molecule hERG activators (including PD-118057 and PD-307243) supports a lateral fenestration binding mode that increases cavity $\mathrm{K}^+$ occupancy and enhances ion conductance {% cite manoza2026computational %}.
- **AI + Physics Integration:** Ongoing work couples these mechanistic MD observables with ligand-based and structure-based ML models (including co-folding benchmarks and active learning on ChEMBL hERG datasets) to improve cardiac-safety risk assessment in partnership with Johnson & Johnson / Janssen.
