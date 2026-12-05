---
layout: page
title: "The Dark Channelome: Hunting for Hidden Ion Channels"
description: "UKRI BBSRC Pioneer Award project combining AlphaFold structure prediction, pore biophysics (CHAP), and computational electrophysiology to discover uncharacterized ion channels."
img: assets/img/dark-channelome-workflow.jpg
importance: 1
category: research
---

**Funding:** **UKRI BBSRC Pioneer Award** (2026–2028, Sole PI: Dr. Wojciech Kopec)  
**Status:** **We are hiring!** We currently have an open **Postdoctoral Research Associate (PDRA)** position in London to lead this work — please contact [w.kopec@qmul.ac.uk](mailto:w.kopec@qmul.ac.uk) for informal inquiries.

---

<div class="row justify-content-sm-center">
  <div class="col-sm-12 mt-3 mt-md-0">
    {% include figure.liquid loading="eager" path="assets/img/dark-channelome-workflow.jpg" title="From Predicted Structures to Functional Channel Discovery" class="img-fluid rounded z-depth-1" zoomable=true %}
  </div>
</div>
<div class="caption">
  Three-stage computational discovery pipeline for the Dark Channelome: from AlphaFold-predicted oligomeric assemblies through CHAP pore biophysics triage to atomistic computational electrophysiology (CompEl) and FAIR validation packets.
</div>

### Scientific Background

Large families of uncharacterized human transmembrane proteins (such as the **TMEM** family) likely conceal undiscovered ion channels with vital physiological and disease roles—the **"Dark Channelome."** Sequence homology alone often misses structurally convergent pores, while experimental screening of hundreds of poorly characterized membrane proteins is prohibitively slow.

### Three-Stage Discovery Pipeline

Funded by a **UKRI BBSRC Pioneer Award**, this project bridges frontier deep-learning structure prediction with rigorous, physics-based membrane biophysics:

1. **AlphaFold-Generated Structural "Universe" (~300–500 assemblies):** Systematic oligomeric structure prediction across target transmembrane protein families (TMEMs), followed by automated membrane placement and structural ranking.
2. **Pore Biophysics Classification with CHAP (~30–50 shortlisted):** Automated pore profiling—quantifying pore radius, lining hydrophobicity, and wetting free energy ($\Delta G$)—to triage candidate assemblies into *unlikely*, *non-conductive pore*, and *likely conductive pore* classes.
3. **Computational Electrophysiology (CompEl) Simulations (6–8 detailed candidates):** Atomistic MD simulations under transmembrane voltage to compute current–voltage ($I$–$V$) curves and test ion selectivity ($\mathrm{K}^+$, $\mathrm{Na}^+$, $\mathrm{Cl}^-$), rigorously benchmarked against positive controls (known ion channels) and negative controls (non-channel membrane proteins).

### FAIR Deliverables & Experimental Validation

- Open, FAIR-compliant datasets of ranked membrane-protein assemblies, pore metrics, $I$–$V$ curves, and biophysical *"rules of no conduction."*
- Validation-ready structural and biophysical packets driving targeted experimental electrophysiology validation of the top 1–2 candidate channels.
