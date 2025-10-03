🧬 Androgen Receptor Ligand Discovery with AI-driven Docking
📌 Project Overview

This project explores androgen receptor (AR) ligand discovery by integrating AI-based domain identification and ligand docking simulations. The main goal is to identify potential binding residues in the ligand-binding domain (LBD) of AR and evaluate novel ligands in silico.

Our workflow combines PeSTo (protein self-supervised transformer models for binding site identification), FoldDisco (structural motif search and ligand retrieval), and CNN-enhanced docking pipelines (AutoDock Vina / smina / GNINA) to predict, filter, and benchmark ligand interactions.

⚙️ Pipeline

Domain Identification (PeSTo)

Input: AR protein structure (PDB / UniProt P10275).

Output: Candidate hidden or non-obvious binding residues in the LBD.

Ligand Retrieval (FoldDisco)

Search structurally similar domains across PDB complexes.

Retrieve ligands with similar binding architectures.

Rank motifs using IDF-based coverage scores (rarity-weighted).

Docking & Pose Prediction

Dock retrieved ligands against AR-LBD using smina / GNINA.

Record docking scores:

Binding affinity (ΔG kcal/mol)

Intramolecular strain

CNN pose score & CNN affinity prediction

Result Evaluation

Select best poses based on:

Lowest affinity (most negative ΔG)

Low strain energy

High CNN confidence

Validate with visual inspection and possible MD / MM-GBSA rescoring.
