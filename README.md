# Vibrational Localization in a Disordered One-Dimensional Chain

## Overview

This project investigates the vibrational properties of a finite one-dimensional disordered harmonic chain. Motivated by Dyson’s classic 1953 analysis of infinite disordered chains, this work explores the finite-size analogue through numerical simulation.

By constructing and diagonalizing the dynamical matrix of a random-mass spring chain, we compute the eigenvalue spectrum and quantify mode localization using the Inverse Participation Ratio (IPR). The results demonstrate frequency-dependent localization behavior characteristic of one-dimensional disordered systems.

---

## Physical Model

We consider:

- A one-dimensional chain of \( N \) masses  
- Nearest-neighbor harmonic coupling  
- Random mass disorder  
- Linear small oscillations  

The equations of motion are written in matrix form:

\[
M \ddot{x} = -K x
\]

where disorder enters through the diagonal mass matrix \( M \).  
Diagonalization of the dynamical matrix yields eigenfrequencies and normal modes.

---

## Objectives

- Compute eigenfrequencies of a finite disordered chain  
- Analyze spectral structure under disorder  
- Quantify localization using IPR  
- Study realization-dependent fluctuations  
- Connect localization trends to thermal and vibrational transport physics  

---

## Methodology

1. Construct the dynamical matrix for a random-mass chain  
2. Numerically diagonalize to obtain eigenvalues and eigenvectors  
3. Compute the Inverse Participation Ratio (IPR):

\[
\text{IPR} = \sum_i |u_i|^4
\]

4. Perform averaging over multiple disorder realizations  
5. Visualize spectral and localization behavior  

The IPR provides a measure of spatial confinement:
- Low IPR → extended mode  
- High IPR → localized mode  

---


## Key Results

- Low-frequency modes remain relatively extended.  
- High-frequency modes exhibit stronger localization.  
- Localization strength increases toward the upper spectral edge.  
- Single realizations show fluctuations; ensemble averaging reveals systematic trends.  
- The finite chain captures essential features of disorder-induced vibrational localization.

---

## Applications

The findings connect to:

- Phonon localization in disordered solids  
- Thermal transport in amorphous materials  
- Defect-induced vibrational modes in crystals  
- Raman and infrared signatures of disorder  
- Disorder-engineered thermal materials  

---

## How to Run

### Compile the C++ simulation

```bash
g++ src/main.cpp -o run


