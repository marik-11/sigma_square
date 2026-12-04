# Enumerating integers whose sum of divisors is a square

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24841814.svg)](https://doi.org/10.5281/zenodo.24841814)

This repository contains the Python and C implementations and computational data accompanying the paper:

**Mark Kim, "Enumerating integers whose sum of divisors is a square" (December 4, 2026).**

The paper studies the enumeration of integers \(n\le X\) for which the sum-of-divisors function \(\sigma(n)\) is a perfect square. It introduces a search-tree algorithm based on the largest prime factor and squarefree parts, with pruning and lookup optimizations.

The implementation counts \(1\,979\,846\,639\) such integers up to \(10^{14}\) in approximately 14 minutes on one CPU core.
