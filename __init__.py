"""Kinetic analysis of enzyme-triggered phosphorus release from lignin/TPP nanofertilizers.

Re-analysis of the open data of Boarino et al. (2026), Biomacromolecules 27, 3176-3187,
https://doi.org/10.1021/acs.biomac.5c02594 (data: https://doi.org/10.5281/zenodo.19659130).

Modules
-------
data      constants of the release experiment, reading the Zenodo workbooks, tidy tables
models    single-curve and global (shared-plateau) rate laws
fitting   weighted least squares, AICc, standard errors, parametric bootstrap
analysis  every result table of the project
figures   the figures of the report
"""
__version__ = "1.0.0"
