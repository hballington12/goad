<div align="center">

# GOAD - Geometric Optics with Aperture Diffraction

<img src="https://raw.githubusercontent.com/hballington12/goad/python/assets/goad_cover.png" alt="GOAD beam tracing and diffraction around a particle" width="420">

<!-- badges: start -->
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Crates.io](https://img.shields.io/crates/v/goad)](https://crates.io/crates/goad)
[![docs.rs](https://img.shields.io/docsrs/goad)](https://docs.rs/goad)
[![PyPI](https://img.shields.io/pypi/v/goad-py)](https://pypi.org/project/goad-py/)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.jqsrt.2026.110177-blue)](https://doi.org/10.1016/j.jqsrt.2026.110177)
<!-- badges: end -->

</div>

GOAD is a Rust-based physical-optics hybrid light scattering model based on geometric optics with aperture diffraction. It computes the 2D Mueller matrix by using geometric optics and a polygon clipping algorithm to compute the electric field on the particle surface. The surface field is then mapped to the far-field on the basis of the electromagnetic equivalence theorem, which takes the form of a vector surface integral diffraction equation. Green's theorem is used to reduce the surface integral to a line integral around the contours of outgoing beam cross sections, which leads to fast computations compared to some other methods. Compared to the [PBT](https://github.com/hballington12/pbt) method, GOAD uses a beam clipping algorithm instead of ray backtracing on a meshed geometry, which makes the computation more accurate and faster if the particle has smooth planar surfaces.

<div align="center">

> **📖 Reference Paper**
> If you use this code in your work, please cite:
> [Geometric Optics with Aperture Diffraction](https://doi.org/10.1016/j.jqsrt.2026.110177)
> *H. Ballington*
> [JQSRT 367, 110177 (2027)](https://doi.org/10.1016/j.jqsrt.2026.110177)

---

For documentation, see the [wiki](https://hballington12.github.io/goad/).

</div>
