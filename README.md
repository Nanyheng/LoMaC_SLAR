# High-Dimensional SLAR: Open-Source Code Repository

This repository contains the MATLAB implementation accompanying the paper:

> Nanyi Zheng, William A. Sands, and Jing-Mei Qiu.  
> *A Mass, Momentum, and Energy Conserving Semi-Lagrangian Adaptive-Rank (SLAR) Method for the Vlasov-Poisson System.*  
> [arXiv:2606.29027](https://arxiv.org/abs/2606.29027), 2026.

## Implementation update

The macroscopic solver uses variable-step BDF2 with a single DIRK2 startup step, while retaining the third-order RKEI–SLAR predictor. Adaptive velocity-weight factors are oriented so that their largest-magnitude components are positive, and a positive floor is then applied. The benchmark settings have been updated to match the revised manuscript.

---

## 📂 Repository Structure

The code is organized into two self-contained directories, corresponding to the two problem configurations studied in the paper:

| Directory | Description |
|-----------|-------------|
| `1D1V/`   | 1D-in-space, 1D-in-velocity (2D phase space) Vlasov–Poisson solver |
| `2D2V/`   | 2D-in-space, 2D-in-velocity (4D phase space) Vlasov–Poisson solver |

Each directory contains its own `ht_toolbox/` package with the core Hierarchical Tucker Adaptive Cross Approximation (HTACA) routines and supporting utilities. See the `README.md` inside each `ht_toolbox/` for detailed documentation.

---

## 🔧 Requirements

- **MATLAB R2023b** or newer is recommended.

---

## 📜 License and Attribution

This code is open for academic and non-commercial use.

If you use this code in your work, please cite:

> Nanyi Zheng, William A. Sands, and Jing-Mei Qiu.  
> *A Mass, Momentum, and Energy Conserving Semi-Lagrangian Adaptive-Rank (SLAR) Method for the Vlasov-Poisson System.*  
> [arXiv:2606.29027](https://arxiv.org/abs/2606.29027), 2026.

For code reuse or adaptation, please also cite the software repository:

> Nanyi Zheng.  
> *LoMaC SLAR: Open-Source Code Repository.*  
> GitHub, 2025. [https://github.com/Nanyheng/LoMaC_SLAR](https://github.com/Nanyheng/LoMaC_SLAR)

---

## ✏️ Contact

For questions or bug reports, please open an issue on [GitHub](https://github.com/Nanyheng/LoMaC_SLAR) or contact the authors at nyzhengxmuer@163.com.
