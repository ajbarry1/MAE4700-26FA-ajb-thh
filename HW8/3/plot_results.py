from ast import literal_eval
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


directory = Path(__file__).resolve().parent
displacement = literal_eval(
    (directory / "displacement.txt").read_text().strip()
)
fem_x = np.array([row[0] for row in displacement], dtype=float)
fem_w = np.array([row[1] for row in displacement], dtype=float)

theoretical_x = np.linspace(0.0, 5.0, 1000)
theoretical_w = (
    theoretical_x**5 / 12000
    + 0.013503086419753086 * theoretical_x
    - 0.02357681755829904
    - 0.008217592592592592
    * np.maximum(theoretical_x - 5 / 3, 0) ** 3
)

theoretical_fem_w = (
    fem_x**5 / 12000
    + 0.013503086419753086 * fem_x
    - 0.02357681755829904
    - 0.008217592592592592
    * np.maximum(fem_x - 5 / 3, 0) ** 3
)

plt.figure(figsize=(9, 5))
plt.plot(fem_x, fem_w * 1000, marker="o", label="FEM displacement")
plt.plot(theoretical_x, theoretical_w * 1000, label="Theoretical displacement")
plt.xlabel("Position x (m)")
plt.ylabel("Displacement w (mm)")
plt.title("Question 4: FEM and Theoretical Displacement")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.savefig(directory / "q4_displacement_comparison.png", dpi=300)

maximum_difference_mm = np.max(np.abs(fem_w - theoretical_fem_w)) * 1000
fem_at_zero_mm = fem_w[fem_x == 0.0][0] * 1000
theoretical_at_zero_mm = theoretical_fem_w[fem_x == 0.0][0] * 1000
print(f"Maximum absolute difference: {maximum_difference_mm:.12g} mm")
print(f"FEM displacement at x = 0: {fem_at_zero_mm:.12g} mm")
print(
    "Theoretical displacement at x = 0: "
    f"{theoretical_at_zero_mm:.12g} mm"
)

plt.show()
