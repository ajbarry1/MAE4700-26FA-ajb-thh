
from ast import literal_eval
from pathlib import Path
import matplotlib.pyplot as plt


def read_file(filename):
    return literal_eval(Path(filename).read_text().strip())


coords = read_file("nodal coordinates.txt")
num_elements = len(coords) - 1

plots = [
    ("displacement.txt", "Deflection", "Deflection (mm)", 1000, "deflection"),
    ("bending moment.txt", "Bending Moment", "Moment (kN m)", 0.001, "moment"),
    ("shear force.txt", "Shear Force", "Shear (kN)", 0.001, "shear")
]

for filename, title, ylabel, scale, output_name in plots:
    data = read_file(filename)

    x = [row[0] for row in data]
    y = [row[1] * scale for row in data]

    plt.figure(figsize=(9, 5))
    plt.plot(x, y, marker="o", markersize=3)
    plt.axhline(0, color="gray", linestyle="--", linewidth=0.8)

    plt.xlabel("Position x (m)")
    plt.ylabel(ylabel)
    plt.title(f"{title} - {num_elements} Elements")
    plt.grid(True)
    plt.tight_layout()

    plt.savefig(f"Q4a_{num_elements}elements_{output_name}.png", dpi=300)
    plt.show()
