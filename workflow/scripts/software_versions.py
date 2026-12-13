import platform
import sys
from importlib.metadata import version

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

lines = [
    f"Python: {platform.python_version()}",
    f"Snakemake: {snakemake.params.snakemake_version}",
]
for package in snakemake.params.packages:
    lines.append(f"{package}: {version(package)}")

with open(snakemake.output[0], "w") as handle:
    handle.write("\n".join(lines) + "\n")

print("\n".join(lines))