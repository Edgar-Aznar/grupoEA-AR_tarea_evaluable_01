import snakemake

from snakemake.utils import min_version

min_version("9.0")

SNAKEMAKE_VERSION = snakemake.__version__

# Valores del config que usan varias reglas
SIZES = config["subsampling"]["sizes"]
SEEDS = config["subsampling"]["seeds"]
LIBRARIES = list(config["enrichment"]["libraries"])
DIRECTIONS = ["up","down"]

# Restricciones de los comodines (expresiones regulares)
wildcard_constraints:
    subset="full|n[0-9]+_s[0-9]+",
    n="[0-9]+",
    seed="[0-9]+",
    library="|".join(LIBRARIES),
    direction="|".join(DIRECTIONS),
