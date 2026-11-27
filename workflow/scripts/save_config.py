"""Write the effective configuration of a run, for provenance.

Used by rule save_config (workflow/rules/data_download.smk), through the script:
directive, so the `snakemake` object gives access to params, output and log.
"""

import sys

with open(snakemake.log[0], "w") as log:  # noqa: F821
    sys.stderr = log
    with open(snakemake.output[0], "w") as f:  # noqa: F821
        f.write("# Effective configuration of this run, written by rule save_config.\n")
        # workflow.configfiles does not list files in precedence order, so none is
        # claimed: --configfile files and --config values override config/config.yaml.
        f.write("# Config files loaded (--configfile overrides config/config.yaml;\n")
        f.write("# --config values override both):\n")
        f.writelines(
            f"#   {configfile}\n"
            for configfile in snakemake.params.configfiles  # noqa: F821
        )
        f.write(snakemake.params.effective)  # noqa: F821
